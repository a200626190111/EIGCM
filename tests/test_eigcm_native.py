import os
from pathlib import Path
import sys
import tempfile
import unittest

import eigcm_scheduler as es


class NativeRunnerTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory(prefix="eigcm run ")
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.copy = es.join_args([sys.executable, "-c",
            "import sys; sys.stdout.buffer.write(sys.stdin.buffer.read())"])

    def pipeline(self, command):
        with (self.root / "test.log").open("wb") as log:
            es.native_pipeline(command, str(self.root), os.environ.copy(), log)

    def test_daylight_stream(self):
        path = self.root / "pair.dmx"
        header = b"#?RADIANCE\nNROWS=4\nNCOLS=1\nNCOMP=3\nFORMAT=float\n\n"
        raw = bytes(range(48))
        outputs = [self.root / "first", self.root / "second"]
        path.write_bytes(header+raw)
        es.split_daylight(path, outputs, 2)
        for i, dest in enumerate(outputs):
            self.assertEqual(dest.read_bytes(), header.replace(b"ROWS=4", b"ROWS=2")
                             + raw[24*i:24*(i+1)])
        for data in (header+raw[:-1], header+raw+b"x", header.replace(b"float", b"ascii")+raw):
            path.write_bytes(data)
            with self.assertRaises(es.SchedulerError):
                es.split_daylight(path, outputs, 2)

    def test_view_batch_validation(self):
        path = self.root / "views.pts"
        path.write_text("# test\n1 2 3 0 0 1 # ok\n")
        self.assertEqual(len(es.read_view_batch(path)), 1)
        for line in ("0 0 0 0 0 0", "nan 0 0 1 0 0", "# empty", "1 2 3"):
            path.write_text(line)
            with self.assertRaises(es.SchedulerError):
                es.read_view_batch(path)

    def test_binary_and_quoted_paths(self):
        data = bytes(range(256)) * 2048
        (self.root / "input matrix").write_bytes(data)
        self.pipeline(f"{self.copy} < 'input matrix' | {self.copy} > 'output matrix'")
        self.assertEqual((self.root / "output matrix").read_bytes(), data)

    def test_repeat_viewpoints_without_awk(self):
        (self.root / "test views").write_bytes(b"1 2\r\n3 4")
        self.pipeline("awk -v samples=2 '{for (i=0; i<samples; i++) print}' "
                      f"'test views' | {self.copy} > result")
        self.assertEqual((self.root / "result").read_bytes(), b"1 2\n1 2\n3 4\n3 4\n")

    def test_first_stage_failure_is_reported(self):
        fail = es.join_args([sys.executable, "-c", "raise SystemExit(9)"])
        with self.assertRaisesRegex(es.SchedulerError, "status 9"):
            self.pipeline(f"{fail} | {self.copy} > result")

    def test_static_instances_track_leaf_and_preserve_order(self):
        scene = self.root / "scene.rad"
        scene.write_text("# model\n!xform obj/b.rad\n!xform obj/a.rad\n")
        obj = self.root / "obj"
        obj.mkdir()
        (obj / "b.rad").write_text("!xform -n slat -t 0 0 0.75 slat.rad\n")
        (obj / "slat.rad").write_text("# slat\n")
        (obj / "a.rad").write_text("# wall\n")
        names, inputs = es.static_xform_inputs(scene, self.root)
        self.assertEqual(names, ["obj/b.rad", "obj/a.rad"])
        self.assertIn(str(obj / "slat.rad"), inputs)
        (obj / "slat.rad").write_text("!gensky 3 21 12\n")
        self.assertIsNone(es.static_xform_inputs(scene, self.root))

    def test_leave_mixed_or_dynamic_scenes_to_oconv(self):
        scene = self.root / "scene.rad"
        (self.root / "a.rad").write_text("# geometry\n")
        for line in ("!xform a.rad | other", "!xform -t 1 0 0 a.rad",
                     "void polygon p", "!xform missing.rad", "!xform $name.rad"):
            scene.write_text("!xform a.rad\n" + line + "\n")
            self.assertIsNone(es.static_xform_inputs(scene, self.root))

    def test_independent_pipelines_finish_before_consumer(self):
        (self.root / "in").write_bytes(b"1234" * 65536)
        command = "\n".join([f"{self.copy} < in > a", f"{self.copy} < in > b",
                             es.join_args([sys.executable, "-c",
                                 "from pathlib import Path as P; import sys; "
                                 "sys.stdout.buffer.write(P('a').read_bytes()+P('b').read_bytes())"])+" > c"])
        step = es.Step("example", "test", "", command, [], pipeline_groups=(2, 1))
        with (self.root / "log").open("wb") as log:
            es.native_step(step, str(self.root), os.environ.copy(), log)
        self.assertEqual((self.root / "c").read_bytes(), (self.root / "in").read_bytes()*2)

    def test_failed_pair_stops_before_consumer(self):
        bad = es.join_args([sys.executable, "-c", "raise SystemExit(9)"])
        (self.root / "in").write_bytes(b"ok")
        step = es.Step("example", "test", "",
                       f"{bad}\n{self.copy} < in > a\n{self.copy} < a > b", [],
                       pipeline_groups=(2, 1))
        with (self.root / "log").open("wb") as log:
            with self.assertRaisesRegex(es.SchedulerError, "status 9"):
                es.native_step(step, str(self.root), os.environ.copy(), log)
        self.assertFalse((self.root / "b").exists())
