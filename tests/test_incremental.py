"""Run the real C3 scheduler with a deterministic stand-in for native tools."""
from contextlib import redirect_stdout
import io
import os
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import eigcm_scheduler as es


CASE = Path(__file__).resolve().parents[1] / "cases" / "C3-electrochromic" / "eigcm.cfg"


class IncrementalTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.out = Path(tmp.name)
        self.views = self.out / "views.pts"
        self.views.write_text("0 0 1 1 0 0\n")
        self.options = ["scene.out=" + self.out.as_posix(), "scene.views=" + self.views.as_posix(),
                        "runtime.shell=native", "runtime.skip_preflight=true",
                        "runtime.daylight_pool=false"]
        self.attempt = 0

    def execute(self, extra=(), fail="", **kwargs):
        settings = es.Settings(CASE, self.options + list(extra))
        plan = es.build_plan(settings)
        self.attempt += 1
        ran = set()

        def simulate(step, *args):
            ran.add(step.step_id)
            for name in step.outputs:
                path = es.host_path(name)
                if path.name == "time_steps.txt":
                    path.write_text("# EIGCM %d %d\n" % es.daily_window(settings))
                else:
                    path.write_bytes(b"x" * self.attempt)
            if step.step_id == fail:
                raise OSError("interrupted")

        with patch.object(es, "native_step", simulate), redirect_stdout(io.StringIO()):
            es.run_plan(settings, plan, **kwargs)
        return ran

    def test_reuse_and_views(self):
        full = self.execute()
        self.assertIn("specularcontrast", full)
        self.assertIn("daylight_south", full)
        self.assertEqual(self.execute(), set())
        self.views.write_text("0 0 1 0 -1 0\n")
        changed = self.execute()
        self.assertTrue({"view_south", "directlobecontrast", "dcglare2"} <= changed)
        self.assertFalse({"daylight_south", "annual_window_west", "weather"} & changed)
        self.assertEqual(self.execute(force=True), full)
        self.assertEqual(self.execute(["runtime.resume=false"]), full)

    def test_command_change_after_partial_run(self):
        self.execute()
        options = ["directlobecontrast.sun_samples=11000"]
        self.assertFalse(self.execute(options, until_step="octree_sun"))
        self.assertEqual(self.execute(options), {"directlobecontrast", "direct_sun_illuminance",
                         "assemble_ev", "assemble_contrast", "dcglare2"})
        self.assertFalse(self.execute(options))
        with patch.dict(os.environ, {"EIGCM_DISK_VISIBILITY": "blocked"}):
            self.assertIn("directlobecontrast", self.execute(options))

    def test_window_and_matrix_recovery(self):
        self.execute()
        options = ["time.start=08:00"]
        with self.assertRaises(es.SchedulerError):
            self.execute(options, from_step="dcglare2")
        ran = self.execute(options)
        self.assertTrue({"weather", "octree_sun", "annual_window_south", "dcglare2"} <= ran)
        self.assertFalse({"daylight_south", "view_west", "ev_coefficients"} & ran)
        (self.out / "Dtotal_south.dmx").write_bytes(b"truncated")
        self.assertEqual(self.execute(options), {"daylight_south", "annual_window_south", "dcglare2"})

    def test_failed_retry_does_not_leave_a_valid_record(self):
        self.execute()
        with self.assertRaises(es.SchedulerError):
            self.execute(force=True, from_step="dcglare2", fail="dcglare2")
        self.assertEqual(self.execute(), {"dcglare2"})
        (self.out / ".eigcm-cache" / "dcglare2.json").write_bytes(b"{")
        self.assertEqual(self.execute(), {"dcglare2"})

    def test_failed_pooled_step_invalidates_all_members(self):
        settings = es.Settings(CASE, self.options)
        plan = es.build_plan(settings)
        es.ensure_output_files(plan)
        batch = [s for s in plan.steps if s.step_id.startswith("daylight_")]
        self.assertEqual(len(batch), 2)
        cache = es.StepCache(plan, os.environ, "native", True, True)
        keys = cache.begin(batch)
        for step in batch:
            for p in step.outputs:
                es.host_path(p).write_bytes(b"test")
        cache.finish(batch, keys)
        self.assertTrue(all(cache.current(s) for s in batch))
        keys = cache.begin(batch)
        es.host_path(batch[-1].outputs[-1]).unlink()
        with self.assertRaises(es.SchedulerError):
            cache.finish(batch, keys)
        self.assertFalse(any(cache.current(s) for s in batch))
