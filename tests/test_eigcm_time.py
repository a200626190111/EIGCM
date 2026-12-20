"""Test the scheduler, plus real time filtering when the native tools are available."""
import os
from pathlib import Path
import subprocess
import tempfile
import unittest

import eigcm_scheduler as es

ROOT = Path(__file__).resolve().parents[1]
CASE = ROOT / "cases" / "C3-electrochromic" / "eigcm.cfg"


class TimeTests(unittest.TestCase):
    def test_defaults_and_boundaries(self):
        self.assertEqual(es.daily_window(es.Settings(CASE)), (0, 1440))
        for start, end in (("00:00", "00:00"), ("24:00", "24:00"), ("22:00", "07:00"),
                           ("09:60", "10:15"), ("09", "18:00"), ("08:00", "24:01")):
            with self.subTest(start=start, end=end), self.assertRaises(es.SchedulerError):
                es.daily_window(es.Settings(CASE, ["time.start="+start, "time.end="+end]))

    def test_plan(self):
        plan = es.build_plan(es.Settings(CASE, ["time.start=8:30", "time.end=18:00",
                                               "dcglare2.output=custom.mtx"]))
        weather, final = plan.steps[0], plan.steps[-1]
        self.assertEqual(weather.command.count("--time-window 510 1080"), 2)
        self.assertIn("-wTimeCSV", final.command)
        self.assertTrue(final.outputs[1].endswith("custom.csv"))
        self.assertTrue(any(x in final.inputs and x.endswith("time_steps.txt")
                            for x in weather.outputs))
        for step in plan.steps:
            if step.step_id.startswith("annual_window_"):
                self.assertTrue(set(weather.outputs[:2]).issubset(step.inputs))

    def test_no_csv_for_aggregate(self):
        plan = es.build_plan(es.Settings(CASE, ["dcglare2.extra_args=-l 0.40"]))
        self.assertNotIn("-wTimeCSV", plan.steps[-1].command)
        self.assertEqual(len(plan.steps[-1].outputs), 1)

    def test_resume_window(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)/"time_steps.txt"
            self.assertFalse(es.matching_time_index(path, (480, 1080)))
            path.write_bytes(b"# EIGCM 480 1080\r\n8 1 1 510\r\n")
            self.assertTrue(es.matching_time_index(path, (480, 1080)))
            self.assertFalse(es.matching_time_index(path, (0, 1440)))

    @unittest.skipUnless(os.environ.get("EIGCM_TEST_BIN"), "requires built gendaymtx")
    def test_weather_clock_and_original_index(self):
        binary = Path(os.environ["EIGCM_TEST_BIN"]).resolve() / (
            "gendaymtx.exe" if os.name == "nt" else "gendaymtx")
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)
            weather = path/"test.wea"
            weather.write_text("\n".join((ROOT/"cases/common/shanghai.wea").read_text()
                                         .splitlines()[:6]) + "\n" +
                               "1 1 0.500 0 0\n1 1 8.000 50 50\n1 1 8.500 0 0\n"
                               "1 1 9.000 50 50\n1 2 8.250 100 100\n")
            args = [str(binary), "-u", "--time-window", "480", "540",
                    "--time-index", "times", "-I", "index", "-D", "sun.rad",
                    "-M", "suns.mod", "-G", "glow.rad", str(weather)]
            res = subprocess.run(args, cwd=path, capture_output=True, check=True, timeout=30)
            self.assertIn(b"NCOLS=3", res.stdout)
            self.assertEqual((path/"index").read_text().split(), ["1", "2", "4"])
            self.assertEqual((path/"times").read_text().splitlines(), [
                "# EIGCM 480 540", "1 1 1 480", "2 1 1 510", "4 1 2 495"])
            args[3:5] = ["0", "60"]
            res = subprocess.run(args, cwd=path, capture_output=True, timeout=30)
            self.assertNotEqual(res.returncode, 0)
            self.assertIn(b"no valid time steps", res.stderr)
