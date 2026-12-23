"""Native solar disk sharing tests. Set EIGCM_TEST_BIN to the build bin directory."""
import math
import os
from pathlib import Path
import subprocess
import tempfile
import unittest


@unittest.skipUnless(os.environ.get("EIGCM_TEST_BIN"), "requires native EIGCM tools")
class SharedSunTests(unittest.TestCase):
    def setUp(self):
        root = tempfile.TemporaryDirectory(prefix="solar test ")
        self.addCleanup(root.cleanup)
        self.cwd = Path(root.name)
        self.bin = Path(os.environ["EIGCM_TEST_BIN"]).resolve()
        # The first disk faces +X, the second +Y. Move the eye along Y
        # to go from an open disk to a half disk and then full obstruction.
        (self.cwd / "sun.rad").write_text(
            "void light m1\n0\n0\n3 100000 80000 60000\n"
            "m1 source s1\n0\n0\n4 1 0 0 0.533\n"
            "void light m2\n0\n0\n3 100000 100000 100000\n"
            "m2 source s2\n0\n0\n4 0 1 0 0.533\n")
        (self.cwd / "edge.rad").write_text(
            "void plastic wall\n0\n0\n5 0.2 0.2 0.2 0 0\n"
            "wall polygon edge\n0\n0\n12 1 0 -1 1 0 1 1 2 1 1 2 -1\n")
        (self.cwd / "scene.oct").write_bytes(self.tool(
            "oconv", "-f", "edge.rad", "sun.rad").stdout)

    def tool(self, program, *args):
        exe = self.bin / (program + (".exe" if os.name == "nt" else ""))
        env = dict(os.environ, RAYPATH="." + os.pathsep + str(self.bin.parent / "lib"))
        return subprocess.run([str(exe), *args], cwd=self.cwd, env=env,
                              capture_output=True, check=True, timeout=60)

    def evaluate(self, rows, workers=1, samples=20000, extra=()):
        (self.cwd / "eyes.pts").write_text("\n".join(rows) + "\n")
        result = self.tool("directlobecontrast", "-h", "--sun-only", "--sun-mode", "batch",
                           "-S", "sun.rad", "-vf", "eyes.pts", "--sun-irradiance-output",
                           "eye.rgb", "--sun-samples", str(samples), "-n", str(workers),
                           *extra, "scene.oct")
        values = list(map(float, result.stdout.split()))
        flux = list(map(float, (self.cwd / "eye.rgb").read_text().split()))
        self.assertEqual(len(values), 2*len(rows))
        self.assertEqual(len(flux), 6*len(rows))
        return [(values[2*i:2*i+2], flux[6*i:6*i+6]) for i in range(len(rows))], result.stderr

    def test_projection_visibility_and_view_boundary(self):
        data, log = self.evaluate(["0 -1 0 1 0 0", "0 -1 0 1 1 0",
                                   "0 -1 0 -1 0 0", "0 -1 0 0 1 0",
                                   "0 0 0 1 0 0", "0 0 0 1 1 0", "0 1 0 1 0 0"])
        self.assertIn(b"shared sun: 3 positions, 7 views", log)
        full, oblique, back, tangent, half, _, blocked = data
        omega = 2*math.pi*(1-math.cos(math.radians(0.533/2)))
        self.assertAlmostEqual(full[1][0], 100000*omega, delta=0.001)
        self.assertAlmostEqual(full[1][1]/full[1][0], 0.8, delta=0.0001)
        self.assertAlmostEqual(oblique[1][0]/full[1][0], math.sqrt(0.5), delta=0.001)
        self.assertGreater(full[0][0], oblique[0][0])
        self.assertEqual(back[1][:3], [0, 0, 0])
        self.assertEqual(blocked[1][:3], [0, 0, 0])
        self.assertAlmostEqual(half[1][0]/full[1][0], 0.5, delta=0.025)
        self.assertAlmostEqual(half[0][0]/full[0][0], 0.5, delta=0.025)
        self.assertGreater(tangent[1][0], 0)  # Part of disk in front.
        self.assertEqual(tangent[0][0], 0)  # Center outside the G calculation.

    def test_worker_and_order_independence(self):
        rows = ["0 0 0 1 0 0", "0 -1 0 1 0 0", "0 0 0 1 1 0", "0 -1 0 0 1 0"]
        first, _ = self.evaluate(rows, workers=1, samples=130000)
        other, _ = self.evaluate(rows[::-1], workers=2, samples=130000)
        self.assertEqual(first, other[::-1])

    def test_disk_visibility_and_fallback(self):
        from unittest.mock import patch

        rows = ["0 0 0 1 0 0", "0 0 0 1 1 0", "0 0 0 0 1 0"]
        materials = ("void plastic wall\n0\n0\n5 0.2 0.2 0.2 0 0\n"
                     "void glass pane\n0\n0\n3 0.90 0.90 0.90\n")

        def face(name, material, x, lo, hi):
            return (f"{material} polygon {name}\n0\n0\n12 "
                    f"{x} {lo} -1 {x} {lo} 1 {x} {hi} 1 {x} {hi} -1\n")

        glass = face("window", "pane", 1, -1, 1)
        scenes = [
            (glass, b"trace=0 blocked=0 open=1 glass=1"),
            (face("opaque", "wall", 2, -1, 1), b"blocked=1"),
            (glass + face("left", "wall", 2, -1, 0), b"trace=1"),
            # A narrow obstruction and a narrow opening away from the centre.
            (glass + face("bar", "wall", 2, .002, .003), b"trace=1"),
            (glass + face("left", "wall", 2, -1, .002) +
             face("right", "wall", 2, .003, 1), b"trace=1"),
            (glass + face("second", "pane", 2, -1, 1), b"trace=1"),
            (glass + "wall sphere ball\n0\n0\n4 2 0 0 .001\n", None),
        ]
        for geometry, route in scenes:
            with self.subTest(geometry=geometry):
                (self.cwd / "edge.rad").write_text(materials + geometry)
                (self.cwd / "scene.oct").write_bytes(self.tool(
                    "oconv", "-f", "edge.rad", "sun.rad").stdout)
                args = ("--cross-term-output", "samples.cross")
                with patch.dict(os.environ, EIGCM_DISK_VISIBILITY="0"):
                    original, _ = self.evaluate(rows, samples=4096, extra=args)
                    cross = (self.cwd / "samples.cross").read_bytes()
                with patch.dict(os.environ, EIGCM_DISK_VISIBILITY="1"):
                    result, log = self.evaluate(rows, samples=4096, extra=args)
                self.assertEqual(result, original)
                self.assertEqual((self.cwd / "samples.cross").read_bytes(), cross)
                if route:
                    self.assertIn(route, log)
                else:
                    self.assertNotIn(b"disk visibility:", log)

    def test_legacy_modes(self):
        rows = ["0 -1 0 1 0 0", "0 -1 0 1 1 0"]
        for views, args in [(rows[:1], ()), (rows, ("--no-share-sun",)),
                            (rows, ("--sun-total-irradiance-output", "all.rgb"))]:
            data, log = self.evaluate(views, samples=128, extra=args)
            self.assertNotIn(b"shared sun:", log)
            self.assertGreater(data[0][1][0], 0)
