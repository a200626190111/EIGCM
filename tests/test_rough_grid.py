"""Regression coverage for adaptive reflection sampling on co-located views."""
import os
from pathlib import Path
import subprocess
import tempfile
import unittest


@unittest.skipUnless(os.environ.get("EIGCM_TEST_BIN"), "requires native EIGCM tools")
class RoughGridTests(unittest.TestCase):
    def test_selected_cells_keep_solar_targets_and_view_order(self):
        with tempfile.TemporaryDirectory(prefix="reflected disk ") as tmp:
            cwd = Path(tmp)
            folder = Path(os.environ["EIGCM_TEST_BIN"]).resolve()

            def run(tool, *args):
                exe = folder / (tool + (".exe" if os.name == "nt" else ""))
                # Automatic discovery invokes oconv and rtrace by name.
                env = dict(os.environ,
                           PATH=str(folder) + os.pathsep + os.environ.get("PATH", ""),
                           RAYPATH="." + os.pathsep + str(folder.parent / "lib"))
                return subprocess.run([str(exe), *args], cwd=cwd, env=env,
                                      capture_output=True, check=True, timeout=60)

            # Identical directions, different powers. The bright record needs
            # full refinement, the faint record still supplies illuminance.
            lights = "".join(
                f"void light solar{k}\n0\n0\n3 {v} {v} {v}\n"
                f"solar{k} source sun{k}\n0\n0\n4 -1 0 0 0.533\n"
                for k, v in enumerate([1e6, 1000, 40000]))
            (cwd / "suns.rad").write_text(lights)
            (cwd / "plate.rad").write_text(
                "void metal plate\n0\n0\n5 1 1 1 1 0.05\n"
                "plate polygon reflector\n0\n0\n12 1 -1 0 1 -1 2 1 1 2 1 1 0\n")
            (cwd / "scene.oct").write_bytes(run(
                "oconv", "-f", "suns.rad", "plate.rad").stdout)
            (cwd / "views.pts").write_text(
                "0 0 1 1 0 0\n0 0 1 1 1 0\n0 0 1 -1 0 0\n")
            (cwd / "normals.txt").write_text("1 0 0\n")
            (cwd / "plate.mod").write_text("plate\n")

            def sample(*extra, automatic=False, mixed=False):
                mode = (["--auto-materials", "--auto-material-allowlist", "plate.mod"]
                        if automatic else ["-N", "normals.txt", "-M", "plate.mod",
                                           "--roughness", "0.05"])
                proc = run("specularcontrast", "-h", "-vf", "views.pts",
                           "-S", "suns.rad", *mode, "--rough-samples", "1024",
                           "--rough-medium-samples", "64", "--adaptive-rough-cells",
                           "--rough-seed", "0", "-t", "2000", "-n", "1",
                           "--mirror-illuminance-output", "ev.mtx",
                           "--cross-term-output", "cross.bin", *extra, "scene.oct")
                g = list(map(float, proc.stdout.split()))
                ev = list(map(float, (cwd / "ev.mtx").read_text().split()))
                if not mixed:
                    self.assertIn(b"4384 fine rays", proc.stderr)
                if automatic and "--no-origin-reuse" not in extra:
                    self.assertIn(b"shared fine grid traced", proc.stderr)
                    if not mixed and "3" in extra:
                        self.assertIn(b"2192 rays for 4384 view samples", proc.stderr)
                else:
                    self.assertNotIn(b"shared fine grid traced", proc.stderr)
                return g, ev, (cwd / "cross.bin").read_bytes()

            reference = sample("-b", "3")
            self.assertEqual(reference, sample("-b", "1", "--no-origin-reuse"))
            g, ev, cross = reference
            self.assertEqual(len(g), 9)
            self.assertEqual(len(ev), 9)
            self.assertGreater(len(cross), 0)
            self.assertAlmostEqual(g[0]/9.113496635e8, 1., places=5)
            self.assertGreater(g[0], g[3])
            self.assertGreater(g[2], g[5])
            # Both symmetric peaks are exactly on the horizontal meridian.
            # The same 45-degree Guth factor applies to both intensities.
            for peak in (0, 2):
                self.assertAlmostEqual(g[peak+3]/g[peak], 0.2379984781, places=7)
            self.assertEqual(g[1], 0.)
            self.assertAlmostEqual(ev[1], 12.12538275, places=4)
            self.assertEqual(g[6:], [0., 0., 0.])
            self.assertEqual(ev[6:], [0., 0., 0.])

            # Check the built-in material discovery path with and without
            # sharing, then interleave a second origin and a grazing view.
            shared = sample("-b", "3", automatic=True)
            # A 1R-only metal plate can use the terminal Gaussian branch
            # filter even when 2R tracing is enabled. A nonparticipating
            # trans material forces the general path for the same geometry.
            opts = ("-b", "3", "-n", "2", "--max-specular-bounces", "2",
                    "--rough-secondary-samples", "16")
            filtered = sample(*opts, automatic=True)
            self.assertGreater(max(filtered[0]), 0.)
            self.assertGreater(max(filtered[1]), 0.)
            (cwd / "extra.rad").write_text("void trans spare\n0\n0\n7 1 1 1 0 0 1 1\n")
            (cwd / "scene.oct").write_bytes(run(
                "oconv", "-f", "suns.rad", "plate.rad", "extra.rad").stdout)
            self.assertEqual(filtered, sample(*opts, automatic=True))
            (cwd / "scene.oct").write_bytes(run(
                "oconv", "-f", "suns.rad", "plate.rad").stdout)
            self.assertEqual(shared, sample("-b", "1", automatic=True))
            self.assertEqual(shared, sample("-b", "3", "--no-origin-reuse",
                                            automatic=True))
            (cwd / "views.pts").write_text(
                "0 0 1 1 0 0\n0 0.96 1 1 0 0\n0 0 1 0.05 1 0\n"
                "0 0.96 1 1 1 0\n0 0 1 1 1 0\n")
            mixed = sample("-b", "3", automatic=True, mixed=True)
            self.assertNotEqual(mixed[1][0], mixed[1][3])
            self.assertEqual(mixed, sample("-b", "3", "--no-origin-reuse",
                                           automatic=True, mixed=True))
