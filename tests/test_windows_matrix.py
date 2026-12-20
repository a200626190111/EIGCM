"""Integration tests using the Windows release tools in EIGCM_TEST_BIN."""
import os
from pathlib import Path
import subprocess
import tempfile
import unittest


@unittest.skipUnless(os.name == "nt" and os.environ.get("EIGCM_TEST_BIN"),
                     "set EIGCM_TEST_BIN to a native Windows bin directory")
class WindowsMatrixTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory(prefix="matrix test ")
        self.addCleanup(tmp.cleanup)
        self.cwd = Path(tmp.name)
        self.bin = Path(os.environ["EIGCM_TEST_BIN"]).resolve()
        self.env = dict(os.environ, PATH=str(self.bin) + ";" + os.environ["PATH"],
                        TEMP=tmp.name, TMP=tmp.name,
                        RAYPATH=".;" + str(self.bin.parent / "lib"))
        (self.cwd / "base.rad").write_text(
            "void plastic mat\n0\n0\n5 0.5 0.5 0.5 0 0\n"
            "mat sphere ball\n0\n0\n4 0 0 -2 0.1\n")
        (self.cwd / "sky.rad").write_text(
            "#@rfluxmtx u=+Y h=u\nvoid glow skyglow\n0\n0\n4 1 1 1 0\n"
            "skyglow source dome\n0\n0\n4 0 0 1 180\n")
        (self.cwd / "send.rad").write_text(
            "#@rfluxmtx h=r1 u=+Y\nvoid glow sender\n0\n0\n4 1 1 1 0\n"
            "sender polygon win\n0\n0\n12 0 0 0 1 0 0 1 1 0 0 1 0\n")
        for name, args in [("base.oct", ["base.rad"]), ("full.oct", ["base.rad", "sky.rad"])]:
            data = self.tool("oconv", ["-f"] + args).stdout
            (self.cwd / name).write_bytes(data)

    def tool(self, name, args, data=b"", check=True):
        return subprocess.run([str(self.bin / (name + ".exe"))] + args,
                              env=self.env, cwd=self.cwd, input=data,
                              capture_output=True, timeout=30, check=check)

    def test_pass_through_and_cleanup(self):
        rays = b"0 0 0 0 0 1\n0 0 0 1 0 -1\n"
        for count in (1, 2, 8):
            args = ["-h", "-ab", "0", "-y", "2", "-n", str(count),
                    "-", "sky.rad", "-i", "base.oct"]
            result = self.tool("rfluxmtx", args, rays)
            self.assertEqual(list(map(float, result.stdout.split())), [1, 1, 1, 0, 0, 0])
            self.assertFalse(list(self.cwd.glob("rfx*.tmp")))

    def test_binary_sender_is_ordered(self):
        matrices = []
        for count in (1, 8):
            args = ["-h", "-u-", "-ff", "-ab", "0", "-n", str(count),
                    "-c", "8", "send.rad", "sky.rad", "-i", "base.oct"]
            data = self.tool("rfluxmtx", args).stdout
            self.assertEqual(len(data), 145 * 3 * 4)
            matrices.append(data)
        self.assertEqual(*matrices)

    def test_daylight_worker_handoff(self):
        import ctypes
        from ctypes import wintypes
        from unittest.mock import patch
        import eigcm_scheduler as es

        # Hold the total pass until the direct pass has completed, so even
        # a tiny fixture exercises the handoff without timing assumptions.
        kernel = ctypes.WinDLL("kernel32")
        kernel.OpenEventW.restype = wintypes.HANDLE
        kernel.OpenEventW.argtypes = (wintypes.DWORD, wintypes.BOOL, wintypes.LPCWSTR)
        kernel.WaitForSingleObject.argtypes = (wintypes.HANDLE, wintypes.DWORD)
        kernel.CloseHandle.argtypes = (wintypes.HANDLE,)
        pipeline = es.native_pipeline

        def run(line, cwd, env, log, flush):
            name = env.get("EIGCM_DAYLIGHT_SLOT")
            if name:
                self.assertTrue(line.endswith("total.dmx"))
                handle = kernel.OpenEventW(0x100000, False, name)  # SYNCHRONIZE
                self.assertTrue(handle)
                try:
                    self.assertEqual(kernel.WaitForSingleObject(handle, 10000), 0)
                finally:
                    kernel.CloseHandle(handle)
            pipeline(line, cwd, env, log, flush)

        cmd = "rfluxmtx -h -u- -ff -ab 0 -c 8 -n {} send.rad sky.rad -i base.oct > {}.dmx"
        step = es.Step("daylight_test", "test", "", cmd.format(2, "total") +
                       "\n" + cmd.format(1, "direct"), [], pipeline_groups=(2,))
        with patch.object(es, "native_pipeline", run):
            for enabled in (False, True):
                with (self.cwd / "pair.log").open("wb") as log:
                    es.native_step(step, str(self.cwd), self.env, log, rebalance=enabled)
                self.assertEqual(b"now using 3 workers" in (self.cwd / "pair.log").read_bytes(),
                                 enabled)
                self.assertEqual((self.cwd / "total.dmx").read_bytes(),
                                 (self.cwd / "direct.dmx").read_bytes())
                self.assertNotIn("EIGCM_DAYLIGHT_SLOT", self.env)

    def test_shared_sender_blocks(self):
        shape = (self.cwd / "send.rad").read_text()
        (self.cwd / "other.rad").write_text(
            shape.replace("0 0 0 1 0 0 1 1 0 0 1 0", "0 1 0 1 1 0 1 0 0 0 0 0"))
        (self.cwd / "one.rad").write_text(shape.replace("h=r1", "h=u"))
        opts = ["-h", "-u-", "-ff", "-ab", "0", "-n", "2", "-c", "8"]
        tail = ["sky.rad", "-i", "base.oct"]
        def trace(sender, extra=None, check=True):
            more = ["--also-sender", extra] if extra else []
            return self.tool("rfluxmtx", opts + more + [sender] + tail, check=check)
        a, b = trace("send.rad").stdout, trace("other.rad").stdout
        self.assertNotEqual(a, b)
        self.assertEqual(trace("send.rad", "other.rad").stdout, a+b)
        for other in ["one.rad", "missing.rad"]:
            self.assertNotEqual(trace("send.rad", other, False).returncode, 0)
        self.assertNotEqual(trace("-", "other.rad", False).returncode, 0)
        self.assertFalse(list(self.cwd.glob("rfx*.tmp")))

    def test_single_worker_spaced_receiver(self):
        args = ["-h", "-n", "1", "-ab", "0", "-y", "1", "-",
                str(self.cwd / "sky.rad"), "-i", str(self.cwd / "base.oct")]
        result = self.tool("rfluxmtx", args, b"0 0 0 0 0 1\n")
        self.assertEqual(list(map(float, result.stdout.split())), [1, 1, 1])

    def test_total_accumulation(self):
        args = ["-h", "-n", "2", "-ab", "0", "-c", "0", "-m", "skyglow", "full.oct"]
        for count in (0, 3, 65537):
            data = self.tool("rcontrib", args, b"0 0 0 0 0 1\n" * count).stdout
            self.assertEqual(list(map(float, data.split())), [count] * 3)

    def test_record_larger_than_pipe(self):
        args = ["-h", "-n", "2", "-ab", "0", "-y", "1",
                "-bn", "50000", "-b", "Dx", "-m", "skyglow", "full.oct"]
        data = self.tool("rcontrib", args, b"0 0 0 0 0 1\n").stdout
        values = list(map(float, data.split()))
        self.assertEqual(len(values), 150000)
        self.assertEqual(values[:3], [1, 1, 1])
        self.assertFalse(any(values[3:]))

    def test_failed_octree_and_worker_exit(self):
        for extra, octree in [([], "missing.oct"), (["-f", "missing.cal"], "base.oct")]:
            args = ["-n", "2"] + extra + ["send.rad", "sky.rad", "-i", octree]
            result = self.tool("rfluxmtx", args, check=False)
            self.assertNotEqual(result.returncode, 0)
            self.assertFalse(list(self.cwd.glob("rfx*.tmp")))

    def test_batch_sun_parallel_rows(self):
        # Five differently oriented sensors, two solar records, a partial
        # obstruction and an uneven split across three workers.
        (self.cwd / "sun inputs.rad").write_text(
            "void light m1\n0\n0\n3 100000 100000 100000\n"
            "m1 source s1\n0\n0\n4 1 0 0 0.533\n"
            "void light m2\n0\n0\n3 120000 120000 120000\n"
            "m2 source s2\n0\n0\n4 0 1 0 0.533\n")
        (self.cwd / "edge.rad").write_text(
            "void plastic wall\n0\n0\n5 0.2 0.2 0.2 0 0\n"
            "wall polygon edge\n0\n0\n12 1 0 -1 1 0 1 1 1 1 1 1 -1\n")
        (self.cwd / "test scene.oct").write_bytes(self.tool(
            "oconv", ["-f", "edge.rad", "sun inputs.rad"]).stdout)
        (self.cwd / "five views.pts").write_text(
            "0 0 0 1 0 0\n0 0 0 0 1 0\n0 0 0 -1 0 0\n"
            "0 0 0 1 1 0\n0 0 0 0 -1 0\n")
        args = ["-h", "--sun-only", "--sun-mode", "batch", "-vf", "five views.pts",
                "-S", "sun inputs.rad", "--sun-irradiance-output", "sun.mtx"]
        outputs = []
        extra = (["--cross-term-output", "disk.cross"] if
                 b"--cross-term-output" in self.tool("directlobecontrast",
                 ["--help"], check=False).stderr else [])
        for n in (1, 3, 3):
            for key in ("sun.mtx", "total.mtx", "disk.cross"):
                (self.cwd / key).unlink(missing_ok=True)
            r = self.tool("directlobecontrast", args + extra + [
                "-n", str(n), "--sun-samples", "75000",
                "--sun-total-irradiance-output", "total.mtx", "test scene.oct"])
            self.assertIn(("Windows batch workers: %d" % min(n, os.cpu_count() or 1)).encode(),
                          r.stderr)
            self.assertEqual(len(r.stdout.split()), 10)
            self.assertGreater(float(r.stdout.split()[0]), 0)
            self.assertGreater(float(r.stdout.split()[3]), 0)
            files = ["sun.mtx", "total.mtx"] + (["disk.cross"] if extra else [])
            outputs.append([r.stdout] + [(self.cwd / key).read_bytes() for key in files])
        self.assertEqual(outputs[0], outputs[1])
        self.assertEqual(outputs[1], outputs[2])
        small = self.tool("directlobecontrast", args + [
            "-n", "16", "--sun-samples", "2", "test scene.oct"])
        self.assertIn(b"Windows batch workers: 1", small.stderr)
        bad = self.tool("directlobecontrast", args + [
            "-n", "2", "test scene.oct", "--_sun-worker", "3", "0"], check=False)
        self.assertNotEqual(bad.returncode, 0)

    def test_direct_sun_diagnostics_do_not_change_results(self):
        (self.cwd / "source.rad").write_text(
            "void light solar1\n0\n0\n3 100000 100000 100000\n"
            "solar1 source sun1\n0\n0\n4 1 0 0 0.533\n")
        (self.cwd / "pane.rad").write_text(
            "void glass pane\n0\n0\n3 0.75 0.75 0.75\n"
            "pane polygon win\n0\n0\n12 1 -1 -1 1 -1 1 1 1 1 1 1 -1\n")
        (self.cwd / "pane.oct").write_bytes(self.tool(
            "oconv", ["-f", "pane.rad", "source.rad"]).stdout)
        (self.cwd / "view.pts").write_text("0 0 0 1 0 0\n")
        args = ["-h", "--sun-only", "--sun-mode", "batch", "-n", "1",
                "--sun-samples", "16", "-S", "source.rad", "-vf", "view.pts",
                "--sun-irradiance-output", "sun.mtx", "pane.oct"]
        self.env.pop("DIRECTLOBE_DEBUG_SPAWNS", None)
        quiet = self.tool("directlobecontrast", args)
        irradiance = (self.cwd / "sun.mtx").read_bytes()
        self.assertNotIn(b"directlobe spawn:", quiet.stderr)
        self.assertGreater(float(quiet.stdout), 0)
        self.env["DIRECTLOBE_DEBUG_SPAWNS"] = "1"
        verbose = self.tool("directlobecontrast", args)
        self.assertIn(b"directlobe spawn:", verbose.stderr)
        self.assertEqual(quiet.stdout, verbose.stdout)
        self.assertEqual(irradiance, (self.cwd / "sun.mtx").read_bytes())

    def test_specular_pool_keeps_rows_and_targets(self):
        # Three batches, 2 x 127^2 rays per batch. The tail is not divisible
        # by 64 and replies are larger than a typical pipe buffer.
        lights = "".join(
            f"void light solar{k}\n0\n0\n3 {k*50} {k*50} {k*50}\n"
            f"solar{k} source sun{k}\n0\n0\n4 {k*.035} 0 1 0.533\n"
            for k in range(1, 7))
        (self.cwd / "mirror.rad").write_text(lights +
            "void mirror flat\n0\n0\n3 1 1 1\n"
            "flat polygon plate\n0\n0\n12 -5 -5 0 5 -5 0 5 5 0 -5 5 0\n")
        (self.cwd / "mirror scene.oct").write_bytes(self.tool(
            "oconv", ["-f", "mirror.rad"]).stdout)
        (self.cwd / "mirror.mod").write_text("flat\n")
        (self.cwd / "normal.txt").write_text("0 0 1\n")
        (self.cwd / "view.pts").write_text("0 0 1 0 0 -1\n")
        args = ["-h", "-vf", "view.pts", "-S", "mirror.rad", "-M", "mirror.mod",
                "-N", "normal.txt", "--integrated-path-check", "--direct-specular-only",
                "--mirror-illuminance-output", "mirror Ev.mtx", "-t", "0", "-b", "2"]
        extra = ["--cross-term-output", "mirror.cross"]
        args += extra
        def run(n, side):
            for path in ("mirror Ev.mtx", "mirror.cross"):
                (self.cwd / path).unlink(missing_ok=True)
            r = self.tool("specularcontrast", args + [
                "--sun-disk-samples", str(side*side), "-n", str(n), "mirror scene.oct"])
            requested = min(n, os.cpu_count() or 1) if side > 1 else 1
            self.assertIn(("Windows reflection workers: %d" % requested).encode(), r.stderr)
            vals = list(map(float, r.stdout.split()))
            self.assertEqual(len(vals), 6)
            self.assertTrue(all(x > 0 for x in vals))
            self.assertEqual(len(set(vals)), 6)
            ev = (self.cwd / "mirror Ev.mtx").read_bytes()
            self.assertGreater(max(map(float, ev.split())), 0)
            cross = (self.cwd / "mirror.cross").read_bytes() if extra else b""
            return r.stdout, ev, cross
        self.assertEqual(run(1, 127), run(3, 127))
        run(8, 1)

    def test_specular_invalid_worker_does_not_hang(self):
        r = self.tool("specularcontrast", ["--_specular-worker", "0", "0"], check=False)
        self.assertNotEqual(r.returncode, 0)
        self.assertIn(b"invalid specular worker pipe", r.stderr)
