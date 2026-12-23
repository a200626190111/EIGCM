"""Package the Linux command-line tools from an existing CMake build."""
import argparse
from pathlib import Path
import shutil
import subprocess
import tarfile
import tempfile

from package_windows import ROOT, TOOLS, demo_cases


def package(build, archive, manifest):
    with tempfile.TemporaryDirectory() as tmp:
        dest = Path(tmp) / "EIGCM"
        (dest / "bin").mkdir(parents=True)
        for name in TOOLS:
            shutil.copy2(build / "bin" / name, dest / "bin")
        shutil.copytree(build / "lib", dest / "lib", ignore=shutil.ignore_patterns("*.csh"))
        files = (manifest.read_bytes() if manifest else
                 subprocess.check_output(["git", "ls-files", "-z", "cases"], cwd=ROOT))
        names = set(files.decode("utf-8").rstrip("\0").split("\0"))
        if any(not name.startswith("cases/") or ".." in Path(name).parts for name in names):
            raise ValueError("Expected a git ls-files -z cases manifest")
        names.update(["License.txt", "NOTICE.md", "eigcm_scheduler_example.cfg",
                      "cases/C2-tensortree-prism/eigcm_mixed.cfg", "docs/CONFIGURATION.md"])
        for name in sorted(names):
            (dest / name).parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(ROOT / name, dest / name)
        demo_cases(dest)
        exe = dest / "eigcm"
        exe.write_text((ROOT / "eigcm_scheduler.py").read_text(encoding="utf-8"), encoding="utf-8")
        exe.chmod(0o755)
        for cfg in list((dest / "cases").glob("C*/*.cfg")) + [dest / "eigcm_scheduler_example.cfg"]:
            text = cfg.read_text(encoding="utf-8").replace("shell = bash", "shell = native")
            # Prefer the bundled gendaymtx and dcglare2 with time-window support.
            text = text.replace("path_prepend = ../../build/bin:/usr/local/bin", "path_prepend =")
            cfg.write_text(text, encoding="utf-8")
        (dest / "README.txt").write_text("""EIGCM 0.3.12 | Linux x86-64

Repeated runs in the same output directory reuse completed steps when
their commands and files match. Changing the view directions can keep
daylight matrices. Changing the daily time window can keep both view and
daylight matrices. The first run rebuilds outputs without cache records.
Use `--force` for independent timing runs or after changing external
files that the scheduler cannot track.

For supported scenes, `specularcontrast` skips redundant rough reflection
branches when only one reflection is allowed. It keeps the direct lighting
calculation at the reflecting surface. Rays that permit two reflections
retain the original sampling procedure. The experimental solar disk
visibility check remains off by default. See docs/CONFIGURATION.md.

Views at the same eye position can now share fine sampling grids for
rough reflections. Each view retains its own visibility and solid-angle
weights. Sampling settings are unchanged.

Batch direct-sun calculations now share solar disk samples across views
at the same eye position. Directions retain their own illuminance and
glare weights. Very small openings and values near a glare threshold
can give different results. To use per-view sampling, append
`--no-share-sun` to `extra_args` in `[directlobecontrast]`.
Rough reflections now skip unused fine directions earlier.
Run with `--force` to refresh cached results after upgrading.

Hourly DGP now includes a timestamped CSV. Add --set time.start=08:00
--set time.end=18:00 to select daylight records from 08:00 up to 18:00
exclusive every day.

directlobecontrast reads its diagnostic environment switches once at
process startup. Sampling settings remain unchanged.

Linux specularcontrast now sends up to 64 independent targeted rays per
worker request. Each ray retains its own target and output. Set scene.nproc
to the worker limit. Use 1 for serial tracing. Recompute with --force
after upgrading. No case configuration changes are required.

Built for Ubuntu 22.04. Requires Python 3.8+, glibc, libgcc and libstdc++.
Keep the extracted directories together. Run from the EIGCM directory.

./eigcm inspect cases/C3-electrochromic/demo.cfg
./eigcm run cases/C3-electrochromic/demo.cfg
cat cases/C3-electrochromic/output_demo/dgp_annual.mtx

The two rows are directions at a single location. Columns represent
10:30, 11:30 and 12:30 on 1 January in Shanghai. All four cases have a
demo.cfg for a short test and an eigcm.cfg for annual analysis.
Use only trusted scene files. See docs/CONFIGURATION.md for details.
""", encoding="utf-8")
        archive.parent.mkdir(parents=True, exist_ok=True)
        with tarfile.open(archive, "w:gz", compresslevel=6) as out:
            out.add(dest, arcname="EIGCM")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("build", type=Path)
    parser.add_argument("archive", type=Path)
    parser.add_argument("--manifest", type=Path, help="Optional git ls-files -z cases output")
    args = parser.parse_args()
    package(args.build.resolve(), args.archive.resolve(), args.manifest)
