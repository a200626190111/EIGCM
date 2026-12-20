"""Bundle the native tools, scheduler, libraries and reproducible test inputs."""
import argparse
import configparser
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import zipfile

ROOT = Path(__file__).resolve().parents[1]
TOOLS = "rfluxmtx rcontrib oconv gendaymtx rtrace dctimestep rmtxop dcglare2 directlobecontrast specularcontrast ttsuncontrast bsdf2reinhart rcrop getinfo rlam rcollate xform".split()


def demo_cases(dest):
    common = dest / "cases/common"
    wea = (common / "shanghai.wea").read_text().splitlines()
    pts = (common / "views.pts").read_text().splitlines()
    (common / "demo.wea").write_text("\n".join(wea[:6] + wea[16:19]) + "\n")
    (common / "demo.pts").write_text("\n".join(pts[4:6]) + "\n")
    for path in (dest / "cases").glob("C*/eigcm.cfg"):
        cfg = configparser.ConfigParser(interpolation=None)
        cfg.read(path, encoding="utf-8")
        cfg["scene"].update(out="./output_demo", views="../common/demo.pts",
                            weather="../common/demo.wea", nproc="2")
        cfg["runtime"].update(shell="native", path_prepend="")
        cfg["workflow"]["quality"] = "draft"
        cfg["radiance"].update(background_ad="8192", background_lw="0.000025",
                               daylight_c="32", daylight_ad="128", view_ad="4096")
        if "bsdf" in cfg:
            cfg["bsdf"].update(bsdf_matrix_samples="128", sun_ad="4096", sun_samples="32")
        with path.with_name("demo.cfg").open("w", encoding="utf-8") as out:
            cfg.write(out)


def launcher(dest):
    (dest / "Run_demo.cmd").write_text(r"""@echo off
setlocal
cd /d "%~dp0"
eigcm.exe run cases\C3-electrochromic\demo.cfg --force
set status=%errorlevel%
if %status%==0 type cases\C3-electrochromic\output_demo\dgp_annual.mtx
if /i not "%~1"=="--no-pause" pause
exit /b %status%
""", encoding="ascii")


def package(build, archive):
    with tempfile.TemporaryDirectory(dir=build) as tmp:
        dest = Path(tmp) / "EIGCM"
        shutil.copytree(build / "dist/eigcm", dest)
        (dest / "bin").mkdir()
        for tool in TOOLS:
            shutil.copy2(build / "bin" / (tool + ".exe"), dest / "bin")
        shutil.copytree(build / "lib", dest / "lib", ignore=shutil.ignore_patterns("*.csh"))
        files = subprocess.check_output(["git", "ls-files", "-z", "cases"], cwd=ROOT)
        names = set(files.decode("utf-8").rstrip("\0").split("\0"))
        names.update(["License.txt", "NOTICE.md", "eigcm_scheduler_example.cfg",
                      "cases/C2-tensortree-prism/eigcm_mixed.cfg", "docs/WINDOWS.md",
                      "docs/CONFIGURATION.md"])
        for name in sorted(names):
            (dest / name).parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(ROOT / name, dest / name)
        for name in ("LICENSE_PYTHON.txt", "LICENSE.txt", "LICENSE"):
            license_file = Path(sys.base_prefix) / name
            if license_file.is_file():
                shutil.copy2(license_file, dest / "LICENSE_PYTHON.txt")
                break
        else:
            raise FileNotFoundError("Missing Python license")
        import ziglang
        shutil.copy2(Path(ziglang.__file__).parent / "LICENSE", dest / "LICENSE_ZIG.txt")
        shutil.copy2(dest / "docs/WINDOWS.md", dest / "README.txt")
        demo_cases(dest)
        launcher(dest)
        archive.parent.mkdir(parents=True, exist_ok=True)
        with zipfile.ZipFile(archive, "w", zipfile.ZIP_DEFLATED) as z:
            for path in sorted(dest.rglob("*")):
                if path.is_file():
                    z.write(path, path.relative_to(tmp))
        print(archive.resolve())


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("build", type=Path)
    parser.add_argument("archive", type=Path)
    args = parser.parse_args()
    package(args.build.resolve(), args.archive.resolve())
