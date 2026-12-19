#!/usr/bin/env python3
"""Check sparse directional cross terms against a known Reinhart luminance field."""

import math
from pathlib import Path
import struct
import subprocess
import sys
import tempfile


def matrix(path, rows, ncomp):
    ncols = len(rows[0]) // ncomp
    path.write_text(
        f"#?RADIANCE\nNROWS={len(rows)}\nNCOLS={ncols}\nNCOMP={ncomp}\n"
        "FORMAT=ascii\n\n"
        + "".join(" ".join(map(str, row)) + "\n" for row in rows),
        encoding="ascii",
    )


def test_direct_sun(root, binary):
    scene = root / "sun.rad"
    scene.write_text(
        "void light solar\n0\n0\n3 100 100 100\n\n"
        "solar source sun\n0\n0\n4 0 -1 0 0.533\n",
        encoding="ascii",
    )
    with (root / "sun.oct").open("wb") as octree:
        subprocess.run(["oconv", "-f", scene], stdout=octree, check=True)
    (root / "view.pts").write_text("0 0 0 0 -1 0\n", encoding="ascii")
    for mode, settings, count in (
        ("batch", ["--sun-samples", "16"], 1),
        ("adaptive", ["--sun-disk-min-levels", "0", "--sun-disk-levels", "0"], 4),
    ):
        command = [binary, "-h", "-q", "-vf", "view.pts", "-S", "sun.rad",
                   "--sun-only", "--sun-mode", mode, *settings]
        baseline = subprocess.check_output([*command, "sun.oct"], cwd=root)
        corrected = subprocess.check_output(
            [*command, "--cross-term-output", "sun.cross", "sun.oct"], cwd=root)
        assert corrected == baseline
        data = (root / "sun.cross").read_bytes()
        assert struct.unpack_from("=III", data) == (0x45474331, 1, 1)
        records = list(struct.iter_unpack("=II4d", data[12:]))
        assert len(records) == count
        assert all(r[:2] == (0, 0) and r[3] < -0.99 for r in records)
        assert math.isclose(sum(r[-1] for r in records) * (179 * 100) / 2,
                            float(baseline), rel_tol=3e-4)
        print(f"PASS: direct-sun {mode} export ({len(records)} directions)")


def main(binary):
    with tempfile.TemporaryDirectory() as folder:
        root = Path(folder)
        # Default window faces -Y. Row 6 begins at 138; the apex is bin 144.
        alpha = 6.5 * math.pi / 15
        ring_direction = (0, -math.sin(alpha), math.cos(alpha))
        cap_direction = (0, -1, 0)
        cap_omega = 2 * math.pi * (1 - math.sin(7 * math.pi / 15))
        ring_omega = 2 * math.pi * (
            math.sin(7 * math.pi / 15) - math.sin(6 * math.pi / 15)
        ) / 6
        ring_denom = ring_omega * math.sin(alpha)
        total = [[0.0] * 6 for _ in range(145)]
        removed = [[0.0] * 6 for _ in range(145)]
        # At t=0 the residual is 600 and 200 cd/m^2, below the source threshold.
        # At t=1 the subtraction closes exactly.
        for patch, denom, luminance in ((138, ring_denom, 600), (144, cap_omega, 200)):
            total[patch] = [(luminance + 100) * denom / 179] * 6
            removed[patch] = [100 * denom / 179] * 3 + total[patch][3:]
        matrix(root / "V", [[1] * (145 * 3)] * 2, 3)
        matrix(root / "total", total, 3)
        matrix(root / "removed", removed, 3)
        matrix(root / "ev", [[1000, 1000]] * 2, 1)
        matrix(root / "explicit", [[5000, 5000]] * 2, 1)

        header = struct.pack("=III", 0x45474331, 2, 2)
        cap = struct.pack("=II4d", 0, 0, *cap_direction, 100)
        ring = struct.pack("=II4d", 0, 0, *ring_direction, 50)
        zero = struct.pack("=II4d", 0, 1, *cap_direction, 100)
        outside = struct.pack("=II4d", 0, 0, 0, 1, 0, 100)
        (root / "cap.cross").write_bytes(header + cap + zero)
        (root / "ring.cross").write_bytes(header + ring + outside)
        (root / "invalid.cross").write_bytes(header + cap[:-1])
        command = [binary, "-h", "-vd", "0", "-1", "0", "-wgroup", "-",
                   "-wVTotal", "V", "-wTDSTotal", "total",
                   "-wVDirect", "V", "-wTDSDirect", "removed",
                   "-wSpecularContrast", "explicit"]

        def run(*extra, check=True):
            return subprocess.run([*command, *extra, "ev"], cwd=root, text=True,
                                  capture_output=True, check=check)

        def dgp(contrast):
            return 5.87e-5 * 1000 + 0.092 * math.log10(
                1 + contrast / 1000**1.87
            ) + 0.159

        base = list(map(float, run().stdout.split()))
        assert len(base) == 4 and all(abs(x - dgp(5000)) < 2e-6 for x in base)
        corrected = list(map(float, run("-wCrossTermSamples", "cap.cross",
                                         "-wCrossTermSamples", "ring.cross").stdout.split()))
        expected = dgp(5000 + 100 * 200 + 50 * 600)
        assert abs(corrected[0] - expected) < 2e-6, (corrected, expected)
        assert corrected[1:] == base[1:], (base, corrected)
        invalid = run("-wCrossTermSamples", "invalid.cross", check=False)
        assert invalid.returncode and "invalid cross-term data" in invalid.stderr
        print(f"PASS: cross-term DGP {corrected[0]:.8f}; baseline {base[0]:.8f}")
        direct = Path(binary).with_name("directlobecontrast")
        if direct.is_file():
            test_direct_sun(root, direct)


if __name__ == "__main__":
    main(str(Path(sys.argv[1]).resolve()))
