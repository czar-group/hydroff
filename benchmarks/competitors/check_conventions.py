"""Check each competitor's conventions against hydroff on small cases.

Run from hydroff/ after build.sh, with the competitor locations given:

    python benchmarks/competitors/check_conventions.py --bin DIR [--out FILE]

DIFOFA and MuMuPy (equal masses) return a real number, so the comparison is of |F|. For DIFOFA and MuMuPy with the axis along the beam,
hydroff's general form factor is evaluated at theta_q = pi/2; with the axis along q, the aligned one.
"""

from __future__ import annotations

import argparse
import json
import math
import subprocess
import tempfile
from pathlib import Path

import hydroff

Q = "0.66"
CASES = [  # (n1, l1, m1, n2, l2, m2); the first five are those of TABLE_2 in tests/earlier_reference.py
    (2, 1, 1, 2, 1, 1), (3, 2, 1, 4, 2, 1), (4, 2, 2, 3, 2, 2), (10, 9, 1, 9, 1, 1), (12, 5, 2, 11, 4, 2),
    (1, 0, 0, 1, 0, 0), (2, 0, 0, 1, 0, 0), (3, 1, 0, 2, 1, 0), (5, 3, 1, 4, 2, 1), (3, 2, -1, 2, 1, -1),
    (3, 2, 1, 2, 1, 0), (6, 4, 2, 5, 3, 1),
]


def run(cmd: list[str]) -> list[list[str]]:
    out = subprocess.run(cmd, check=True, capture_output=True, text=True).stdout
    return [line.split() for line in out.splitlines() if line.strip()]


def rel(a: float, b: float) -> float:
    return abs(abs(a) - abs(b)) / abs(b) if b else abs(a)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--bin", required=True)
    ap.add_argument("--out")
    args = ap.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        fort = Path(tmp) / "cases.txt"
        fort.write_text("".join(f"{n1} {l1} {m1} {n2} {l2} {m2} {Q}\n" for n1, l1, m1, n2, l2, m2 in CASES))
        difofa = [float(r[-1]) for r in run([f"{args.bin}/difofa_driver", "list", str(fort)])]
        mumu = {(axis, method): [float(r[-1]) for r in run([f"{args.bin}/mumupy_driver", "list", str(fort),
                                                            str(axis), str(method)])]
                for axis in (0, 1) for method in (1, 2, 3)}
    rows = []
    for i, (n1, l1, m1, n2, l2, m2) in enumerate(CASES):
        res = hydroff.compute((n1, l1, m1), (n2, l2, m2), "1", Q, ("form_factor_aligned", "form_factor_general"), digits=20)
        aligned = abs(complex(res.form_factor_aligned))
        perp = abs(complex(res.form_factor_general.evaluate("pi/2", "0", digits=20)))
        row = {"case": [n1, l1, m1, n2, l2, m2], "hydroff_aligned": aligned, "hydroff_perpendicular": perp,
               "difofa": difofa[i], "difofa_vs_perpendicular": rel(difofa[i], perp)}
        for (axis, method), vals in mumu.items():
            ref = aligned if axis == 0 else perp
            row[f"mumupy_axis{axis}_method{method}"] = vals[i]
            row[f"mumupy_axis{axis}_method{method}_vs_hydroff"] = rel(vals[i], ref)
        rows.append(row)
        print(f"{str(row['case']):26s} aligned {aligned:.6e} perp {perp:.6e} | DIFOFA {row['difofa_vs_perpendicular']:.1e}"
              f" | MuMuPy q-axis {row['mumupy_axis0_method1_vs_hydroff']:.1e} {row['mumupy_axis0_method2_vs_hydroff']:.1e}"
              f" {row['mumupy_axis0_method3_vs_hydroff']:.1e} perp-axis {row['mumupy_axis1_method1_vs_hydroff']:.1e}")
    if args.out:
        # a code that failed (NaN or overflow) is recorded as null with a status, not as non-standard NaN
        clean = [{k: (None if isinstance(v, float) and not math.isfinite(v) else v) for k, v in row.items()}
                 | {"failed_codes": sorted(k for k, v in row.items() if isinstance(v, float) and not math.isfinite(v))}
                 for row in rows]
        Path(args.out).write_text(json.dumps({"q": Q, "rho": "1", "rows": clean}, indent=1) + "\n",
                                  encoding="utf-8", newline="\n")


if __name__ == "__main__":
    main()
