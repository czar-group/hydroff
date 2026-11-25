"""Comparison with Table 15 of Dewangan, Phys. Rep. 511 (2012) 1: n'^(3/2) times the 1s -> n's form
factor of hydrogen (equal masses, rho = 1) for n' up to 500, from his exact Jacobi-polynomial route.

His values are printed to four significant digits, so agreement is checked to that precision.
Run from the package root:  python validation/dewangan_table15.py
"""

from __future__ import annotations

import time

from _common import environment, peak_rss_mib, write
import hydroff

# Table 15 as printed (page 83), "Exact" column: Q -> {n': value}
TABLE_15 = {
    "0.1": {5: 7.913e-3, 10: 7.372e-3, 15: 7.277e-3, 50: 7.209e-3, 100: 7.204e-3, 500: 7.203e-3},
    "0.2": {5: 3.132e-2, 10: 2.295e-2, 15: 2.889e-2, 50: 2.863e-2, 100: 2.861e-2, 500: 2.860e-2},
    "0.4": {5: 1.185e-1, 10: 1.117e-1, 15: 1.106e-1, 50: 1.097e-1, 100: 1.096e-1, 500: 1.096e-1},
}


def four_digits(x: float) -> float:
    return float(f"{x:.3e}")


def main():
    records = []
    for q, row in TABLE_15.items():
        for n, printed in row.items():
            t0 = time.perf_counter()
            f = hydroff.compute((1, 0, 0), (n, 0, 0), "1", q, digits=15).form_factor_aligned
            seconds = time.perf_counter() - t0
            scaled = abs(complex(f)) * n ** 1.5
            rec = {"q": q, "n2": n, "printed": printed, "hydroff_scaled": scaled, "hydroff_F": str(f),
                   "agrees_to_printed_digits": four_digits(scaled) == printed, "seconds": round(seconds, 3)}
            records.append(rec)
            print(rec)
    write("dewangan_table15.json", {"environment": environment(), "peak_rss_mib": round(peak_rss_mib(), 1),
                                    "source": "Dewangan, Phys. Rep. 511 (2012) 1, Table 15, p. 83",
                                    "records": records})


if __name__ == "__main__":
    main()
