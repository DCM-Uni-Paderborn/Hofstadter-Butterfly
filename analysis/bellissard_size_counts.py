"""State counts in the two fixed 30-degree windows of the Bellissard review."""

import argparse
import csv
import sys
from pathlib import Path

import numpy as np

from graphene_inertia import run, sites, thresholds

DATA = Path(__file__).resolve().parents[1] / "data"
ANGLE = 30.0
DISTANCES = (0.99, 0.97)
SMALL = (20, 25, 30)
LARGE = (25, 50, 75, 100, 150)


def archive():
    """Read only the 30-degree slice. Keep the two endpoint counts separate."""
    records = {}
    with (DATA / "angular/ids_counts.csv").open() as source:
        for row in csv.DictReader(source):
            if float(row["angle_deg"]) != ANGLE:
                continue
            r, d = int(row["R"]), float(row["d"])
            cuts = tuple(float(row["x" + i]) for i in "123")
            counts = tuple(int(row["count" + i]) for i in "123")
            if cuts != thresholds(ANGLE, d) or (r, d) in records:
                raise ValueError(f"Unexpected thresholds or duplicate row for {r}, {d}")
            records[r, d] = (int(row["M"]), counts)
    if set(records) != {(r, d) for r in LARGE for d in DISTANCES}:
        raise ValueError("Incomplete or unexpected radius series")
    return records


def dense(r, d, xyz, cuts):
    """Use the full-range spectra underlying the two plateau panels."""
    with np.load(DATA / f"bellissard_robustness/R{r}_controls.npz") as f:
        (di,) = np.flatnonzero(f["distances"] == d)
        (ti,) = np.flatnonzero(f["angles_degrees"] == ANGLE)
        spectrum = f["eigenvalues"][di, ti]
        if f["xi"] != 0.03 or len(spectrum) != len(xyz):
            raise ValueError("Inconsistent hopping range or dimension")
        points = xyz[: len(xyz) // 2, :2]
        if set(map(tuple, np.round(points, 9))) != set(
            map(tuple, np.round(f["sites"], 9))
        ):
            raise ValueError("Disk geometries differ")
        counts = tuple(np.searchsorted(spectrum, cuts, side="left"))
        if counts[0] != counts[2]:
            raise ValueError(f"Window not empty for {r}, {d}")
        return len(spectrum), counts


def table(recompute):
    saved = {} if recompute else archive()
    for r in sorted(set(SMALL + LARGE)):
        for d in DISTANCES:
            cuts = thresholds(ANGLE, d)
            xyz = sites(r, ANGLE, d)
            checks = []
            if r in SMALL:
                checks.append(dense(r, d, xyz, cuts))
            if (r, d) in saved:
                checks.append(saved[r, d])
            if recompute or r in SMALL:
                for axis in (0, 1):
                    result = run((r, ANGLE, d, axis))
                    checks.append((result[3], result[-3:]))
            m, counts = checks[0]
            lo, mid, hi = counts
            if len(set(checks)) != 1 or len(xyz) != m or not 0 <= lo <= mid <= hi <= m:
                raise ValueError(f"Inconsistent state counts for {r}, {d}: {checks}")
            yield r, m, d, cuts[0], cuts[2], lo, hi, hi - lo, f"{(hi - lo) / m:.10g}"


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--recompute",
        action="store_true",
        help="Run both strip orderings at every radius without using the archived counts",
    )
    args = parser.parse_args()
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(
        "R_over_a,sites,d_over_a,lower,upper,below_lower,below_upper,levels,levels_per_site".split(
            ","
        )
    )
    writer.writerows(table(args.recompute))
