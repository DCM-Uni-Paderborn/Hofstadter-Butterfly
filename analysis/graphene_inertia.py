"""State counts from block inertia, without diagonalizing the full disk."""

import argparse
import csv
from concurrent.futures import ProcessPoolExecutor
from itertools import product
from pathlib import Path

import numpy as np
from scipy.linalg.lapack import dsytrf, dsytrs
from scipy.spatial.distance import cdist

STAR = np.degrees(np.arccos(11 / 14))
ANGLES = (38.0, STAR, 38.25, 38.5, 30.0)
RADII = (25, 50, 75, 100, 150)
OUT = Path(__file__).resolve().parents[1] / "data/angular"


def thresholds(angle, d):
    if angle == 30:
        return (3.20, 3.25, 3.32) if d == 0.97 else (2.86, 2.875, 2.893)
    return (2.80, 3.0, 3.20) if d == 0.97 else (2.60, 2.615, 2.63)


def sites(radius, angle, d):
    # Integer test of 4 * (x**2 + y**2) avoids dropping rim sites.
    grid = np.arange(-radius - 2, radius + 3)
    i, j, b = np.meshgrid(grid, grid, [0, 1])
    u, v = 2 * i + j, 3 * j + 2 * b
    keep = 3 * u**2 + v**2 <= 4 * radius**2
    p = np.column_stack((np.sqrt(3) * u[keep], v[keep])) / 2
    c, s = np.cos(np.radians(angle)), np.sin(np.radians(angle))
    xy = np.vstack((p, p @ np.array([[c, s], [-s, c]])))
    return np.column_stack((xy, np.repeat([0.0, d], len(p))))


def coupling(p, q):
    r = cdist(p, q)
    r[(r == 0) | (r > 2.05)] = np.inf
    return np.exp((1 - r) / 0.03)


def factor(a):
    # LAPACK lower triangle: negative pivot indices occur in pairs.
    f, piv, info = dsytrf(a, lower=1, lwork=64 * len(a), overwrite_a=1)
    if info:
        raise ArithmeticError(f"singular diagonal block ({info})")
    diag = f.diagonal()
    count = np.count_nonzero(diag[piv > 0] < 0)
    pairs = np.flatnonzero(piv < 0)[::2]
    x, y = diag[pairs], diag[pairs + 1]
    det = x * y - f[pairs + 1, pairs] ** 2
    if np.any(det == 0):
        raise ArithmeticError("singular 2 by 2 pivot")
    count += np.count_nonzero(det < 0) + 2 * np.count_nonzero((det > 0) & (x < 0))
    return f, piv, count


def run(job):
    radius, angle, d, axis, *override = job
    energies = tuple(override) or thresholds(angle, d)
    xyz = sites(radius, angle, d)
    width = (2.05, 2.31)[axis]
    ids = np.floor((xyz[:, axis] + radius) / width).astype(int)
    strips = np.split(xyz[np.argsort(ids)], np.cumsum(np.bincount(ids))[:-1])
    counts = [0] * len(energies)
    updates = [0.0] * len(energies)
    for i, block in enumerate(strips):
        a = coupling(block, block)
        if i + 1 < len(strips):
            b = coupling(block, strips[i + 1])
            active = np.any(b != 0, axis=0)
            b = b[:, active]
        for j, energy in enumerate(energies):
            mat = a - updates[j]
            mat.flat[:: len(mat) + 1] -= energy
            f, piv, neg = factor(np.asfortranarray(mat))
            counts[j] += neg
            if i + 1 < len(strips):
                z, info = dsytrs(f, piv, b, lower=1)
                if info:
                    raise ArithmeticError("failed triangular solve")
                update = np.zeros((len(active), len(active)))
                update[np.ix_(active, active)] = b.T @ z
                updates[j] = (update + update.T) / 2
    if sorted(counts) != counts:
        raise ArithmeticError("non-monotone count")
    return (radius, f"{angle:.12f}", d, len(xyz), *energies, *counts)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--axis", type=int, choices=[0, 1], default=0)
    parser.add_argument("--out", type=Path)
    parser.add_argument(
        "--fine",
        action="store_true",
        help="Recompute the paired scan around arccos(11/14)",
    )
    args = parser.parse_args()
    jobs = list(product(RADII[::-1], ANGLES, [0.97, 0.99], [args.axis]))
    if args.fine:
        angles = STAR + np.r_[np.arange(-12, 13) * 0.005, -0.08, 0.08]
        jobs = [
            (r, t, 0.97, args.axis, 2.9, 2.975, 3.0, 3.025, 3.1)
            for r in RADII[1:]
            for t in (np.r_[angles, 38.25, 2 * STAR - 38.25] if r >= 100 else angles)
        ]
        if args.axis == 1:
            jobs = [
                j
                for j in jobs
                if j[0] >= 100 and round(abs(j[1] - STAR), 6) in (0.015, 0.035)
            ]
    path = args.out or OUT / (
        "ids_cross.csv"
        if args.fine and args.axis
        else "ids_fine.csv" if args.fine else "ids_counts.csv"
    )
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        results = sorted(pool.map(run, jobs))
    with path.open("w", newline="") as file:
        writer = csv.writer(file, lineterminator="\n")
        if args.fine:
            writer.writerow("R,angle_deg,d,M,N2900,N2975,N3000,N3025,N3100".split(","))
            results = [row[:4] + row[9:] for row in results]
        else:
            writer.writerow("R,angle_deg,d,M,x1,x2,x3,count1,count2,count3".split(","))
        writer.writerows(results)


if __name__ == "__main__":
    main()
