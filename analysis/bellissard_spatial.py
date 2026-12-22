"""Spatial tests for the finite plateau windows of the Bellissard review."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh
from scipy.spatial import cKDTree

from graphene_inertia import sites, thresholds

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data/bellissard_local"
# Numbers of Ritz pairs requested on either side of the window midpoint (total).
PAIRS = {
    (150, 0.97): 96,
    (150, 0.99): 44,
    (100, 0.97): 43,
    (100, 0.99): 32,
    (75, 0.97): 54,
    (75, 0.99): 20,
    (50, 0.97): 35,
}
WIDTHS = (2, 5, 10, 20)
BINS = np.arange(-150, 151, 2)
HEADER = "R,d,lo,hi,count,emin,emax,mean_r,exterior_norm," + ",".join(
    f"{key}{w}" for w in WIDTHS for key in ("fraction", "min", "mean", "max")
)


def radius(x):
    # Four times the squared in-plane radius is integral, also after rotation.
    return np.sqrt(np.rint(4 * np.sum(x[:, :2] ** 2, axis=1))) / 2


def groups(d):
    # Post hoc bins separate observed level clusters, not inferred gap edges.
    cuts = [2.860, 2.893] if d == 0.99 else [3.20, 3.201, 3.205, 3.210, 3.32]
    return zip(cuts[:-1], cuts[1:])


def solve(job):
    R, d, nlevels = job
    x = sites(R, 30, d)
    n = len(x)
    lo, _, hi = thresholds(30, d)
    i, j = cKDTree(x).query_pairs(2.05, output_type="ndarray").T
    dist = np.linalg.norm(x[i] - x[j], axis=1)
    h = coo_matrix((np.exp((1 - dist) / 0.03), (i, j)), shape=(n, n)).tocsc()
    h = h + h.T
    k = PAIRS[R, d]
    energy, vec = eigsh(
        h,
        k=k,
        sigma=(lo + hi) / 2,
        tol=2e-13,
        ncv=max(2 * k + 8, 75),
        v0=np.random.default_rng(625).standard_normal(n),
    )
    keep = (energy >= lo) & (energy < hi)
    u = vec[:, keep]
    e = energy[keep]
    if len(e) != nlevels:
        raise ValueError(f"{R}, {d}: expected {nlevels} levels, got {len(e)}")
    err = np.linalg.norm(h @ u - u * e, axis=0).max()
    orth = np.linalg.norm(u.T @ u - np.eye(len(e)))
    if not (err < 1e-10 and orth < 1e-10):
        raise ArithmeticError((err, orth))
    print(f"R={R} d={d} levels={len(e)} residual={err:.2g} orth={orth:.2g}", flush=True)

    # Matrix linking the original disk to the additional shell. The hopping
    # range is shorter than the shell width, so this includes all missing bonds.
    shell = sites(R + 3, 30, d)
    shell = shell[radius(shell) > R]
    cross = cKDTree(shell).sparse_distance_matrix(
        cKDTree(x), 2.05, output_type="coo_matrix"
    )
    cross.data = np.exp((1 - cross.data) / 0.03)
    leak = cross @ u
    rho = radius(x)
    rows, maps, track = [], {}, []
    for left, right in groups(d):
        sel = (e >= left) & (e < right)
        count = np.count_nonzero(sel)
        if not count:
            continue
        sub = u[:, sel]
        weight = (sub * sub).mean(axis=1)
        row = [
            R,
            d,
            left,
            right,
            count,
            e[sel].min(),
            e[sel].max(),
            rho @ weight,
            np.linalg.norm(leak[:, sel], 2),
        ]
        for width in WIDTHS:
            rim = rho > R - width
            outer = sub[rim]
            bounds = np.linalg.eigvalsh(outer.T @ outer)
            row.extend([rim.mean(), bounds.min(), weight[rim].sum(), bounds.max()])
        rows.append(row)
        if R == 150:
            maps[f"d{round(100*d)}_{round(1000*left)}"] = np.histogram2d(
                x[:, 1], x[:, 0], bins=(BINS, BINS), weights=weight
            )[0]
    # The same narrow, isolated cluster appears in three of the disks.
    if d == 0.97 and R >= 75:
        sel = (e >= 3.2049) & (e < 3.2050)
        if sel.sum() != 6:
            raise ValueError("Unexpected multiplicity near 3.20493")
        track = [
            R,
            sel.sum(),
            e[sel].min(),
            e[sel].max(),
            rho @ (u[:, sel] ** 2).mean(axis=1),
            np.linalg.norm(leak[:, sel], 2),
        ]
    return rows, maps, track


def read_csv(path):
    return np.genfromtxt(path, delimiter=",", names=True)


def calculate(target, workers):
    sizes = read_csv(DATA / "plateau_sizes.csv")
    wanted = {
        (int(r["R_over_a"]), r["d_over_a"]): int(r["levels"])
        for r in sizes
        if r["levels"]
    }
    if wanted.keys() != PAIRS.keys():
        raise ValueError("Check window list against the inertia counts")
    rows, maps, track = [], {}, []
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for records, images, cluster in pool.map(
            solve, [(r, d, wanted[r, d]) for r, d in PAIRS]
        ):
            rows.extend(records)
            maps.update(images)
            if cluster:
                track.append(cluster)
    target.mkdir(parents=True, exist_ok=True)
    for name, table, header in [
        ("windows", rows, HEADER),
        ("cluster", track, "R,count,emin,emax,mean_r,exterior_norm"),
    ]:
        np.savetxt(
            target / f"{name}.csv",
            sorted(table),
            delimiter=",",
            header=header,
            comments="",
            fmt="%.12g",
        )
    np.savez_compressed(target / "density.npz", **maps)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    calculate(args.out, args.workers)
