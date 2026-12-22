"""Angular spectral distances from the published state lists, no SCF reruns."""

import csv
from collections import defaultdict
from pathlib import Path

import numpy as np
from scipy.ndimage import gaussian_filter1d
from scipy.spatial.distance import pdist
from scipy.stats import wasserstein_distance

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data/dft_audit"
OUT = ROOT / "data/angular"
FIG = ROOT / "figures"
HA = 27.211384
SIGMA = 0.02 / np.sqrt(2)
D = (3.0, 2.55, 2.20)
FLAGS = (
    "scf_converged",
    "program_ended",
    "alpha_rows_match_output",
    "beta_rows_match_output",
)


def table(name, rows):
    OUT.mkdir(exist_ok=True)
    with (OUT / f"{name}.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def inventory():
    groups = defaultdict(dict)
    with (DATA / "calculations.csv").open() as stream:
        for r in csv.DictReader(stream):
            if all(r.get(flag) == "True" for flag in FLAGS):
                n = {1250: 25, 5000: 50}[int(r["lower_c"])]
                key = n, r["basis"].split("-")[0], float(r["separation_angstrom"])
                i = int(r["index"])
                assert i not in groups[key] and 0 <= i <= 50
                assert np.isclose(float(r["angle_deg"]), 30 + 0.6 * i)
                groups[key][i] = r
    return groups


def states(group, indices):
    """E-E_F in eV, lower p_z, lower all-orbital, and spin (0 alpha, 1 beta)."""
    name = next(iter(group.values()))["series"].replace("/", "__")
    with np.load(DATA / "spectra" / (name + ".npz"), allow_pickle=False) as archive:
        for i in indices:
            r = group[i]
            assert r["alpha_fermi_ha"] == r["beta_fermi_ha"]
            spins = []
            for j, spin in enumerate(("alpha", "beta")):
                k = f"i{i:03d}_{spin}"
                val = archive[k]
                assert (
                    len(val) == int(r[spin + "_output_mos"]) == int(r[spin + "_rows"])
                )
                assert np.isclose(archive[k + "_angle_deg"], 30 + 0.6 * i)
                ef = float(archive[k + "_fermi_ha"])
                assert ef == float(r[spin + "_fermi_ha"])
                e = (val[:, 0] - ef) * HA
                assert e[0] < -7.5 and e[-1] > 0.5 and np.all(np.diff(e) >= 0)
                assert np.isclose(e[-1], float(r[spin + "_emax_ev"]))
                assert np.isfinite(val).all() and np.min(val[:, 2]) >= 0
                spins.append(np.column_stack([e, val[:, 2:], np.full(len(e), j)]))
            yield np.concatenate(spins)


def spectrum(x, observable="pz", step=0.002, sigma=SIGMA, limits=(-7.0, 2.0)):
    """Linear deposition onto nodes, followed by Gaussian convolution."""
    start, stop = limits
    pad = int(np.ceil(8 * sigma / step)) + 2
    bins = round((stop - start) / step) + 1
    grid = start + step * np.arange(bins)
    if observable in ("alpha", "beta"):
        x = x[x[:, 3] == int(observable == "beta")]
    pos = (x[:, 0] - start) / step + pad
    use = (pos >= 0) & (pos < bins + 2 * pad - 1)
    left = np.floor(pos[use]).astype(int)
    fraction = pos[use] - left
    weights = (
        np.ones(use.sum())
        if observable == "count"
        else x[use, 2 if observable == "layer" else 1]
    )
    mass = np.bincount(
        left, weights * (1 - fraction), minlength=bins + 2 * pad
    ) + np.bincount(left + 1, weights * fraction, minlength=bins + 2 * pad)
    y = gaussian_filter1d(mass, sigma / step, mode="constant", truncate=8)
    return grid, y[pad:-pad] / step


def window(grid, curves, low=-4.0, high=0.0):
    mask = (grid >= low - 1e-10) & (grid <= high + 1e-10)
    y = curves[:, mask].copy()
    y[:, [0, -1]] *= 0.5
    totals = y.sum(axis=1, keepdims=True)
    assert np.min(totals) > 0
    return grid[mask], y / totals


def distance(grid, y):
    """Integrate differences of empirical CDFs of the gridded distributions."""
    c = np.cumsum(y, axis=1)
    np.testing.assert_allclose(c[:, -1], 1, atol=1e-12, rtol=0)
    d = pdist(c[:, :-1], metric="cityblock") * (grid[-1] - grid[0]) / (len(grid) - 1)
    assert abs(d[0] - wasserstein_distance(grid, grid, y[0], y[1])) < 1e-11
    return d


def centered(grid, y):
    # Translate each discrete distribution by minus its mean. A common shift of
    # the origin is immaterial. Redistribute linearly with sub-grid precision.
    shift = (y @ grid) / (grid[1] - grid[0])
    shift = shift.max() - shift
    z = np.zeros((len(y), len(grid) + int(np.ceil(shift.max())) + 1))
    for j, delta in enumerate(shift):
        k = int(delta)
        z[j, k : k + len(grid)] += y[j] * (1 - delta + k)
        z[j, k + 1 : k + len(grid) + 1] += y[j] * (delta - k)
    return distance(np.arange(z.shape[1]) * (grid[1] - grid[0]), z)


def samples(groups):
    small = sorted(set.intersection(*(set(g) for k, g in groups.items() if k[0] == 25)))
    large = sorted(set.intersection(*(set(g) for k, g in groups.items() if k[0] == 50)))
    sizes = sorted(
        set.intersection(*(set(groups[n, "SZV", d]) for n in (25, 50) for d in D))
    )
    return {25: small, 50: large, "size": sizes}


def summarize(groups):
    sets = samples(groups)
    assert (len(groups), sum(map(len, groups.values()))) == (16, 793)
    print("Matched angles", {n: len(v) for n, v in sets.items()})
    rows, selections, controls = [], [], []
    for key in sorted(groups):
        n, basis, d = key
        group = groups[key]
        indices = sorted(group)
        raw = list(states(group, indices))
        angles = np.round(30 + 0.6 * np.array(indices), 1)
        frac = np.array(
            [int(group[i]["upper_c"]) / int(group[i]["lower_c"]) for i in indices]
        )
        for i, a, f in zip(indices, angles, frac):
            selections.append(
                {
                    "size": n,
                    "basis": basis,
                    "d": d,
                    "index": i,
                    "angle": a,
                    "coverage": f,
                    "primary": int(i in sets[n]),
                    "size_test": int(basis == "SZV" and d in D and i in sets["size"]),
                }
            )
        curves = {}
        for label, obs, w, h in (
            ("pz", "pz", 1, 0.002),
            ("count", "count", 1, 0.002),
            ("alpha", "alpha", 1, 0.002),
            ("beta", "beta", 1, 0.002),
            ("layer", "layer", 1, 0.002),
            ("double", "pz", 2, 0.002),
            ("fine", "pz", 1, 0.001),
        ):
            pairs = [spectrum(x, obs, h, SIGMA * w, (-7.0, 0.0)) for x in raw]
            curves[label] = pairs[0][0], np.stack([y for _, y in pairs])
        for series, sel in [("primary", sets[n]), ("size", sets["size"])]:
            if series == "size" and (d not in D or basis != "SZV"):
                continue
            pick = np.isin(indices, sel)
            assert pick.sum() == len(sel)
            identity = {
                "sample": series,
                "size": n,
                "basis": basis,
                "d": d,
                "angles": len(sel),
            }
            result = identity.copy()
            for label, (grid, y) in curves.items():
                g, mass = window(grid, y[pick])
                dist = distance(g, mass)
                result[label] = np.median(dist)
                if label != "pz":
                    continue
                result["centered"] = np.median(centered(g, mass))
                for name, lo, hi in (
                    ("wide", -7, 0),
                    ("narrow", -3, 0),
                    ("below", -4, -0.2),
                ):
                    result[name] = np.median(distance(*window(grid, y[pick], lo, hi)))
                result["inner"] = np.median(
                    distance(g, mass[(np.array(sel) > 0) & (np.array(sel) < 50)])
                )
                mismatch = pdist(frac[pick, None], "cityblock")
                diff_angle = pdist(angles[pick, None], "cityblock")
                for stride in (1, 5):
                    same = np.isclose(diff_angle, 0.6 * stride)
                    result[f"step{stride}"] = np.median(dist[same])
                    result[f"pairs{stride}"] = int(same.sum())
                result["median_angle"] = np.median(diff_angle)
                result["max_grid_change"] = abs(
                    result["pz"]
                    - np.median(
                        distance(*window(curves["fine"][0], curves["fine"][1][pick]))
                    )
                )
                result["valid"] = len(indices)
                cutoff = [
                    min(float(r[spin + "_emax_ev"]) for spin in ("alpha", "beta"))
                    for r in group.values()
                ]
                result["min_end"], result["max_end"] = min(cutoff), max(cutoff)
                # Keep the same pairs at all separations within a size.
                for limit in (0.01, 0.02):
                    keep = mismatch <= limit + 1e-12
                    assert np.count_nonzero(keep) > 0
                    controls.append(
                        dict(
                            **identity,
                            tolerance=limit,
                            pairs=int(keep.sum()),
                            median_angle=np.median(diff_angle[keep]),
                            median_pz=np.median(dist[keep]),
                        )
                    )
                result["pairs"] = len(dist)
                result["matched"] = np.median(dist[mismatch <= 0.01 + 1e-12])
                result["matched_pairs"] = int(
                    np.count_nonzero(mismatch <= 0.01 + 1e-12)
                )
            rows.append(result)
            print(
                series,
                n,
                basis,
                d,
                "meV",
                [
                    round(1000 * result[k], 2)
                    for k in (
                        "pz",
                        "count",
                        "centered",
                        "matched",
                        "wide",
                        "narrow",
                        "fine",
                    )
                ],
                flush=True,
            )
    table("distances", rows)
    table("angles", selections)
    table("coverage", controls)
    for n in (25, 50):
        for i in sets[n]:
            assert (
                len(
                    {
                        (g[i]["upper_c"], g[i]["hydrogen"])
                        for k, g in groups.items()
                        if k[0] == n
                    }
                )
                == 1
            )
    return rows


def model(d):
    with np.load(ROOT / f"data/tb_reproduction/R25_d{d}_xi0.03.npz") as raw:
        np.testing.assert_allclose(np.degrees(raw["theta"]), np.arange(41) * 1.5)
        x = raw["eigenvalues"][20:]
        assert x.shape == (21, 3020) and np.all(np.diff(x, axis=1) >= 0)
        return x, raw["sites"]


def reference():
    with np.load(ROOT / "data/bellissard_robustness/R25_controls.npz") as raw:
        np.testing.assert_allclose(raw["sites"], model(0.97)[1])
        return raw["monolayer_eigenvalues"]


def tb():
    rows = []
    mono = reference()
    for d in (0.99, 0.98, 0.97):
        a, _ = model(d)
        w = pdist(a, "cityblock") / a.shape[1]
        assert abs(w[0] - wasserstein_distance(a[0], a[1])) < 1e-12
        diff = np.abs(a - np.repeat(mono, 2)).mean(axis=1)
        rows.append(
            {
                "d": d,
                "angles": len(a),
                "pairs": len(w),
                "full": np.median(w),
                "inner": np.median(pdist(a[1:-1], "cityblock")) / a.shape[1],
                "uncoupled": np.median(diff),
            }
        )
    table("model", rows)
    print(rows)


if __name__ == "__main__":
    summarize(inventory())
    tb()
