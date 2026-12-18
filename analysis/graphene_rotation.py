"""Spectral displacement versus rotation at fixed bilayer separation.

Rebuild the PRB angular comparison from printed states and disk eigenvalues.
All regrouping uses integer grid indices, never rounded floating-point angles.
"""

import csv
from itertools import combinations

import matplotlib
import numpy as np
from scipy.spatial.distance import pdist

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from graphene_distances import (
    FIG,
    OUT,
    D,
    centered,
    distance,
    inventory,
    model,
    samples,
    spectrum,
    states,
    table,
    window,
)
from graphene_figures import blue, orange, purple, save, teal

MODEL = (0.99, 0.98, 0.97)
EXAMPLES = (5, 25)  # 3 and 15 degrees for a 0.6 degree grid


def atomistic(group, indices):
    """Energies in meV, including a centroid-independent shape comparison."""
    raw = list(states(group, indices))
    result = {}
    for label in ("pz", "count"):
        grids, curves = zip(*(spectrum(x, label, limits=(-7.0, 0.0)) for x in raw))
        g, m = window(grids[0], np.stack(curves))
        result[label] = 1000 * distance(g, m)
        if label == "pz":
            result["centered"] = 1000 * centered(g, m)
            for tag, lo, hi in (
                ("wide", -7.0, 0.0),
                ("narrow", -3.0, 0.0),
                ("below", -4.0, -0.2),
            ):
                result["centered_" + tag] = 1000 * centered(
                    *window(grids[0], np.stack(curves), lo, hi)
                )
            result["centroid"] = 1000 * pdist((m @ g)[:, None], "cityblock")
            assert np.all(result["centroid"] <= result["pz"] + 1.0e-9)
        else:
            result["centered_count"] = 1000 * centered(g, m)
    return result


def group_by_step(sample, indices, spacing, values):
    """Store one record per increment. Columns use the order of D or MODEL."""
    left, right = np.asarray(list(combinations(indices, 2)), int).T
    lag = right - left
    midpoint = right + left  # twice the midpoint index
    maxstep = round(30 / spacing)
    np.testing.assert_array_equal(np.unique(lag), np.arange(1, maxstep + 1))
    records = []
    for metric, a in values.items():
        assert a.shape == (3, len(lag)) and np.isfinite(a).all()
        assert np.min(a) >= 0
        for k in range(1, maxstep + 1):
            pairs = lag == k
            r = {
                "sample": sample,
                "observable": metric,
                "step": k,
                "delta_deg": round(k * spacing, 1),
                "pairs": int(pairs.sum()),
            }
            quantiles = np.quantile(
                a[:, pairs], [0.25, 0.5, 0.75], axis=1, method="linear"
            )
            for j, stats in enumerate(quantiles.T):
                for label, val in zip(("q25", "median", "q75"), stats):
                    r[f"{label}_{j}"] = val
            if metric != "centroid":
                for j in (1, 2):
                    r[f"ratio_{j}"] = quantiles[1, j] / quantiles[1, j - 1]
            else:
                r["ratio_1"] = r["ratio_2"] = ""
            records.append(r)
    if sample != "primary50":
        return records, []
    common = np.intersect1d(*(midpoint[lag == k] for k in EXAMPLES))
    controls = []
    for k in EXAMPLES:
        for metric in ("pz", "centered", "count"):
            a = values[metric]
            for label, valid in [
                ("all", lag == k),
                ("midpoints", (lag == k) & np.isin(midpoint, common)),
            ]:
                selected_midpoints = np.sort(midpoint[valid])
                if label == "midpoints":
                    np.testing.assert_array_equal(selected_midpoints, common)
                x = a[:, valid]
                med = np.median(x, axis=1)
                # Omit an angle and all pairs involving it, not just a single pair.
                # Reselecting the common midpoints would define a different control.
                ratios = []
                if label == "all":
                    for i in indices:
                        keep = valid & (left != i) & (right != i)
                        loo = np.median(a[:, keep], axis=1)
                        ratios.append(loo[2] / loo[1])
                controls.append(
                    {
                        "selection": label,
                        "observable": metric,
                        "delta_deg": round(k * spacing, 1),
                        "pairs": int(valid.sum()),
                        "midpoint_deg": " ".join(
                            f"{30 + spacing * s / 2:.1f}" for s in selected_midpoints
                        ),
                        "median_0": med[0],
                        "median_1": med[1],
                        "median_2": med[2],
                        "ratio_2": med[2] / med[1],
                        "paired_median": np.median(x[2] / x[1]),
                        "loo_min": min(ratios, default=""),
                        "loo_max": max(ratios, default=""),
                    }
                )
    return records, controls


def analyze():
    groups = inventory()
    sel = samples(groups)
    results = []
    for name, n, ids in [
        ("primary50", 50, sel[50]),
        ("common25", 25, sel["size"]),
        ("common50", 50, sel["size"]),
    ]:
        spectra = [atomistic(groups[n, "SZV", d], ids) for d in D]
        data = {key: np.stack([v[key] for v in spectra]) for key in spectra[0]}
        rows, check = group_by_step(name, ids, 0.6, data)
        results.extend(rows)
        if check:
            table("rotation_controls", check)
    disks = np.stack([pdist(model(d)[0], "cityblock") / 3020 for d in MODEL])
    rows, _ = group_by_step("disk", range(21), 1.5, {"full": disks})
    results.extend(rows)
    table("rotation", results)
    with (OUT / "distances.csv").open() as fp:
        ref = {
            float(r["d"]): r
            for r in csv.DictReader(fp)
            if r["sample"] == "primary" and r["size"] == "50"
        }
    primary = [
        r for r in results if r["sample"] == "primary50" and r["observable"] == "pz"
    ]
    assert sum(r["pairs"] for r in primary) == 903
    for k in (1, 5):
        row = primary[k - 1]
        for j, d in enumerate(D):
            np.testing.assert_allclose(
                row[f"median_{j}"], 1000 * float(ref[d][f"step{k}"]), atol=1e-8, rtol=0
            )
            assert row["pairs"] == int(ref[d][f"pairs{k}"])
    return results


def select(rows, sample, observable):
    return [r for r in rows if r["sample"] == sample and r["observable"] == observable]


def series(ax, rows, key, color, marker, name):
    x = np.array([r["delta_deg"] for r in rows])
    y = np.array([r[key] for r in rows])
    ok = np.array([r["pairs"] >= 10 for r in rows])
    ax.plot(x[ok], y[ok], "-" + marker, ms=3, lw=1.1, color=color, label=name, mew=0.5)
    ax.plot(x[~ok], y[~ok], marker, ms=3, mfc="none", mec=color, mew=0.7)


def style(ax):
    ax.set_xticks(range(0, 31, 6))
    ax.set_xlim(-0.35, 30.5)
    ax.set_xlabel(r"Rotation $\Delta\theta$ (deg)")
    ax.grid(axis="y", lw=0.5, color=".89")
    ax.set_axisbelow(True)


def plot(rows):
    FIG.mkdir(exist_ok=True)
    fig, axes = plt.subplots(1, 3, figsize=(6.95, 2.38), layout="constrained")
    ref = select(rows, "primary50", "pz")
    cen = select(rows, "primary50", "centered")
    for ax, rows_d, title in zip(
        axes[:2], [ref, cen], ["(a)  Fermi reference", "(b)  Centered"]
    ):
        for j, (d, c, m) in enumerate(zip(D, [blue, orange, teal], "os^")):
            series(ax, rows_d, f"median_{j}", c, m, f"{d:.2f} Å")
        ax.set_title(title, loc="left")
        ax.set(ylim=(0, 163), yticks=[0, 40, 80, 120, 160])
    axes[0].set_ylabel(r"Median distance (meV)")
    axes[0].legend(
        loc="upper left",
        handlelength=1.3,
        handletextpad=0.4,
        borderpad=0.15,
        labelspacing=0.25,
    )
    ax = axes[2]
    ax.axhline(1, lw=0.8, ls="--", color=".25")
    series(ax, ref, "ratio_2", blue, "o", "Fermi")
    series(ax, cen, "ratio_2", purple, "s", "Centered")
    ax.set(ylim=(0.53, 2.72), yticks=[0.75, 1, 1.5, 2, 2.5])
    ax.set_title("(c)  Ratio, 2.20 Å / 2.55 Å", loc="left")
    ax.legend(
        loc="upper right",
        handlelength=1.3,
        handletextpad=0.4,
        borderpad=0.15,
        labelspacing=0.2,
    )
    for ax in axes:
        style(ax)
    save(fig, "rotation")
    fig, axes = plt.subplots(1, 2, figsize=(6.65, 2.52), layout="constrained")
    ax = axes[0]
    ax.axhline(1, lw=0.8, ls="--", color=".25")
    for n, c, m in zip((25, 50), (orange, blue), "so"):
        series(
            ax, select(rows, f"common{n}", "centered"), "ratio_2", c, m, f"{n} × {n}"
        )
    ax.set_title("(a)  Centered, shared angles", loc="left")
    ax.set_ylabel("Ratio, 2.20 Å / 2.55 Å")
    ax.legend(loc="upper right")
    ax = axes[1]
    disks = select(rows, "disk", "full")
    for j, c, m in zip((1, 2), (blue, teal), "o^"):
        series(ax, disks, f"ratio_{j}", c, m, f"{MODEL[j]} / {MODEL[j - 1]}")
    ax.axhline(np.exp(1 / 3), lw=0.9, ls="--", color=".25")
    ax.set_ylim(1.05, 1.85)
    ax.set_title("(b)  Disks, full spectrum", loc="left")
    ax.set_ylabel("Ratio of medians")
    ax.legend(loc="lower left", ncol=2, columnspacing=0.7, handlelength=1.2)
    for ax in axes:
        style(ax)
    save(fig, "rotation_checks")


if __name__ == "__main__":
    plot(analyze())
