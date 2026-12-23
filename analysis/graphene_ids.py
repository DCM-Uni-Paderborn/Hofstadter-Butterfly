"""Reproduce Fig. S9 and check the state counts, gap labels and band edges."""

from pathlib import Path

import matplotlib as mpl
import numpy as np

mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "data/angular"
DATA = ROOT / "data/bellissard_butterfly"
STAR = np.degrees(np.arccos(11 / 14))
RADII = [25, 50, 75, 100, 150]
ANGLES = [30.0, 38.0, STAR, 38.25, 38.5]
BLUE, RED, TEAL = "#164c82", "#c84c1c", "#00776f"


def label(theta_deg, n, m, k):
    assert (m - k) % 2 == 0
    t = np.radians(theta_deg)
    return (n + m * np.cos(t) + k * np.sin(t) / np.sqrt(3)) / 4


def series(table, theta, d=0.97):
    rows = table[(abs(table["angle_deg"] - theta) < 1e-8) & (table["d"] == d)]
    assert np.array_equal(rows["R"], RADII)
    return rows


def check():
    table = np.genfromtxt(OUT / "ids_counts.csv", delimiter=",", names=True)
    assert len(table) == 50
    for d in (0.97, 0.99):
        with np.load(DATA / f"R25_d{d}_xi0.03_n241.npz") as file:
            spectra = file["eigenvalues"]
            assert np.allclose(np.degrees(file["theta"]), np.arange(241) / 4)
            assert spectra.shape == (241, 3020) and np.all(np.diff(spectra) >= 0)
        for t in ANGLES:
            rows = series(table, t, d)
            assert np.array_equal(rows["M"], [3020, 12098, 27194, 48404, 108806])
            assert np.all(rows["count1"] <= rows["count2"])
            assert np.all(rows["count2"] <= rows["count3"])
            if t != STAR:
                for i in "123":
                    count = np.searchsorted(spectra[round(4 * t)], rows["x" + i][0])
                    assert count == rows["count" + i][0]
    for triple in [(1, 0, 2), (-1, 3, 1)]:
        assert abs(label(STAR, *triple) - 3 / 7) < 1e-14
    assert abs(label(38.25, 1, 0, 2) - 0.428717) < 5e-7
    a, b = series(table, STAR), series(table, 38.25)
    assert np.array_equal(a["count2"], [2809, 11239, 25264, 44944, 101029])
    assert np.array_equal(b["count2"], [2809, 11239, 25264, 44944, 101053])
    assert np.array_equal(a["count3"] - a["count1"], [0, 0, 0, 0, 6])
    assert np.array_equal(b["count3"] - b["count1"], [0, 0, 0, 24, 234])
    for rows, value in [(a, 0.428524), (b, 0.428745)]:
        assert abs(rows["count2"][-1] / rows["M"][-1] - 0.5 - value) < 5e-7
    for angle, col97, col99 in zip(
        ANGLES, [72, 1188, 6, 234, 1332], [24, 538, 438, 444, 544]
    ):
        for d, ref in [(0.97, col97), (0.99, col99)]:
            last = series(table, angle, d)[-1]
            assert last["count3"] - last["count1"] == ref
    bands = np.genfromtxt(OUT / "ids_bands.csv", delimiter=",", names=True)
    assert len(bands) == 12
    assert np.allclose(bands["bottom27"] - bands["top26"], bands["indirect"])
    fine = bands[bands["mesh"] == 192]
    assert np.allclose(
        fine["indirect"], [-0.00912, 0.05691, 0.77221, -0.10177], atol=5e-6
    )
    assert np.all(fine["indirect"][1:3] > 2 * fine["edge_bound"][1:3])
    return table


def plot(table):
    mpl.rcParams.update(
        {
            "font.size": 8,
            "pdf.fonttype": 42,
            "legend.fontsize": 7,
            "axes.linewidth": 0.65,
            "axes.labelpad": 2,
        }
    )
    fig, grid = plt.subplots(2, 2, figsize=(7.05, 4.65), layout="constrained")
    (a, b), (c, d) = grid
    with np.load(DATA / "DOS_IDS_d0.97.npz") as file:
        t, x, rho = file["theta_degrees"], file["energy_grid"], file["dos"]
        assert np.isclose(file["sigma"], 0.02)
    with np.load(DATA / "R25_d0.97_xi0.03_n241.npz") as file:
        levels = file["eigenvalues"]
    i0 = 153
    assert np.isclose(t[i0], 38.25)
    assert np.allclose(levels[i0, 2808:2810], [2.646292, 3.352008], atol=5e-7, rtol=0)
    mask = (x >= 2.4) & (x <= 4)
    mesh = a.pcolormesh(
        t,
        x[mask],
        rho[mask],
        shading="nearest",
        cmap="magma",
        vmin=0,
        vmax=0.25,
        rasterized=True,
    )
    fig.colorbar(mesh, ax=a, pad=0.02, label=r"$t\rho(E)$", ticks=[0, 0.1, 0.2, 0.25])
    a.plot([38.25] * 2, levels[i0, 2808:2810], color="#49dcd1", lw=1.5)
    a.set(ylabel=r"$E/t$", ylim=(2.4, 4))
    gap = np.diff(levels)
    mid = levels[:, :-1] + gap / 2
    i, j = np.where((mid >= 2.4) & (mid <= 4.0) & (gap >= 0.04))
    order = np.argsort(gap[i, j])
    i, j = i[order], j[order]
    heights = (j + 1) / 3020 - 0.5
    dots = b.scatter(
        t[i],
        heights,
        s=6,
        c=gap[i, j],
        cmap="viridis_r",
        norm=LogNorm(0.04, 0.8),
        linewidths=0,
    )
    fig.colorbar(
        dots,
        ax=b,
        pad=0.02,
        ticks=[0.04, 0.1, 0.2, 0.4, 0.8],
        format="%.2g",
        label=r"$\Delta E/t$",
    )
    b.set(ylabel="Centered count", ylim=(0.375, 0.5))
    for ax in (a, b):
        ax.set(xlim=(0, 60), xticks=np.arange(0, 61, 10), xlabel=r"Twist angle (deg)")
    c.scatter(t[i], heights, s=9, c="#5d6872", alpha=0.7, linewidths=0)
    angle = np.linspace(37.68, 38.76, 250)
    for triple, col, style in [((1, 0, 2), TEAL, "-"), ((-1, 3, 1), RED, "--")]:
        c.plot(angle, label(angle, *triple), style, color=col, label=str(triple))
    c.plot(STAR, 3 / 7, "o", ms=4, color="k")
    c.set(
        xlim=(angle[0], angle[-1]),
        ylim=(0.424, 0.435),
        ylabel="Centered count",
        xlabel=r"Twist angle (deg)",
        xticks=[37.75, 38, 38.25, 38.5, 38.75],
    )
    c.legend(loc="upper left", frameon=False, handlelength=1.6)
    for theta, col, symbol, name in [
        (STAR, TEAL, "o", r"$\theta_*$"),
        (38.25, BLUE, "s", r"$38.25^\circ$"),
    ]:
        z = series(table, theta)
        y = z["count2"] / z["M"] - 0.5
        d.plot(
            RADII,
            y,
            marker=symbol,
            mfc="none",
            ms=5 if theta == STAR else 3.2,
            lw=1,
            color=col,
            ls="-" if theta == STAR else "--",
            label=name,
        )
        d.axhline(label(theta, 1, 0, 2), lw=0.9, color=col, ls=":")
    d.set(
        xlabel=r"Disk radius $R/a$",
        ylabel=r"Centered count at $E/t=3$",
        xticks=RADII,
        ylim=(0.42825, 0.43032),
    )
    d.legend(loc="upper right", frameon=False)
    for letter, ax, name in zip(
        "abcd",
        grid.flat,
        ["Upper spectrum", "Finite plateaus", "Candidate labels", "Size dependence"],
    ):
        ax.set_title(f"({letter})  {name}", fontsize=9, loc="left")
        ax.tick_params(direction="out", length=3)
    (ROOT / "figures").mkdir(exist_ok=True)
    fig.savefig(ROOT / "figures/graphene_ids.pdf", dpi=450)


if __name__ == "__main__":
    plot(check())
