"""Plot and validate the 30-degree spatial diagnostics from compact data."""

import argparse
from pathlib import Path
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from matplotlib.patches import Circle
import numpy as np

from bellissard_spatial import DATA, ROOT, WIDTHS, BINS, read_csv, groups

BLUE, RED, TEAL, INK = "#19629c", "#b22e4f", "#008477", "#20334a"
ARCHIVE = DATA / "spatial"


def select(rows, R, d, left):
    (row,) = rows[(rows["R"] == R) & (rows["d"] == d) & (rows["lo"] == left)]
    return row


def check(directory):
    rows = read_csv(directory / "windows.csv")
    track = read_csv(directory / "cluster.csv")
    with np.load(directory / "density.npz") as f:
        maps = dict(f)
    sizes = read_csv(DATA / "plateau_sizes.csv")
    assert rows["count"].sum() == sizes["levels"].sum() == 180
    for s in sizes:
        d = s["d_over_a"]
        subset = rows[(rows["R"] == s["R_over_a"]) & (rows["d"] == d)]
        assert subset["count"].sum() == s["levels"]
        for row in subset:
            assert (row["lo"], row["hi"]) in list(groups(d))
            assert row["lo"] <= row["emin"] <= row["emax"] < row["hi"]
            for w in WIDTHS:
                assert -1e-12 <= row[f"min{w}"] <= row[f"mean{w}"] + 1e-12
                assert row[f"mean{w}"] <= row[f"max{w}"] + 1e-12 <= 1 + 2e-12
    assert np.array_equal(track["R"], [75, 100, 150]) and np.all(track["count"] == 6)
    assert np.all((track["emin"] >= 3.2049) & (track["emax"] < 3.205))
    assert np.allclose(track["mean_r"], 50.3, atol=0.05)
    assert track["exterior_norm"][-1] < 2e-10
    assert len(maps) == 5
    for m in maps.values():
        assert (
            m.shape == (len(BINS) - 1,) * 2
            and np.all(m >= 0)
            and abs(m.sum() - 1) < 1e-10
        )
    a, b, c1, c2, d = [
        select(rows, 150, *p)
        for p in [
            (0.99, 2.86),
            (0.97, 3.201),
            (0.97, 3.20),
            (0.97, 3.205),
            (0.97, 3.21),
        ]
    ]
    assert [v["count"] for v in (a, b, c1, c2, d)] == [24, 36, 12, 6, 18]
    assert np.isclose(a["mean10"], 0.850853, atol=1e-6) and np.isclose(
        d["mean10"], 0.994845, atol=1e-6
    )
    assert a["min10"] > 0.77 and b["max20"] < 0.0021 and d["min10"] > 0.986
    assert max(c1["max10"], c2["max10"]) < 0.31 and min(c1["min20"], c2["min20"]) > 0.81
    assert np.isclose(a["fraction10"], 14016 / 108806)
    assert b["exterior_norm"] < 0.001 and d["exterior_norm"] > 0.50
    for v in (a, b, c1, c2, d):
        print(
            f'{v["lo"]:.3f}–{v["hi"]:.3f}: {v["count"]:.0f} states, '
            f'mean W10={v["mean10"]:.6f}, W20={v["mean20"]:.6f}'
        )
    return rows, track, maps


def plot(rows, track, maps):
    plt.rcParams.update(
        {
            "pdf.fonttype": 42,
            "font.size": 10.2,
            "axes.labelcolor": INK,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.linewidth": 0.75,
            "axes.titlelocation": "left",
            "axes.titlesize": 10.5,
            "axes.titleweight": "bold",
            "xtick.labelsize": 9.2,
            "ytick.labelsize": 9.2,
        }
    )
    fig = plt.figure(figsize=(7.4, 5.08))
    images = [
        maps["d99_2860"],
        maps["d97_3210"],
        maps["d97_3201"],
        (2 * maps["d97_3200"] + maps["d97_3205"]) / 3,
    ]
    titles = [
        "(a)   24 states",
        "(b)   18 states",
        "(c)   36 states",
        "(d)   18 states",
    ]
    labels = ["$d/a=0.99$", "$d/a=0.97$", "$d/a=0.97$", "$d/a=0.97$"]
    symbols = "os^D"
    norm = LogNorm(1e-8, 1e-1, clip=True)
    colors = [BLUE, RED, TEAL, "#79529d"]
    for i, img in enumerate(images):
        ax = fig.add_axes([0.008 + i * 0.25, 0.574, 0.234, 0.344])
        im = ax.imshow(
            np.where(img > 0, img, np.nan),
            origin="lower",
            extent=(-150, 150, -150, 150),
            norm=norm,
            cmap="inferno",
            interpolation="nearest",
        )
        ax.add_patch(Circle((0, 0), 150, color="#111524", zorder=-1))
        im.set_clip_path(Circle((0, 0), 150, transform=ax.transData))
        ax.add_patch(
            Circle(
                (0, 0),
                140,
                edgecolor="white",
                linestyle=(0, (3, 4)),
                facecolor="none",
                lw=0.58,
                alpha=0.72,
            )
        )
        ax.set(xlim=(-153, 153), ylim=(-153, 153))
        ax.set_axis_off()
        ax.plot(
            0.09,
            1.176,
            marker=symbols[i],
            color=colors[i],
            ms=5,
            transform=ax.transAxes,
            clip_on=False,
        )
        ax.set_title(titles[i], color=colors[i], loc="center", pad=16)
        ax.text(
            0.5, 1.015, labels[i], ha="center", transform=ax.transAxes, fontsize=9.6
        )
    cb = fig.colorbar(
        im,
        cax=fig.add_axes([0.307, 0.523, 0.64, 0.018]),
        orientation="horizontal",
        ticks=10.0 ** np.arange(-8, 0),
    )
    cb.ax.tick_params(length=2.2, pad=2)
    cb.ax.minorticks_off()
    fig.text(0.017, 0.525, "Weight per bin", fontsize=9.8)

    ax = fig.add_axes([0.09, 0.087, 0.374, 0.283])
    ax.set_title("(e)  Weight near the rim", pad=8)
    a, b, c, d1, d2 = [
        select(rows, 150, *p)
        for p in [
            (0.99, 2.86),
            (0.97, 3.21),
            (0.97, 3.201),
            (0.97, 3.20),
            (0.97, 3.205),
        ]
    ]
    ax.plot(WIDTHS, [a[f"fraction{w}"] * 100 for w in WIDTHS], ls="--", color="#888888")
    for group, color, mark in zip([[a], [b], [c], [d1, d2]], colors, symbols):
        weights = [
            sum(r["mean" + str(w)] * r["count"] for r in group)
            / sum(r["count"] for r in group)
            for w in WIDTHS
        ]
        ax.plot(WIDTHS, 100 * np.array(weights), color=color, lw=1.6, marker=mark, ms=5)
    ax.set(
        xlim=(1, 21),
        xticks=WIDTHS,
        ylim=(-4, 105),
        yticks=[0, 25, 50, 75, 100],
        xlabel=r"Ring width / $a$",
        ylabel="Weight (%)",
    )
    ax.text(14.1, 25, "Sites", color="#565656", fontsize=9)
    ax = fig.add_axes([0.605, 0.087, 0.372, 0.283])
    ax.set_title("(f)  Six states near 3.20493", pad=8)
    ax.plot(track["R"], track["R"], "--", color="#888888", lw=1.5)
    ax.plot(track["R"], track["mean_r"], "^-", color=TEAL, ms=6, lw=1.7)
    ax.set(
        xticks=track["R"],
        xlim=(69, 156),
        ylim=(30, 160),
        yticks=[50, 75, 100, 125, 150],
        xlabel=r"Disk radius $R/a$",
        ylabel=r"Radius / $a$",
    )
    ax.text(95, 117, "Boundary", color="#565656", fontsize=9, rotation=26)
    ax.text(85, 62, "Mean radius", color=TEAL, fontsize=9.5)
    dest = ROOT / "figures"
    dest.mkdir(exist_ok=True)
    fig.savefig(
        dest / "bellissard_spatial.pdf",
        dpi=450,
        bbox_inches="tight",
        pad_inches=0.045,
        metadata={"CreationDate": None, "ModDate": None},
    )
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=ARCHIVE)
    args = parser.parse_args()
    plot(*check(args.data))
