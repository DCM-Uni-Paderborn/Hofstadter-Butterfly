"""Figures for the twisted graphene article, regenerated from state lists."""

import csv

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from graphene_distances import (
    FIG,
    OUT,
    SIGMA,
    D,
    inventory,
    model,
    reference,
    samples,
    spectrum,
    states,
    window,
)
from plot_dft_references import ROOT, monolayer_figure

plt.rcParams.update(
    {
        "font.size": 9,
        "axes.titlesize": 9,
        "axes.linewidth": 0.6,
        "legend.fontsize": 7.6,
        "legend.frameon": False,
        "pdf.fonttype": 42,
    }
)
blue, orange, teal, purple = "#145993", "#bd4905", "#007868", "#844888"


def save(fig, name):
    fig.savefig(FIG / f"graphene_{name}.pdf", dpi=350, metadata={"CreationDate": None})
    plt.close(fig)


def maps(groups, keys, cols, name):
    nrows = len(keys) // cols
    fig, axes = plt.subplots(
        nrows,
        cols,
        figsize=(6.45, 2.1 * nrows + 0.40),
        layout="constrained",
        squeeze=False,
        sharey=True,
        sharex=True,
    )
    for j, (ax, k) in enumerate(zip(axes.flat, keys)):
        group = groups[k]
        image = np.full((3001, 51), np.nan)
        for i, x in zip(sorted(group), states(group, sorted(group))):
            g, y = spectrum(x, limits=(-4.0, 2.0))
            last = min(x[x[:, 3] == spin, 0].max() for spin in (0, 1))
            y[g > last - 4 * SIGMA] = -1
            image[:, i] = y / y.max()
        cmap = matplotlib.colormaps["magma"].with_extremes(bad="white", under="#bcbec0")
        im = ax.imshow(
            image,
            extent=(29.7, 60.3, -4.001, 2.001),
            origin="lower",
            aspect="auto",
            cmap=cmap,
            interpolation="nearest",
            vmin=0,
            vmax=1,
        )
        ax.axhline(0, color="w", lw=0.4, ls="--", alpha=0.85)
        ax.set(xticks=[30, 40, 50, 60], yticks=[-4, -2, 0, 2], ylim=(-4, 2))
        ax.set_title(f"({chr(97 + j)})  {k[1]}   {k[2]:.2f} Å", loc="left")
        if j % cols == 0:
            ax.set_ylabel(r"$E-E_F$ (eV)")
        if j // cols == nrows - 1:
            ax.set_xlabel(r"Twist $\theta$ (deg)")
    fig.colorbar(
        im, ax=axes, shrink=0.83, aspect=26, pad=0.02, label=r"Relative $p_z$ intensity"
    )
    save(fig, name)


def read(name):
    with (OUT / f"{name}.csv").open() as f:
        return list(csv.DictReader(f))


def trends():
    fig, axes = plt.subplots(
        1,
        3,
        figsize=(6.55, 2.55),
        layout="constrained",
        gridspec_kw={"width_ratios": [1.25, 1.1, 0.85]},
    )
    for j, (ax, n) in enumerate(zip(axes, [25, 50])):
        rows = [
            r
            for r in read("distances")
            if int(r["size"]) == n and r["sample"] == "primary"
        ]
        for obs, c, m, l, b in [
            ("count", orange, "s--", "All states", "SZV"),
            ("pz", blue, "o-", r"$p_z$", "SZV"),
            ("matched", teal, "^:", r"$p_z$, matched", "SZV"),
            ("pz", purple, "D", r"$p_z$, DZVP", "DZVP"),
        ]:
            series = [r for r in rows if r["basis"] == b]
            if series:
                ax.plot(
                    [float(r["d"]) for r in series],
                    [float(r[obs]) * 1000 for r in series],
                    m,
                    color=c,
                    lw=1.2,
                    ms=3,
                    label=l,
                )
        ax.set(
            xlabel=r"$d$ (Å)",
            ylim=(0, 80),
            yticks=[0, 20, 40, 60, 80],
            xticks=[[3.3, 3, 2.7, 2.4, 2.1], [3, 2.55, 2.2]][j],
        )
        ax.set_title(f"({'ab'[j]})  {n} × {n}", loc="left")
        ax.invert_xaxis()
    axes[0].set_ylabel(r"$\mathcal{D}$ (meV)")
    handles, labels = axes[0].get_legend_handles_labels()
    axes[0].legend(
        handles[:2], labels[:2], loc="upper left", handlelength=1.3, borderpad=0.1
    )
    axes[1].legend(
        handles[2:3], labels[2:3], loc="upper left", handlelength=1.2, borderpad=0.1
    )
    axes[0].annotate(
        "DZVP",
        xy=(2.18, 40),
        xytext=(2.47, 12),
        color=purple,
        fontsize=8,
        arrowprops={"arrowstyle": "-", "lw": 0.7, "color": purple},
    )
    rows = read("model")
    ax = axes[2]
    ax.plot(
        [float(r["d"]) for r in rows],
        [float(r["full"]) for r in rows],
        "o-",
        color=blue,
        lw=1.25,
        ms=4,
    )
    ax.set(
        xlabel=r"$d/a$",
        ylabel=r"$\mathcal{D}/t$",
        xticks=[0.99, 0.98, 0.97],
        ylim=(0, 0.06),
    )
    ax.set_title("(c)  Disks", loc="left")
    ax.invert_xaxis()
    for ax in axes:
        ax.grid(axis="y", color=".9", lw=0.6)
        ax.set_axisbelow(True)
    save(fig, "angles")


def cumulative(groups):
    fig, axes = plt.subplots(2, 2, figsize=(6.45, 4.8), layout="constrained")
    mono = reference()
    x = model(0.97)[0]
    ax = axes[0, 0]
    for i, c in zip([0, 10, 20], [blue, orange, teal]):
        ax.step(
            x[i],
            np.arange(1, 3021) / 3020,
            where="post",
            color=c,
            lw=1,
            label=f"{30 + 1.5 * i:.0f}°",
        )
    ax.step(
        mono,
        np.arange(1, 1511) / 1510,
        where="post",
        color="k",
        ls="--",
        lw=0.8,
        label="Isolated",
    )
    ax.set(xlabel=r"$E/t$", ylabel="Fraction of states", xlim=(-4.4, 4.4), ylim=(0, 1))
    ax.set_title("(a)  Disks, $d/a=0.97$", loc="left")
    ax.legend(loc="upper left", handlelength=1.35, fontsize=7)
    ax = axes[0, 1]
    g = np.linspace(-4.4, 4.4, 4401)
    delta = (
        np.array([np.searchsorted(r, g, side="right") / 3020 for r in x])
        - np.searchsorted(mono, g, side="right") / 1510
    )
    vmax = np.abs(delta).max()
    im = ax.imshow(
        delta.T,
        extent=(29.25, 60.75, -4.401, 4.401),
        origin="lower",
        aspect="auto",
        cmap="RdBu_r",
        vmin=-vmax,
        vmax=vmax,
        interpolation="nearest",
    )
    ax.set(xlabel=r"Twist $\theta$ (deg)", ylabel=r"$E/t$", xticks=[30, 40, 50, 60])
    ax.set_title("(b)  Coupled minus isolated", loc="left")
    fig.colorbar(im, ax=ax, label=r"$\Delta N$", pad=0.02)
    sel = samples(groups)[50]
    for j, d in enumerate([3.0, 2.2]):
        ax = axes[1, j]
        g, ys = zip(
            *(
                spectrum(x, limits=(-4.0, 0.0))
                for x in states(groups[50, "SZV", d], sel)
            )
        )
        e, y = window(g[0], np.stack(ys))
        cdf = y.cumsum(axis=1)
        med = np.median(cdf, axis=0)
        ax.plot(e, (cdf - med).T, color=blue, lw=0.4, alpha=0.56)
        ax.axhline(0, color=".25", lw=0.6)
        ax.set(
            xlabel=r"$E-E_F$ (eV)",
            ylabel=r"$F_\theta - \mathrm{median}\,F$",
            xlim=(-4, 0),
        )
        ax.set_title(f"({'cd'[j]})  50 × 50, {d:.2f} Å", loc="left")
    lim = max(abs(v) for ax in axes[1] for v in ax.get_ylim())
    for ax in axes[1]:
        ax.set_ylim(-lim, lim)
    save(fig, "counts")


if __name__ == "__main__":
    FIG.mkdir(exist_ok=True)
    groups = inventory()
    trends()
    cumulative(groups)
    maps(groups, [(50, "SZV", d) for d in D], 3, "maps")
    maps(
        groups,
        [
            (25, "SZV", d)
            for d in (3.3, 3.0, 2.84, 2.7, 2.55, 2.3, 2.25, 2.2, 2.15, 2.0)
        ],
        2,
        "survey",
    )
    maps(
        groups,
        [(25, b, d) for d in (2.25, 2.2, 2.15) for b in ("SZV", "DZVP")],
        2,
        "basis",
    )
    monolayer_figure(ROOT / "data/dft_audit", FIG / "graphene_mono.pdf")
