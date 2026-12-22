"""Neutrality-referenced DFT counts and matched, translated gap-label controls."""

import argparse
from itertools import product

import matplotlib
import numpy as np
from graphene_distances import FIG, HA, inventory, states, table
from graphene_ids import label
from scipy.stats import rankdata

matplotlib.use("Agg")
import matplotlib.patheffects as effects
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.colors import LogNorm

ANGLES = 30 + 0.6 * np.arange(51)
SHIFTS = np.arange(-20, 21)
ZERO = 20
LABELS = np.array(
    [
        (n, m, k)
        for n, m, k in product(range(-3, 4), repeat=3)
        if (m or k) and (m - k) % 2 == 0
    ]
)
CURVES = np.array([label(ANGLES, *key) for key in LABELS])
MEV = HA / 1000  # one microhartree in meV
TRIO = [(50, "SZV", 2.2), (25, "SZV", 2.2), (25, "DZVP", 2.2)]
WIDTHS = ("primary", "two_ranks", "double")
PAIRS = [[(25, "SZV", d), (50, "SZV", d)] for d in (3.0, 2.55, 2.2)] + [
    [(25, "SZV", d), (25, "DZVP", d)] for d in (2.15, 2.2, 2.25)
]


def read_levels(groups):
    """Integer microhartree energies retain exact degeneracies at print precision."""
    spectra, rows = {}, []
    for key, group in sorted(groups.items()):
        spectra[key] = {}
        for i, x in zip(sorted(group), states(group, sorted(group))):
            r = group[i]
            nc = int(r["lower_c"]) + int(r["upper_c"])
            ne = 4 * nc + int(r["hydrogen"])
            assert ne == int(r["alpha_electrons"]) + int(r["beta_electrons"])
            energy = x[:, 0] * (1e6 / HA)
            e = np.rint(energy).astype(np.int32)
            assert np.max(np.abs(e - energy)) < 1e-6
            ceiling = min(e[x[:, 3] == s].max() for s in (0, 1))
            e = np.sort(e[e <= ceiling])
            spectra[key][i] = e, nc, ne
            j = np.searchsorted(e, [-4000 / MEV, 0], side="right")
            rows.append(
                {
                    "size": key[0],
                    "basis": key[1],
                    "d": key[2],
                    "angle": round(ANGLES[i], 1),
                    "carbon": nc,
                    "neutral": ne,
                    "levels": len(e),
                    "N_m4": j[0],
                    "N_0": j[1],
                    "nu_m4": (j[0] - ne) / (2 * nc),
                    "nu_0": (j[1] - ne) / (2 * nc),
                    "nu_max": (len(e) - ne) / (2 * nc),
                }
            )
    assert len(rows) == 793
    table("neutral_counts", rows)
    return spectra


def scan(spectra, matched):
    """Keep the same angular support for every shift, width and series."""
    # The j-th spacing lies after level j. A 2h-rank strip ends at j0+h.
    keys = list(spectra)
    values = np.zeros((3, len(keys), len(matched), len(LABELS), len(SHIFTS)), np.int32)
    usable = np.ones((len(matched), len(LABELS)), bool)
    for a, i in enumerate(matched):
        targets = CURVES[:, i, None] + SHIFTS / 1000
        for s, key in enumerate(keys):
            e, nc, ne = spectra[key][i]
            gap = np.diff(e)
            b = int(np.floor(nc / 1000 + 0.5))
            # Snap to integer rank only to remove trigonometric roundoff.
            j0 = np.floor(np.round(ne + 2 * nc * targets, 9)).astype(int)
            lo, hi = np.searchsorted(e, [-4000 / MEV, 0], side="right")
            valid = (j0[:, 0] - 2 * b >= lo) & (j0[:, -1] + 2 * b < hi)
            usable[a] &= valid
            for w, h in enumerate((b, 1, 2 * b)):
                steps = j0[valid, :, None] + np.arange(-h, h)
                values[w, s, a, valid] = gap[steps].max(axis=-1)
    keep = usable.sum(axis=0) >= 19
    return LABELS[keep], usable[:, keep], values[:, :, :, keep, :]


def maxima(keys, scores):
    """Best worst-member score at each shift for each matched comparison."""
    groups = [PAIRS[0], TRIO, *PAIRS[1:]]
    paired = [scores[[keys.index(k) for k in group]].min(0).max(0) for group in groups]
    return {
        "size_300": paired[0],
        "joint": paired[1],
        "any_pair": np.maximum.reduce([paired[0], *paired[2:]]),
        "single": scores.max(axis=(0, 1)),
    }


def compare(keys, triples, usable, values):
    """Each translated curve takes a turn as the target, with ties split equally."""
    ranks = (rankdata(values, axis=-1, method="average") - 1) / (len(SHIFTS) - 1)
    scores = (ranks * usable[None, None, :, :, None]).sum(axis=2) / usable.sum(0)[
        :, None
    ]
    assert np.allclose(scores.mean(axis=-1), 0.5)
    controls = []
    rows = []
    for w, width in enumerate(WIDTHS):
        controls_at_width = maxima(keys, scores[w])
        for q, shift in enumerate(SHIFTS):
            controls.append(
                dict(
                    width=width,
                    shift=shift,
                    **{k: v[q] for k, v in controls_at_width.items()},
                )
            )
        for name, result in controls_at_width.items():
            print(
                width,
                name,
                result[ZERO],
                "controls >= target",
                sum(result >= result[ZERO] - 1e-12) - 1,
            )
        for j, (n, m, k) in enumerate(triples):
            mask = usable[:, j]
            for s, (size, basis, d) in enumerate(keys):
                peak = values[w, s, mask, j]
                rows.append(
                    {
                        "width": width,
                        "n": n,
                        "m": m,
                        "k": k,
                        "size": size,
                        "basis": basis,
                        "d": d,
                        "angles": sum(mask),
                        "score": scores[w, s, j, ZERO],
                        "median_meV": np.median(peak[:, ZERO]) * MEV,
                        "control_meV": np.median(
                            np.median(np.delete(peak, ZERO, axis=1), axis=1)
                        )
                        * MEV,
                    }
                )
    table("label_scores", rows)
    table("label_controls", controls)
    return scores


def angle_control(spectra, matched, triples, usable):
    """Assign the same set of target fillings to different angles, without shifts."""
    keys = list(spectra)
    rng = np.random.default_rng(42)
    random = rng.random((999, len(matched)))
    # Shuffle 3-degree blocks, retaining the order inside each block.
    blocks = np.minimum(np.array(matched) // 5, 9)
    blocked = rng.random((999, 10))[:, blocks]
    order = np.vstack((random, blocked))
    scores = np.empty((len(keys), len(triples), len(order) + 1))
    for candidate, triple in enumerate(triples):
        indices = np.asarray(matched)[usable[:, candidate]]
        targets = label(ANGLES[indices], *triple)
        # A common ordering preserves the pairing of all sizes and separations.
        perm = np.vstack(
            (
                np.arange(len(indices)),
                order[:, usable[:, candidate]].argsort(axis=1, kind="stable"),
            )
        )
        for s, key in enumerate(keys):
            peaks = []
            for i in indices:
                e, nc, ne = spectra[key][i]
                b = int(np.floor(nc / 1000 + 0.5))
                j0 = np.floor(np.round(ne + 2 * nc * targets, 9)).astype(int)
                lo, hi = np.searchsorted(e, [-4000 / MEV, 0], side="right")
                assert j0.min() - b >= lo and j0.max() + b < hi
                peaks.append(np.diff(e)[j0[:, None] + np.arange(-b, b)].max(axis=-1))
            r = (rankdata(peaks, axis=1) - 1) / (len(indices) - 1)
            scores[s, candidate] = r[np.arange(len(indices)), perm].mean(axis=1)
    rows = []
    for name, result in maxima(keys, scores).items():
        count, block = (result[1:] >= result[0] - 1e-12).reshape(2, -1).sum(axis=1)
        print("reordered", name, result[0], count, block)
        rows.append(
            {
                "comparison": name,
                "observed": result[0],
                "at_least": count,
                "block_at_least": block,
                "permutations": len(random),
            }
        )
    table("label_reordered", rows)


BLUE, RUST = "#115d8d", "#b5430b"
LEAD = (1, -1, -1)


def spacing_map(ax, group, yrange, bins, norm, window=True):
    """Reduce only for display. Empty bins stay blank, not zero."""
    data = np.full((bins, len(ANGLES)), -np.inf)
    for i, (e, nc, ne) in group.items():
        j = np.arange(1, len(e))
        y = (j - ne) / (2 * nc)
        pixel = np.floor((y - yrange[0]) * bins / (yrange[1] - yrange[0])).astype(int)
        valid = (pixel >= 0) & (pixel < bins)
        if window:
            valid &= (e[:-1] * MEV > -4000) & (e[1:] <= 0)
        np.maximum.at(data[:, i], pixel[valid], np.diff(e)[valid] * MEV)
    data = np.ma.masked_invalid(data)
    image = ax.imshow(
        np.ma.maximum(data, norm.vmin),
        origin="lower",
        aspect="auto",
        interpolation="nearest",
        extent=(29.7, 60.3, *yrange),
        cmap="magma",
        norm=norm,
    )
    ax.set_facecolor("#e6eaed")
    ax.set(
        xlabel=r"Twist $\theta$ (deg)",
        ylabel=r"Centered count $\nu$",
        xticks=[30, 36, 42, 48, 54, 60],
        ylim=yrange,
    )
    return image


def overlay(ax):
    t = np.linspace(30, 60, 601)
    ax.plot(
        t,
        label(t, *LEAD),
        color="#1cf3ee",
        lw=0.95,
        ls=(0, (3, 2)),
        path_effects=[effects.withStroke(linewidth=1.6, foreground="#1c2534")],
    )


def figures(spectra, triples, scores):
    keys = list(spectra)
    sizes = [keys.index(k) for k in PAIRS[0]]
    lead = np.flatnonzero((triples == LEAD).all(1)).item()
    fig = plt.figure(figsize=(7.1, 2.55), layout="constrained")
    grid = fig.add_gridspec(1, 4, width_ratios=[1, 1, 0.05, 1.14])
    for i, (s, n) in enumerate(zip(sizes, (25, 50))):
        ax = fig.add_subplot(grid[i])
        image = spacing_map(
            ax, spectra[keys[s]], (-0.080, 0.002), 160, LogNorm(0.5, 100)
        )
        overlay(ax)
        ax.set_title(f"({'ab'[i]})  {n} × {n}", loc="left")
        if i:
            ax.set(ylabel="", yticklabels=[])
    bar = fig.colorbar(
        image, cax=fig.add_subplot(grid[2]), extend="both", ticks=[0.5, 2, 10, 50, 100]
    )
    bar.ax.set_yticklabels(["0.5", "2", "10", "50", "100"])
    bar.set_label("Spacing (meV)")
    ax = fig.add_subplot(grid[3])
    ax.axhline(0.5, ls=":", lw=0.8, color=".4")
    ax.axvline(0, ls="--", lw=0.8, color=".4")
    for s, colour, marker in zip(sizes, (RUST, BLUE), ("o", "s")):
        n = keys[s][0]
        y = scores[0, s, lead]
        ax.plot(
            SHIFTS, y, color=colour, marker=marker, ms=2.1, lw=1, label=f"{n} × {n}"
        )
        ax.plot(0, y[ZERO], marker, color=colour, mec="white", mew=0.7, ms=5.5)
    ax.set_title("(c)  Translated curves", loc="left")
    ax.set(
        xlabel=r"Shift in $\nu$ ($10^{-3}$)",
        ylabel="Mean rank",
        ylim=(0.1, 1),
        xlim=(-21, 21),
        xticks=[-20, -10, 0, 10, 20],
    )
    ax.legend(loc="upper left", frameon=False, fontsize=7.4)
    fig.savefig(FIG / "graphene_tracking.pdf", dpi=400, metadata={"CreationDate": None})
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(7.0, 4.4), layout="constrained")
    order = sorted(
        range(len(keys)), key=lambda i: (keys[i][0], keys[i][1] == "DZVP", keys[i][2])
    )
    matrix = scores[0, order, :, ZERO].T
    image = ax.imshow(matrix, cmap="RdBu", aspect="auto", vmin=0.25, vmax=0.75)
    for i in range(len(order)):
        ax.plot(
            i, matrix[:, i].argmax(), "o", ms=5.2, mfc="none", mec="black", mew=0.95
        )
    for x in [9.5, 12.5]:
        ax.axvline(x, color="white", lw=2)
    ax.set(
        yticks=np.arange(len(triples)),
        yticklabels=[f"({a}, {b}, {c})" for a, b, c in triples],
        xticks=np.arange(len(keys)),
        xticklabels=[f"{keys[i][2]:.2f}" for i in order],
        xlabel=r"Separation $d$ ($\mathrm{\AA}$)",
        ylabel=r"Candidate $(n,m,k)$",
    )
    ax.tick_params(axis="both", labelsize=8.0)
    for x, name in [
        (4.5, r"$25\times25$ SZV"),
        (11, r"$25\times25$ DZVP"),
        (14, r"$50\times50$ SZV"),
    ]:
        ax.text(
            x, 1.025, name, ha="center", transform=ax.get_xaxis_transform(), fontsize=8
        )
    fig.colorbar(
        image, ax=ax, label="Mean rank", ticks=[0.3, 0.4, 0.5, 0.6, 0.7], pad=0.018
    )
    fig.savefig(
        FIG / "graphene_label_scores.pdf", dpi=350, metadata={"CreationDate": None}
    )
    plt.close(fig)


def atlas(spectra, triples):
    with PdfPages(
        FIG / "graphene_spacing_atlas.pdf", metadata={"CreationDate": None}
    ) as pdf:
        for (n, basis, d), group in spectra.items():
            fig, axes = plt.subplots(2, 2, figsize=(11, 8), layout="constrained")
            fig.suptitle(
                f"{n} × {n} {basis}     $d={d:.2f}$ Å     {len(group)} twists",
                fontsize=14,
            )
            ax = axes[0, 0]
            for i, (e, nc, ne) in group.items():
                ax.step(
                    e * MEV / 1000,
                    (np.arange(1, len(e) + 1) - ne) / (2 * nc),
                    where="post",
                    lw=0.65,
                    color=plt.cm.viridis(i / 50),
                    alpha=0.65,
                    rasterized=True,
                )
            ax.set(xlabel=r"$E-E_{\rm F}$ (eV)", ylabel=r"Centered count $\nu$")
            ax.set_title(
                "(a)  Cumulative count up to the common spin cutoff", loc="left"
            )
            fig.colorbar(
                plt.cm.ScalarMappable(plt.Normalize(30, 60), cmap="viridis"),
                ax=ax,
                label="Twist (deg)",
            )
            for ax, title, yrange, limits, win in [
                (
                    axes[0, 1],
                    "(b)  All consecutive spacings",
                    (-2.04, 0.14),
                    (0.1, 1000),
                    False,
                ),
                (
                    axes[1, 0],
                    "(c)  Valence window and 17 candidate curves",
                    (-0.33, 0.005),
                    (0.1, 100),
                    True,
                ),
                (
                    axes[1, 1],
                    r"(d)  Near neutrality and $(1,-1,-1)$",
                    (-0.08, 0.002),
                    (0.1, 100),
                    True,
                ),
            ]:
                ax.set_title(title, loc="left")
                image = spacing_map(ax, group, yrange, 560, LogNorm(*limits), win)
                fig.colorbar(image, ax=ax, label="Max. spacing (meV)", extend="both")
            for triple in triples:
                axes[1, 0].plot(
                    ANGLES, label(ANGLES, *triple), lw=0.65, color="#12e7ef"
                )
            overlay(axes[1, 1])
            fig.text(
                0.5,
                0.008,
                "Gray: no data. Color: maximum per vertical bin. Lower panels: both levels in the 4 eV window below the Fermi level.",
                ha="center",
                fontsize=9,
            )
            fig.get_layout_engine().set(rect=(0, 0.03, 1, 0.97))
            pdf.savefig(fig, dpi=240)
            plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--atlas",
        action="store_true",
        help="Also plot all counts and spacings for each of the 16 series",
    )
    args = parser.parse_args()
    groups = inventory()
    matched = sorted(set.intersection(*(set(g) for g in groups.values())))
    assert len(matched) == 37
    spectra = read_levels(groups)
    assert (
        sum(len(e) - 1 for group in spectra.values() for e, _, _ in group.values())
        == 11_310_425
    )
    triples, usable, values = scan(spectra, matched)
    assert len(triples) == 17 and usable[:, (triples == LEAD).all(1)].sum() == 27
    keys = list(spectra)
    print("Eligible curves", len(triples), "angle counts", usable.sum(0))
    scores = compare(keys, triples, usable, values)
    angle_control(spectra, matched, triples, usable)
    FIG.mkdir(exist_ok=True)
    plt.rcParams.update(
        {
            "font.size": 8.5,
            "axes.titlesize": 9.2,
            "pdf.fonttype": 42,
            "axes.linewidth": 0.6,
        }
    )
    figures(spectra, triples, scores)
    if args.atlas:
        atlas(spectra, triples)


if __name__ == "__main__":
    main()
