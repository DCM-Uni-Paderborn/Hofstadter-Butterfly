"""Unweighted atomistic counts and symmetric angular tests for the two disks."""

import numpy as np
from graphene_distances import OUT, D, inventory, samples, states, table
from graphene_figures import display_columns, save, plt, blue, teal, orange, purple
from graphene_ids import STAR, label

COLORS = (blue, teal, orange)
ANGLES = 30 + 0.6 * np.arange(51)


def atomistic(groups):
    common = samples(groups)[50]
    rows = []
    series = {}
    for d in D:
        group = groups[50, "SZV", d]
        series[d] = {}
        for i, x in zip(sorted(group), states(group, sorted(group))):
            r = group[i]
            nc = int(r["lower_c"]) + int(r["upper_c"])
            nh = int(r["hydrogen"])
            basis = 4 * nc + nh
            assert basis == int(r["alpha_electrons"]) + int(r["beta_electrons"])
            last = min(x[x[:, 3] == spin, 0].max() for spin in (0, 1))
            assert last > 0.8
            e = np.sort(x[x[:, 0] <= last, 0])
            series[d][i] = (e, basis)
            n = np.searchsorted(e, [-4, 0], side="right")
            stats = {}
            for w in (25, 50, 100):
                left, right = np.searchsorted(e, [-w * 0.001, w * 0.001], side="right")
                stats[f"within_{w}meV"] = int(right - left)
            rows.append(
                dict(
                    d=d,
                    index=i,
                    angle_deg=round(ANGLES[i], 1),
                    common=int(i in common),
                    C=nc,
                    H=nh,
                    basis=basis,
                    upper_eV=last,
                    N_m4=int(n[0]),
                    N_0=int(n[1]),
                    max_spacing_meV=1000 * np.diff(e[n[0] : n[1]]).max(),
                    **stats,
                )
            )
    table("dft_levels", rows)
    assert len(rows) == 145 and len(common) == 43
    metrics = {}
    for k in ("within_25meV", "within_50meV", "within_100meV", "max_spacing_meV"):
        y = np.array([[r[k] for r in rows if r["common"] and r["d"] == d] for d in D])
        metrics[k] = y
    np.testing.assert_array_equal(
        [np.median(y, axis=1) for y in list(metrics.values())[:3]],
        [[22, 14, 42], [44, 28, 82], [52, 48, 144]],
    )
    assert [
        int(np.sum(y[2] > np.maximum(*y[:2]))) for y in list(metrics.values())[:3]
    ] == [36, 40, 42]
    gap = metrics["max_spacing_meV"]
    assert np.all(gap[2] < np.minimum(*gap[:2]))
    np.testing.assert_allclose(np.median(gap, axis=1), [86.8, 57.7, 15.2], atol=0.05)
    return common, series, metrics


def count_panels(axes, common, metrics):
    for ax, k, title, ylabel in zip(
        axes,
        ("within_50meV", "max_spacing_meV"),
        (
            "(d)  Within 50 meV of " + r"$E_{\mathrm{F}}$",
            "(e)  Largest spacing in [−4, 0] eV",
        ),
        ("Levels", "Spacing (meV)"),
    ):
        for y, c, m, d in zip(metrics[k], COLORS, "os^", D):
            ax.plot(
                ANGLES[common],
                y,
                m,
                color=c,
                mec="white",
                mew=0.35,
                ms=4.2,
                label=f"{d:.2f} Å",
            )
        ax.set(
            xlim=(29.45, 60.55),
            ylim=(0, 165 if k.startswith("within") else 125),
            xticks=[30, 36, 42, 48, 54, 60],
            ylabel=ylabel,
            xlabel=r"Twist $\theta$ (deg)",
        )
        ax.set_title(title, loc="left")
    axes[0].legend(
        ncol=3,
        loc="upper center",
        bbox_to_anchor=(0.50, 1.016),
        handletextpad=0.1,
        columnspacing=0.55,
        fontsize=7.1,
    )


def ranks(common, series):
    fig = plt.figure(figsize=(6.8, 5.75), layout="constrained")
    top, bot = fig.subfigures(2, 1, height_ratios=[1, 1.75])
    axes = top.subplots(1, 3, sharey=True)
    q = 0.43 + (np.arange(700) + 0.5) * 0.07 / 700
    for j, (ax, d) in enumerate(zip(axes, D)):
        ranks = np.full((700, 51), np.nan)
        for i, (e, basis) in series[d].items():
            ranks[:, i] = e[np.ceil(2 * basis * q).astype(int) - 1]
        delta = 1000 * (ranks - np.median(ranks[:, common], axis=1, keepdims=True))
        im = ax.imshow(
            display_columns(ax, delta, series[d]),
            origin="lower",
            extent=(29.7, 60.3, 0.43, 0.50),
            interpolation="nearest",
            aspect="auto",
            cmap="RdBu_r",
            vmin=-165,
            vmax=165,
        )
        ax.set(
            xlabel=r"Twist $\theta$ (deg)",
            xticks=[30, 40, 50, 60],
            yticks=[0.43, 0.45, 0.47, 0.49, 0.5],
        )
        ax.set_title(f"({'abc'[j]})  {d:.2f} Å", loc="left")
    axes[0].set_ylabel(r"Rank fraction $p$")
    top.colorbar(
        im, ax=axes, pad=0.02, label="Shift (meV)", extend="both", ticks=[-150, 0, 150]
    )
    axes = bot.subplots(2, 2, sharey="row")
    for j, i in enumerate((13, 14)):
        a, b = axes[:, j]
        for d, c in zip(D, COLORS):
            e, basis = series[d][i]
            for ax, low, high in [(a, -4.0, 0.5), (b, -0.15, 0.15)]:
                w = np.r_[low, e[(e > low) & (e <= high)], high]
                y = np.searchsorted(e, w, side="right")
                if ax == a:
                    ax.step(
                        w,
                        y / (2 * basis),
                        where="post",
                        color=c,
                        label=f"{d:.2f} Å",
                        lw=1.1,
                    )
                else:
                    ax.step(
                        w * 1000,
                        y - np.searchsorted(e, 0, "right"),
                        where="post",
                        color=c,
                        lw=0.9,
                    )
        a.set(xlim=(-4, 0.5), ylim=(0.43, 0.51), xlabel=r"$u$ (eV)")
        b.set(xlim=(-150, 150), ylim=(-125, 125), xlabel=r"$u$ (meV)")
        a.set_title(f"({'de'[j]})  {ANGLES[i]:.1f}°", loc="left")
        b.set_title(f"({'fg'[j]})  {ANGLES[i]:.1f}°", loc="left")
    axes[0, 0].legend(loc="upper left", handlelength=1, fontsize=7)
    axes[0, 0].set_ylabel(r"$N(u)/(2B)$")
    axes[1, 0].set_ylabel(r"$N(u)-N(0)$")
    save(fig, "ranks")


def angular():
    def read(name):
        return np.genfromtxt(OUT / f"ids_{name}.csv", delimiter=",", names=True)

    data, cross, control = map(read, ("fine", "cross", "counts"))
    assert (len(data), len(cross)) == (112, 8)
    for row in cross:
        (other,) = data[
            (data["R"] == row["R"]) & (data["angle_deg"] == row["angle_deg"])
        ]
        assert row == other
    fig, axes = plt.subplots(2, 2, figsize=(6.75, 4.7), layout="constrained")
    a, b, c, d = axes.flat
    for radius, col in zip([50, 75, 100, 150], [purple, blue, teal, orange]):
        s = np.sort(data[data["R"] == radius], order="angle_deg")
        z = np.round(s["angle_deg"] - STAR, 10)
        assert np.allclose(z, -z[::-1]) and len(np.unique(z)) == len(z) == 27 + 2 * (
            radius >= 100
        )
        assert np.all(s["d"] == 0.97)
        counts = np.array([s[f"N{v}"] for v in (2900, 2975, 3000, 3025, 3100)])
        assert np.all(np.diff(counts, axis=0) >= 0)
        n = counts[2]
        (n0,) = n[z == 0]
        (M,) = np.unique(s["M"])
        inside = counts[3] - counts[1]
        for theta in [STAR, 38.25] if radius >= 100 else [STAR]:
            (original,) = control[
                (control["R"] == radius)
                & (control["d"] == 0.97)
                & (abs(control["angle_deg"] - theta) < 1e-9)
            ]
            (hit,) = n[abs(s["angle_deg"] - theta) < 1e-9]
            assert hit == original["count2"]
        if radius == 150:
            assert np.all(n[abs(z) <= 0.020] == 101029)
            assert np.all(inside[abs(z) <= 0.015] == 0) and np.all(
                inside[abs(z) == 0.020] == 6
            )
            side = np.isclose(abs(z), 38.25 - STAR)
            np.testing.assert_array_equal(n[side], [101053, 101053])
            np.testing.assert_array_equal(inside[side], [6, 24])
            for t, lc, ls, expect in [
                ((1, 0, 2), blue, "-", 31.7),
                ((-1, 3, 1), orange, "--", -49.0),
            ]:
                y = M * (label(STAR + z, *t) - 3 / 7)
                pair = y - y[::-1]
                assert abs(pair[side][-1] - expect) < 0.05
                a.plot(z, y, ls, c=lc, lw=1.15, label=str(t))
                b.plot(z[z >= 0], pair[z >= 0], ls, c=lc, lw=1.15)
            a.plot(z, n - n0, ".-", c=".13", label="Disk", ms=4, lw=0.9)
            b.plot(z[z >= 0], (n - n[::-1])[z >= 0], ".-", c=".13", ms=4, lw=0.9)
            a.legend(
                loc="lower center",
                ncol=3,
                fontsize=7.1,
                handlelength=1,
                handletextpad=0.3,
                columnspacing=0.8,
            )
        for u, y in [(c, n - n0), (d, inside)]:
            u.plot(z, np.log10(1 + y), ".-", c=col, label=str(radius), lw=0.85, ms=3.6)
    a.set(
        xlim=(-0.0405, 0.0405),
        ylim=(-50, 47),
        xticks=[-0.04, -0.02, 0, 0.02, 0.04],
        ylabel=r"$K_R(\eta)-K_R(0)$",
    )
    b.set(
        xlim=(-0.001, 0.081),
        xticks=[0, 0.02, 0.04, 0.06, 0.08],
        ylabel=r"$K_R(\eta)-K_R(-\eta)$",
    )
    for u, t in zip(
        axes.flat,
        [
            "(a)  Change at 3$t$",
            "(b)  Opposite offsets",
            "(c)  Size dependence",
            "(d)  Levels near 3$t$",
        ],
    ):
        u.set_title(t, loc="left")
        u.set_xlabel(r"Offset $\eta$ (deg)")
    for u, ticks, title in [
        (c, [0, 3, 10, 30, 100, 300, 1000, 2000], "Additional levels"),
        (d, [0, 3, 10, 30, 100, 300], "Levels in window"),
    ]:
        u.set_yticks(np.log10(1 + np.array(ticks)), labels=ticks)
        u.set(xticks=[-0.08, -0.04, 0, 0.04, 0.08], xlim=(-0.083, 0.083), ylabel=title)
    c.legend(ncol=2, title=r"$R/a$", loc="upper center", fontsize=7)
    save(fig, "offsets")
