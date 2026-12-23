"""Test candidate fillings after accounting for the exposed lower sheet."""

import csv

import graphene_labels as gl
import matplotlib.pyplot as plt
import numpy as np
from graphene_distances import DATA, FIG, HA, OUT, inventory, table
from graphene_ids import label
from matplotlib.colors import LogNorm
from scipy.special import ndtr
from scipy.stats import rankdata


def references():
    """Both spin channels at the same cell height, basis and in-plane mesh."""
    with (OUT / "matched_sheets.csv").open() as fp:
        records = list(csv.DictReader(fp))
    refs = {}
    with np.load(DATA / "matched_sheets.npz") as archive:
        for row in records:
            name = row["name"]
            basis, n, d = name.split("_")[:3]
            key = int(n), basis, float(d)
            nc = 2 * int(n) ** 2
            assert nc == int(row["lower_c"])
            arr = archive[name]
            assert arr.shape == (2, 2 * nc + 300, 2)
            assert np.isfinite(arr).all() and (np.diff(arr[:, :, 0], axis=1) >= 0).all()
            assert np.max(abs(arr[:, :, 1].sum(axis=1) - 2 * nc)) < 0.1
            u = np.sort(arr[:, :, 0].ravel() - float(row["fermi_ha"])) * HA
            assert u[0] < -5 and u[-1] > 0
            index = int(row["index"])
            assert index not in refs.setdefault(key, {})
            refs[key][index] = u
    assert len(refs) == 16
    assert all(0 in v for v in refs.values())
    assert [(k, i) for k, v in refs.items() for i in v if i] == [
        ((25, "SZV", 2.15), 33)
    ]
    return refs


def mono(u, nc, sigma, delta, direct=False):
    """Excess per carbon per spin, with an optional energy shift in eV."""
    if sigma == 0:
        return lambda x: (
            (np.searchsorted(u, x + delta, side="right") - 4 * nc) / (2 * nc)
        )
    left, right = np.searchsorted(u, [delta - 4 - 10 * sigma, delta + 10 * sigma])
    levels, mult = np.unique(u[left:right], return_counts=True)

    def evaluate(x):
        y = x + delta
        total = np.empty_like(y)
        for start in range(0, len(y), 256):
            sl = slice(start, start + 256)
            total[sl] = left + ndtr((y[sl, None] - levels) / sigma) @ mult
        return (total - 4 * nc) / (2 * nc)

    if direct:
        return evaluate
    grid = np.linspace(-4, 0, 16001)
    excess = evaluate(grid)
    return lambda x: np.interp(x, grid, excess)


def spacings(key, spectrum, method, ref):
    e, nc, ne = spectrum
    lo, hi = np.searchsorted(e, [-4000 / gl.MEV, 0], side="right")
    j = np.arange(lo + 1, hi)
    gap = e[j] - e[j - 1]
    lower = 2 * key[0] ** 2
    exposed = 2 * lower - nc
    assert 0 < exposed < lower
    if method == "cell":
        exposed = 0
    pos = j - ne
    if ref is not None:
        mid = (e[j] + e[j - 1]) * (gl.MEV / 2000)
        pos = pos - 2 * exposed * ref(mid)
    # The subtraction is a coordinate assignment, not a spectral projector.
    # Sorting by the assigned coordinate also handles local order reversals.
    order = np.argsort(pos, kind="stable")
    return pos[order], gap[order], 2 * (nc - exposed), nc


def nearby(data, targets, width):
    pos, gap, scale, nc = data
    b = int(np.floor(nc / 1000 + 0.5))
    center = np.round(scale * targets, 9)
    if width == "fixed":
        half = b * scale / (2 * nc)
        low = np.searchsorted(pos, center - half, side="right")
        high = np.searchsorted(pos, center + half, side="right")
        ok = (low > 0) & (high < len(pos)) & (high > low)
        idx = low[..., None] + np.arange((high - low).max(initial=1))
        vals = np.where(idx < high[..., None], gap[idx.clip(max=len(pos) - 1)], -1)
    else:
        h = {"primary": b, "two": 1, "double": 2 * b}[width]
        pivot = np.searchsorted(pos, center, side="right")
        ok = (pivot >= h) & (pivot + h <= len(pos))
        vals = gap[np.clip(pivot, h, len(pos) - h)[..., None] + np.arange(-h, h)]
    return np.where(ok, vals.max(axis=-1), -1)


def candidate_scan(
    spectra, refs, matched, triples, mask, method, sigma, delta, width, direct=False
):
    targets = np.array([label(gl.ANGLES[matched], *t) for t in triples]).T
    values = np.zeros(
        (len(spectra), len(matched), len(triples), len(gl.SHIFTS)), np.int32
    )
    coords = {}
    for s, key in enumerate(spectra):
        density = {0: None}
        if method == "sheet":
            density = {
                i: mono(u, 2 * key[0] ** 2, sigma, delta, direct)
                for i, u in refs[key].items()
            }
        for a, i in enumerate(matched):
            coords[s, i] = spacings(
                key, spectra[key][i], method, density.get(i, density[0])
            )
            goals = targets[a, mask[a], None] + gl.SHIFTS / 1000
            values[s, a, mask[a]] = nearby(coords[s, i], goals, width)
    valid = mask & (values.min(axis=(0, 3)) >= 0)
    return values, valid, coords


def score(values, valid):
    ranks = (rankdata(values, axis=-1) - 1) / 40
    means = (ranks * valid[None, :, :, None]).sum(1) / valid.sum(0)[:, None]
    np.testing.assert_allclose(means.mean(axis=-1), 0.5)
    return means


def reorder(keys, matched, triples, valid, coords):
    """Same angular and three-degree block permutations as for the whole cell."""
    rng = np.random.default_rng(42)
    blocks = np.minimum(np.array(matched) // 5, 9)
    priority = np.vstack(
        (rng.random((999, len(matched))), rng.random((999, 10))[:, blocks])
    )
    scores = np.empty((len(keys), len(triples), len(priority) + 1))
    for j, triple in enumerate(triples):
        indices = np.array(matched)[valid[:, j]]
        goals = label(gl.ANGLES[indices], *triple)
        perm = np.vstack(
            (
                np.arange(len(indices)),
                priority[:, valid[:, j]].argsort(axis=1, kind="stable"),
            )
        )
        for s in range(len(keys)):
            peaks = np.array([nearby(coords[s, i], goals, "primary") for i in indices])
            assert peaks.min() >= 0
            ranks = (rankdata(peaks, axis=1) - 1) / (len(indices) - 1)
            scores[s, j] = ranks[np.arange(len(indices)), perm].mean(1)
    return gl.maxima(keys, scores)


def triple(t):
    return " ".join(str(int(x)) for x in t)


def summarize(name, keys, t, rank):
    rows = []
    for group, indices in [("joint", gl.TRIO), ("size_300", gl.PAIRS[0])]:
        shared = rank[[keys.index(k) for k in indices]].min(0)
        y = shared.max(0)
        rows.append(
            {
                "test": name,
                "group": group,
                "triple": triple(t[shared[:, gl.ZERO].argmax()]),
                "rank": y[gl.ZERO],
                "controls_ge": int(np.sum(y >= y[gl.ZERO] - 1e-12) - 1),
            }
        )
    for group in ("any_pair", "single"):
        y = gl.maxima(keys, rank)[group]
        rows.append(
            {
                "test": name,
                "group": group,
                "triple": "",
                "rank": y[gl.ZERO],
                "controls_ge": int(np.sum(y >= y[gl.ZERO] - 1e-12) - 1),
            }
        )
    return rows


def figures(spectra, triples, ranks, refs, whole):
    """Show the spacing maps and reference correction, then their controls."""
    keys = list(spectra)
    FIG.mkdir(exist_ok=True)
    plt.rcParams.update(
        {
            "font.size": 8.0,
            "axes.titlesize": 8.5,
            "axes.linewidth": 0.6,
            "pdf.fonttype": 42,
        }
    )
    names = ("cell", "area", "sheet")
    labels = ["Whole cell", "Area only", "Corrected"]
    ix = [keys.index(k) for k in (gl.TRIO[1], gl.TRIO[0], gl.TRIO[2])]
    ticks = [f"({a}, {b}, {c})" for a, b, c in triples]
    fig = plt.figure(figsize=(7.1, 4.12))
    maps = fig.add_gridspec(
        2, 1, left=0.092, right=0.405, bottom=0.24, top=0.93, hspace=0.30
    )
    for i, key in enumerate(gl.PAIRS[0]):
        ax = fig.add_subplot(maps[i])
        image = gl.spacing_map(ax, spectra[key], (-0.080, 0.002), 160, LogNorm(0.5, 100))
        gl.overlay(ax)
        ax.set_title(f"({'ab'[i]})  {key[0]} × {key[0]} SZV, 3.00 Å", loc="left")
        if not i:
            ax.set(xlabel="", xticklabels=[])
    bar = fig.colorbar(
        image,
        cax=fig.add_axes([0.092, 0.083, 0.313, 0.021]),
        orientation="horizontal",
        extend="both",
        ticks=[0.5, 2, 10, 50, 100],
    )
    bar.ax.set_xticklabels(["0.5", "2", "10", "50", "100"])
    bar.ax.tick_params(labelsize=7, pad=1)
    bar.set_label("Spacing (meV)", labelpad=1)
    grid = fig.add_gridspec(
        1, 3, left=0.527, right=0.99, bottom=0.24, top=0.88, wspace=0.12
    )
    fig.text(0.758, 0.948, "Candidate fillings at 2.20 Å", ha="center", fontsize=8.5)
    for i, name in enumerate(names):
        ax = fig.add_subplot(grid[i])
        r = ranks[name][ix]
        mat = r[:, :, gl.ZERO].T
        image = ax.imshow(mat, aspect="auto", cmap="RdBu", vmin=0.25, vmax=0.75)
        ax.set_xticks(np.arange(3), ["25\nSZV", "50\nSZV", "25\nDZVP"], fontsize=7)
        ax.set_yticks(
            range(len(triples)), ticks if not i else [""] * len(triples), fontsize=7
        )
        ax.tick_params(length=0)
        for col in range(3):
            for c, w in (("white", 2.0), ("black", 0.9)):
                ax.plot(col, mat[:, col].argmax(), "o", ms=5, mfc="none", mec=c, mew=w)
        ax.set_title(f"({'cde'[i]}) {labels[i]}", fontsize=7.1, loc="left")
    bar = fig.colorbar(
        image,
        cax=fig.add_axes([0.527, 0.083, 0.463, 0.021]),
        orientation="horizontal",
        ticks=[0.3, 0.4, 0.5, 0.6, 0.7],
    )
    bar.ax.tick_params(labelsize=7, pad=1)
    bar.set_label("Mean rank", labelpad=1)
    fig.savefig(FIG / "graphene_fillings.pdf", metadata={"CreationDate": None}, dpi=400)
    plt.close(fig)

    fig, (left, ax) = plt.subplots(1, 2, figsize=(7.1, 2.5), layout="constrained")
    gl.translated(left, keys, triples, whole)
    for i, name in enumerate(names):
        y = ranks[name][ix].min(0).max(0)
        color = (gl.RUST, "#797979", gl.BLUE)[i]
        ax.plot(
            gl.SHIFTS, y, color=color, lw=1, ls=("-", "--", "-")[i], label=labels[i]
        )
        ax.plot(
            0, y[gl.ZERO], "o", ms=4.5, mew=0.6, mec="white", color=color, zorder=4
        )
    ax.set_title("(b)  2.20 Å, best common curve", loc="left")
    ax.set(
        ylabel="Best common rank",
        xlabel=r"Shift in $\nu$ ($10^{-3}$)",
        xlim=(-21, 21),
        ylim=(0.36, 0.86),
    )
    ax.axvline(0, color=".4", lw=0.7, ls=":", zorder=0)
    ax.legend(loc="upper left", frameon=False, fontsize=7.1)
    ax.grid(axis="y", color=".9", lw=0.5)
    fig.savefig(FIG / "graphene_shifts.pdf", metadata={"CreationDate": None})
    plt.close(fig)

    fig, ax = plt.subplots(
        1,
        2,
        figsize=(7.1, 2.85),
        gridspec_kw={"width_ratios": [1, 1.65]},
        layout="constrained",
    )
    u = np.linspace(-4, 0, 2001)
    for i, s in enumerate(ix):
        size, basis, _ = keys[s]
        nu = mono(refs[keys[s]][0], 2 * size**2, 0.10, 0)
        ax[0].plot(
            u,
            nu(u),
            color=(gl.RUST, gl.BLUE, "#307851")[i],
            ls=("-", "--", "-.")[i],
            label=f"{size} {basis}",
            lw=1.1,
        )
    ax[0].set(
        xlabel=r"$E-E_{\rm F}$ (eV)", ylabel="Excess per carbon and spin", xlim=(-4, 0)
    )
    ax[0].set_title("(a) Isolated sheets", loc="left")
    ax[0].legend(frameon=False, fontsize=7.4, loc="lower right")
    order = sorted(
        range(len(keys)), key=lambda i: (keys[i][0], keys[i][1] == "DZVP", keys[i][2])
    )
    change = (ranks["sheet"] - ranks["cell"])[order, :, gl.ZERO].T
    lim = np.ceil(np.abs(change).max() * 10) / 10
    image = ax[1].imshow(change, aspect="auto", cmap="RdBu", vmin=-lim, vmax=lim)
    ax[1].set_yticks(range(len(triples)), ticks, fontsize=6.9)
    ax[1].set_xticks(
        range(len(keys)), [f"{keys[k][2]:.2f}" for k in order], rotation=90, fontsize=7
    )
    ax[1].set_xlabel(r"Separation $d$ ($\mathrm{\AA}$)")
    for boundary in (9.5, 12.5):
        ax[1].axvline(boundary, color="white", lw=1.2)
    for x, name in [(4.5, "(b)  25 SZV"), (11, "25 DZVP"), (14, "50 SZV")]:
        ax[1].text(
            x,
            1.03,
            name,
            ha="center",
            transform=ax[1].get_xaxis_transform(),
            fontsize=7.2,
        )
    fig.colorbar(image, ax=ax[1], label="Change in mean rank", pad=0.025)
    fig.savefig(
        FIG / "graphene_sheet_survey.pdf", metadata={"CreationDate": None}, dpi=350
    )
    plt.close(fig)


def main():
    groups = inventory()
    matched = sorted(set.intersection(*(set(g) for g in groups.values())))
    assert len(matched) == 37
    spectra = gl.read_levels(groups)
    keys = list(spectra)
    refs = references()
    assert set(keys) == set(refs)
    triples, usable, baseline = gl.scan(spectra, matched)
    assert len(triples) == 17
    configs = [
        ("cell", "cell", 0, 0, "primary"),
        ("area", "area", 0, 0, "primary"),
        ("sheet", "sheet", 0.10, 0, "primary"),
        ("fixed", "sheet", 0.10, 0, "fixed"),
        ("two", "sheet", 0.10, 0, "two"),
        ("double", "sheet", 0.10, 0, "double"),
        ("sharp", "sheet", 0, 0, "primary"),
        ("narrow", "sheet", 0.05, 0, "primary"),
        ("wide", "sheet", 0.20, 0, "primary"),
        ("minus", "sheet", 0.10, -0.1, "primary"),
        ("plus", "sheet", 0.10, 0.1, "primary"),
    ]
    results = {}
    primary = ("cell", "area", "sheet")
    for test, method, sigma, delta, width in configs:
        vals, ok, coords = candidate_scan(
            spectra, refs, matched, triples, usable, method, sigma, delta, width
        )
        if test == "cell":
            np.testing.assert_array_equal(vals[:, usable], baseline[0][:, usable])
        results[test] = (vals, ok, coords if test in primary else None)
    matched_ok = np.logical_and.reduce([results[key][1] for key in primary])
    # Check every translated strip of the common curve without interpolation.
    (j,) = np.flatnonzero((triples == [-3, 3, 1]).all(1))
    sub = {k: spectra[k] for k in gl.TRIO}
    direct, _, _ = candidate_scan(
        sub,
        refs,
        matched,
        triples[[j]],
        matched_ok[:, [j]],
        "sheet",
        0.10,
        0,
        "primary",
        direct=True,
    )
    ix = [keys.index(k) for k in sub]
    np.testing.assert_array_equal(
        direct[:, matched_ok[:, j], 0], results["sheet"][0][ix][:, matched_ok[:, j], j]
    )
    summary, detail, permutations = [], [], []
    ranks = {}
    for test, (v, valid, coords) in results.items():
        support = valid & matched_ok
        keep = support.sum(0) >= 19
        t = triples[keep]
        mask = support[:, keep]
        r = score(v[:, :, keep], mask)
        for row in summarize(test, keys, t, r):
            row.update(
                curves=len(t),
                curve_angles=int(mask.sum()),
                min_angles=mask.sum(0).min(),
                max_angles=mask.sum(0).max(),
            )
            summary.append(row)
        if test not in primary:
            continue
        ranks[test] = r
        for group, x in reorder(keys, matched, t, mask, coords).items():
            counts = (x[1:] >= x[0] - 1e-12).reshape(2, -1).sum(axis=1)
            permutations.append(
                {
                    "test": test,
                    "group": group,
                    "observed": x[0],
                    "shuffled_ge": counts[0],
                    "blocks_ge": counts[1],
                    "permutations": 999,
                }
            )
        vv = v[:, :, keep]
        for j, c in enumerate(t):
            for s, (size, basis, d) in enumerate(keys):
                peak = vv[s, mask[:, j], j] * gl.MEV
                control = np.delete(peak, gl.ZERO, axis=1)
                detail.append(
                    {
                        "test": test,
                        "size": size,
                        "basis": basis,
                        "d": d,
                        "triple": triple(c),
                        "angles": len(peak),
                        "rank": r[s, j, gl.ZERO],
                        "median_meV": np.median(peak[:, gl.ZERO]),
                        "control_meV": np.median(np.median(control, axis=1)),
                    }
                )
    table("sheet_comparison", summary)
    table("sheet_series", detail)
    table("sheet_order", permutations)
    # Matching reduces the angle set, but all candidate curves survive.
    assert (matched_ok.sum(0) >= 19).all()
    figures(spectra, triples, ranks, refs, score(baseline[0], usable))
    print("Matched angular counts", matched_ok.sum(0))
    for row in summary:
        if row["group"] == "joint" or row["test"] in primary:
            print(row)
    for row in permutations:
        if row["group"] in ("joint", "size_300"):
            print(row)


if __name__ == "__main__":
    main()
