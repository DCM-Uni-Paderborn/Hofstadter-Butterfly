"""Reproduce the Harper, registry and plateau figures and numerical tables."""
from math import gcd
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
OUT = DATA / "bellissard_local"
FIG = ROOT / "figures"
BLUE, RED, TEAL, INK = "#19629c", "#b22e4f", "#008477", "#20334a"
COLORS = (BLUE, TEAL, RED)
RADII = (20, 25, 30)
plt.rcParams.update({"font.size": 10, "legend.fontsize": 8.5, "axes.spines.top": False,
                     "axes.spines.right": False, "pdf.fonttype": 42, "axes.labelcolor": INK,
                     "axes.titleweight": "bold", "axes.titlesize": 10.5, "axes.titlepad": 7,
                     "axes.titlelocation": "left", "legend.frameon": False, "axes.linewidth": .7})


def save(fig, name):
    FIG.mkdir(exist_ok=True)
    fig.savefig(FIG / f"bellissard_{name}.pdf", dpi=450, bbox_inches="tight", pad_inches=.025)
    plt.close(fig)


def hamiltonian(p, q, k, phi):
    j = np.arange(q)
    h = np.zeros(np.broadcast_shapes(k.shape, phi.shape) + (q, q), complex)
    h[..., j, j] = 2*np.cos(2*np.pi*p*j/q + phi[..., None])
    h[..., j[:-1], j[1:]] = h[..., j[1:], j[:-1]] = 1
    h[..., 0, -1] = np.exp(-1j*k)
    h[..., -1, 0] = np.exp(1j*k)
    return h


def link(v, axis):
    # Compute determinant phases by pivoted elimination, also testing all links.
    m = v.conj().swapaxes(-1, -2) @ np.roll(v, -1, axis)
    sv = np.linalg.svd(m, compute_uv=False).min()
    assert sv > .90
    b = m.reshape(-1, *m.shape[-2:]).copy()
    a = np.arange(len(b))
    z = np.ones(len(b), complex)
    for i in range(b.shape[-1]):
        ix = i + np.argmax(abs(b[:, i:, i]), axis=1)
        b[a, i], b[a, ix] = b[a, ix].copy(), b[a, i].copy()
        z *= np.where(ix == i, 1, -1)*b[:, i, i]
        b[:, i+1:, i+1:] -= (b[:, i+1:, i, None]/b[:, i, i, None, None]
                             * b[:, None, i, i+1:])
    return (z/abs(z)).reshape(m.shape[:2]), sv


def pump(n, p, q, sign):
    grid = 2*np.pi*np.arange(n)/n
    e, v = np.linalg.eigh(hamiltonian(p, q, grid[:, None], sign*grid[None, :]))
    v = v[..., :p]
    # The nearest mesh point is within pi/n in each coordinate.
    margin = min(-1-e[..., p-1].max(), e[..., p].min()+1)
    assert margin > 3*np.pi/n
    u, su = link(v, 0)
    w, sw = link(v, 1)
    phase = -np.angle(u*np.roll(w, -1, 0)*np.roll(u, -1, 1).conj()*w.conj())
    c = phase.sum()/(2*np.pi)
    z = u.prod(axis=0)
    winding = np.unwrap(np.angle(np.r_[z, z[0]]/z[0]))/(2*np.pi)
    assert abs(c-sign) < 1e-10 and abs(winding[-1]-c) < 1e-10
    return e, winding, (p, q, n, sign, margin, min(su, sw), abs(phase).max(), c, winding[-1])


def harper():
    fig, (a, b, c) = plt.subplots(1, 3, figsize=(7.8, 2.55), layout="constrained",
                                  gridspec_kw={"width_ratios": [1.32, 1, 1]})
    for q in range(3, 46):
        for p in range(1, q):
            if gcd(p, q) != 1:
                continue
            # For V/t=2 the two opposite corners give the band edges.
            e = np.linalg.eigvalsh(hamiltonian(p, q, np.array([0., np.pi]),
                                              np.array([0., np.pi/q])))
            a.vlines(np.full(q, p/q), e.min(axis=0), e.max(axis=0), color=INK, lw=.33)
            a.scatter(np.full(e.size, p/q), e.ravel(), c=INK, s=.22, lw=0)
    a.plot([8/21], [-1], "o", ms=5, mfc=RED, mec="white", mew=.55)
    a.set(xlim=(0, 1), ylim=(-4, 4), xticks=[0, .5, 1], xlabel=r"Flux ratio $\alpha$",
          ylabel=r"$E/t$", title="(a)  Harper spectrum")
    rows = []
    for p, q in ((2, 5), (3, 8), (5, 13), (8, 21)):
        for n in (16, 32, 64):
            e, wp, plus = pump(n, p, q, 1)
            em, wm, minus = pump(n, p, q, -1)
            dif = abs(e-em).max()
            assert dif < 1e-11
            rows.extend([(*plus, dif), (*minus, dif)])
    np.savetxt(OUT / "pump.csv", rows, delimiter=",", comments="",
               header="p,q,mesh,sign,margin,min_singular_value,max_abs_phase,C,winding,max_delta")
    lo, hi = e[..., p-1].max(), e[..., p].min()
    b.axvspan(lo, hi, color="#e5f1f0")
    x = np.sort(e.ravel())
    b.step(x, np.arange(1, len(x)+1)/len(x), where="post", lw=1.35, color=INK)
    b.plot([-1], [p/q], "o", color=RED, ms=4)
    b.text(-1.04, .455, r"$8/21$", ha="center", color=RED)
    b.set(xlim=(-2.8, 1.1), ylim=(0, .71), xlabel=r"$E/t$", ylabel="States per site",
          title="(b)  State count")
    for sign, y, color in [("+", wp, BLUE), ("−", wm, RED)]:
        c.plot(np.linspace(0, 1, n+1), y, lw=1.65, color=color, label=f"{sign} cycle")
    c.axhline(0, color="0.7", lw=.65, zorder=-1)
    c.set(xlim=(0, 1), ylim=(-1.12, 1.12), xlabel=r"$\phi/(2\pi)$",
          ylabel=r"$\Delta\arg W/(2\pi)$", title="(c)  Wilson loop")
    c.text(.63, .86, "+1", color=BLUE, ha="right")
    c.text(.90, -.73, "−1", color=RED, ha="right")
    save(fig, "harper")
    print("minimum margin, singular value, largest plaquette phase, discrepancy",
          min(r[4] for r in rows), min(r[5] for r in rows), max(r[6] for r in rows),
          max(r[-1] for r in rows))


def bulk(d):
    return 4*np.pi*.03*(d+.015)*np.exp(2*(1-d)/.03)/(3*np.sqrt(3))


def registry():
    fig, (a, b, c) = plt.subplots(1, 3, figsize=(7.85, 2.67), layout="constrained",
                                  gridspec_kw={"width_ratios": [.9, 1.45, 1.15]})
    dist = np.linspace(.955, 1.02, 250)
    a.plot(dist, np.exp((1-dist)/.03), color=INK)
    a.axhline(1, ls=":", color="0.55")
    rows = np.genfromtxt(DATA / "bellissard_model_moments.csv", delimiter=",", skip_header=1)
    assert rows.shape == (123, 8) and rows[:, -1].max() < 1e-10
    for d, col in zip((.99, .98, .97), COLORS):
        a.scatter(d, np.exp((1-d)/.03), s=27, c=col, zorder=3)
        subset = rows[rows[:, 0] == d]
        angle, mom = subset[:, 2], subset[:, 5]
        if d != .98:
            with np.load(DATA / f"bellissard_butterfly/R25_d{d}_xi0.03_n241.npz") as g:
                angle = np.degrees(g["theta"])
                mom = np.mean(g["eigenvalues"]**2, axis=1)-subset[0, 4]
                assert np.max(abs(mom[::6]-subset[:, 5])) < 1e-10
        b.axhline(bulk(d), color=col, ls="--", lw=.9)
        b.plot(angle, mom, ".-", lw=.85, ms=2.3, color=col, label=f"{d:.2f}")
        print("distance, bulk, 30 deg", d, bulk(d), mom[len(mom)//2])
    a.set(xlim=(.955, 1.02), ylim=(0, 4.7), xlabel=r"$d/a$",
          ylabel=r"$t_\perp^{\max}/t_{\rm nn}$", title="(a)  Hopping")
    b.set(xlim=(0, 60), xticks=[0, 15, 30, 45, 60], yscale="log", ylim=(.05, 9),
          xlabel=r"Twist $\theta$ (deg)", ylabel=r"$M_R$", title="(b)  Interlayer moment")
    b.legend(loc="upper center", ncol=3, handlelength=.85, columnspacing=.65, handletextpad=.3)
    for r, col in zip(RADII, COLORS):
        g = np.load(OUT / f"R{r}_registry.npz")
        x, y = g["angles"], g["moment"][:, 1]/bulk(.97)
        assert x[y.argmax()] == g["theta_star"]
        c.plot(x, y, color=col, lw=1.2, label=f"{r}")
    c.axhline(1, color=INK, ls="--", lw=.8)
    c.axvline(g["theta_star"], color="0.45", ls=":", lw=.7)
    c.set(xlim=(37, 39.5), ylim=(.75, 2.22), xlabel=r"Twist $\theta$ (deg)",
          ylabel=r"$M_R/M_\infty$", title="(c)  Registry peak")
    c.legend(loc="upper left", handlelength=1, title=r"$R/a$", borderpad=.1)
    save(fig, "registry")


def plateau():
    fig = plt.figure(figsize=(7.35, 5.4), layout="constrained")
    grid = fig.add_gridspec(2, 1, height_ratios=(1, 1.12))
    top = grid[0].subgridspec(1, 2)
    bottom = grid[1].subgridspec(1, 3, width_ratios=(1, 1, 1.25))
    a, b = [fig.add_subplot(s) for s in top]
    c, f, g = [fig.add_subplot(s) for s in bottom]
    results = []
    for i, (d, ax, lo, hi) in enumerate([(.99, a, 2.860, 2.893), (.97, b, 3.198, 3.324)]):
        ax.axvspan(lo, hi, color="#e1edec")
        for r, col in zip(RADII, COLORS):
            with np.load(DATA / f"bellissard_robustness/R{r}_controls.npz") as data:
                e = data["eigenvalues"][i, 2]
                mono = data["monolayer_eigenvalues"]
            j = e.searchsorted(lo)
            assert e[j-1] < lo and e[j] > hi
            results.append((r, d, j, len(e), j/len(e), e[j-1], e[j]))
            ax.step(e, np.arange(1, len(e)+1)/len(e), where="post", lw=1.25,
                    color=col, label=f"{r}")
            if r == 25:
                ax.step(mono, np.arange(1, len(mono)+1)/len(mono), where="post",
                        lw=1.1, ls="--", color=INK)
                ax.hlines(1, mono[-1], 3.5, ls="--", lw=1.1, color=INK)
        ax.set(xlim=[(2.77, 2.98), (3.04, 3.49)][i], ylim=(.965, 1.003),
               xlabel=r"$\epsilon=E/t_{\rm nn}$", ylabel=r"$F_R$",
               title="("+["a", "b"][i]+rf")  $d/a={d}$")
        ax.yaxis.set_major_formatter("{x:.2f}")
    a.legend(loc="upper left", ncol=3, handlelength=1, columnspacing=.7,
             title=None, handletextpad=.3)
    np.savetxt(OUT / "plateaus.csv", results, delimiter=",", comments="",
               header="R,d,rank,dimension,count,lower,upper")
    rim = []
    for r in RADII:
        z = np.load(OUT / f"R{r}_d0.97.npz")
        pos, e, w = z["sites"], z["energy"], z["weights"]
        radius = np.linalg.norm(pos, axis=1)
        edge = radius > r-2+1e-8
        entry = [r, edge.mean()]
        for ax, name, l, u in [(c, "(c)  Below", 3.098, 3.198), (f, "(d)  Above", 3.324, 3.424)]:
            use = (e >= l) & (e <= u)
            local = w[:, use].mean(axis=1)
            assert abs(local.sum()-1) < 1e-11
            entry.extend([use.sum(), local[edge].sum()])
            if r == 30:
                ix = np.argsort(local)
                dots = ax.scatter(*pos[ix].T, c=np.maximum(local[ix], 1e-7), cmap="magma",
                                  norm=LogNorm(1e-7, 1e-2), s=5.1, linewidth=0)
                ax.add_patch(plt.Circle((0, 0), 28, fill=False, lw=.7, color="#65e2de", ls="--"))
                ax.set(aspect="equal", xlim=(-31, 31), ylim=(-31, 31), title=name)
                ax.set_axis_off()
        rim.append(entry)
    cb = fig.colorbar(dots, ax=[c, f], location="bottom", fraction=.085, pad=.025,
                      ticks=[1e-7, 1e-5, 1e-3, 1e-2], aspect=32)
    cb.set_label("Mean weight per site")
    rows = np.array(rim)
    np.savetxt(OUT / "rim.csv", rows, delimiter=",", comments="",
               header="R,site_fraction,n_lower,lower_share,n_upper,upper_share")
    for off, col, k, label in [(-.24, BLUE, 3, "Below"), (0, "#adb9c6", 1, "Sites"),
                               (.24, RED, 5, "Above")]:
        g.bar(np.arange(3)+off, rows[:, k]*100, color=col, width=.23, label=label)
    g.set(xticks=range(3), xticklabels=RADII, ylim=(0, 58), xlabel=r"$R/a$",
          ylabel="Rim fraction (%)", title="(e)  Rim weights")
    g.legend(loc="upper center", ncol=3, handlelength=.85, borderpad=.1,
             columnspacing=.65, handletextpad=.3, fontsize=8)
    save(fig, "plateau")
    print("R, sites, states and weights", rows)


if __name__ == "__main__":
    harper()
    registry()
    plateau()
