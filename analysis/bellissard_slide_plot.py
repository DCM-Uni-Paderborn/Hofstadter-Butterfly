"""Verify the compact sliding data and plot the upper-layer cycle."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from bellissard_slide import EF, M, OUT, RANK

BLUE, RED, TEAL, INK = "#19629c", "#b22e4f", "#008477", "#20334a"


def read(name):
    return np.genfromtxt(OUT / (name + ".csv"), delimiter=",", names=True)


def check():
    cover = read("cover")
    assert np.all(cover["minimum_margin"] > .01)
    assert np.all(cover["ns"] == 16 * cover["nk"])
    assert np.sum(cover["accepted_boxes"] / (cover["ns"] * cover["nk"]**2)) == 1
    control = read("controls")
    assert np.allclose(control["bottom"] - control["top"],
                       [-.214073, .772212, -.167639], atol=1e-6)
    tensor = read("tensor")
    expected = np.array([[[-3, -5], [5, 2]], [[-5, -3], [3, -2]]])
    assert np.array_equal((expected @ M).sum(0), -RANK * np.eye(2))
    assert len(tensor) == 32
    assert min(tensor["min_sv"]) > .81 and max(tensor["max_flux"]) < .115
    assert max(tensor["closure"]) < 1e-9 and max(tensor["max_wilson_step"]) < 1.31
    for row in tensor:
        target = row["sign"] * expected[int(row["layer"]), int(row["current"]), int(row["slide"])]
        assert abs(row["chern"] - target) < 1e-9 and abs(row["winding"] - target) < 1e-9
    for layer, j, x, y in read("filled"):
        assert np.allclose([x, y], -14 * np.linalg.inv(M[int(layer)])[:, int(j)])
    edges = read("edges")
    e = edges[edges["nk"] == 48]
    assert np.allclose([e["min24"].min() - e["max23"].max(),
                        (e["min24"] - e["max23"]).min(), e["direct"].min()],
                       [.101767, .235569, .256051], atol=1e-6)
    charge = read("charge")
    coarse, fine = [charge[charge["nk"] == n] for n in (24, 48)]
    for key in ["s", "q1", "q2", "drag1", "drag2"]:
        assert max(abs(fine[key][::2] - coarse[key])) < 7e-5
    assert np.allclose([fine["q1"][-1], fine["q2"][-1]], [-5, 3])
    assert np.allclose([fine["drag1"][-1], fine["drag2"][-1]],
                       -np.array([3, -2]) * e["upper_population"].mean() / 7)
    return e, fine


def plot():
    e, q = check()
    w = read("loops")
    plt.rcParams.update({"font.size": 10.5, "axes.spines.top": False, "pdf.fonttype": 42,
                         "axes.spines.right": False, "axes.titleweight": "bold",
                         "axes.titlelocation": "left", "axes.titlesize": 11,
                         "axes.titlecolor": INK, "axes.labelcolor": INK, "axes.linewidth": .7})
    fig, ((a, b), (c, d)) = plt.subplots(2, 2, figsize=(7.1, 4.65), layout="constrained")
    for ax in [a, b, c, d]:
        ax.set_xlim(0, 1)
        ax.set_xticks([0, .25, .5, .75, 1], ["0", "1/4", "1/2", "3/4", "1"])
        if ax != a:
            ax.axhline(0, color=".55", lw=.75)
        if ax in [c, d]:
            ax.set_xlabel(r"Fraction of a primitive slide $s$")
    a.set_title("(a)  Band edges")
    a.set_ylabel(r"Energy / $t_{\mathrm{nn}}$")
    a.axhspan(EF - .01, EF + .01, color=TEAL, alpha=.5, lw=0)
    for band, color in [("23", BLUE), ("24", RED)]:
        lo, hi = [np.r_[e[key + band], e[key + band][0]] for key in ("min", "max")]
        a.fill_between(q["s"], lo, hi, color=color, alpha=.21, lw=0)
        a.plot(q["s"], hi if band == "23" else lo, color=color, lw=1.5)
        a.text(.31, 1.78 if band == "23" else 3.02, band, color=color,
               weight="bold", ha="center", va="center", bbox={"fc": "white", "ec": "none", "pad": .5})
    b.set_title("(b)  Wilson winding")
    b.set_ylabel(r"$\Delta\arg W_i/(2\pi)$")
    b.set_xlim(0, 1.14)
    b.set_yticks([-5, -3, 0, 3, 5])
    for key, color in [("1", BLUE), ("2", RED)]:
        for sign, style in [("forward", "-"), ("reverse", "--")]:
            data = w[sign + key]
            b.plot(w["s"], data, style, color=color, lw=1.6)
            b.text(1.025, data[-1], f"${data[-1]:+.0f}$", color=color, va="center")
    c.set_title("(c)  Beyond rigid motion")
    c.set_ylabel(r"$(Q_i-Q_i^{\mathrm{rig}})/e$")
    for key, color in [("1", BLUE), ("2", RED)]:
        c.plot(q["s"], q["q" + key] - q["drag" + key], color=color, lw=1.65,
               label=r"$i=" + key + "$")
    c.set_ylim(-.61, .36)
    c.legend(loc="lower center", ncol=2, frameon=False, handlelength=1.5, borderpad=0)
    d.set_title("(d)  Transverse charge")
    d.set_ylabel(r"$(2Q_1+3Q_2)/e$")
    d.set_yticks([-1.5, -1, -.5, 0, .5])
    d.axhline(-1, color=".5", ls=":", lw=1)
    y = 2 * q["q1"] + 3 * q["q2"]
    d.plot(q["s"], y, color=TEAL, lw=1.75)
    d.plot([0, 1], y[[0, -1]], "o", ms=5, color=TEAL, clip_on=False)
    folder = Path(__file__).resolve().parents[1] / "figures"
    folder.mkdir(exist_ok=True)
    fig.savefig(folder / "bellissard_slide.pdf", bbox_inches="tight", pad_inches=.025)
    plt.close(fig)


if __name__ == "__main__":
    plot()
