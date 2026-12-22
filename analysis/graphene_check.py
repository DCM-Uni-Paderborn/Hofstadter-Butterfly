"""Cross-check the numerical tables and accepted configurations against the article."""

import csv

import numpy as np
from graphene_distances import DATA, OUT, inventory, samples


def read(name):
    with (OUT / f"{name}.csv").open() as fp:
        return list(csv.DictReader(fp))


def check_rotation():
    rows = read("rotation")
    assert len(rows) == 3 * 8 * 50 + 20
    grouped = {}
    for r in rows:
        key = r["sample"], r["observable"]
        k = int(r["step"])
        assert k not in grouped.setdefault(key, {})
        grouped[key][k] = r
        for j in range(3):
            assert (
                0
                <= float(r[f"q25_{j}"])
                <= float(r[f"median_{j}"])
                <= float(r[f"q75_{j}"])
            )
            if j and r["observable"] != "centroid":
                np.testing.assert_allclose(
                    float(r[f"ratio_{j}"]),
                    float(r[f"median_{j}"]) / float(r[f"median_{j - 1}"]),
                )
    for (sample, metric), g in grouped.items():
        assert sorted(g) == list(range(1, 21 if sample == "disk" else 51))
        assert (
            sum(int(x["pairs"]) for x in g.values())
            == {"primary50": 903, "common25": 903, "common50": 903, "disk": 210}[sample]
        )
    for metric, ref in {
        "pz": [1.979, 1.110],
        "centered": [1.595, 0.770],
        "centered_count": [1.790, 0.845],
        "centered_wide": [2.039, 1.172],
        "centered_narrow": [1.500, 0.899],
        "centered_below": [1.757, 0.691],
    }.items():
        g = grouped["primary50", metric]
        np.testing.assert_allclose(
            [float(g[k]["ratio_2"]) for k in (5, 25)], ref, rtol=0, atol=0.00051
        )
    g = grouped["primary50", "centered"]
    assert all((float(r["ratio_2"]) > 1) == (k <= 16) for k, r in g.items())
    ctrl = read("rotation_controls")
    assert len(ctrl) == 12
    for r in ctrl:
        if r["selection"] == "all":
            assert float(r["loo_min"]) <= float(r["ratio_2"]) <= float(r["loo_max"])
        else:
            assert int(r["pairs"]) == 11
    assert len({r["midpoint_deg"] for r in ctrl if r["selection"] == "midpoints"}) == 1
    print("All rotation bins, angular controls and amplitude ratios passed.")


def check_labels():
    counts = read("neutral_counts")
    assert (
        len(counts) == 793 and sum(int(r["levels"]) - 1 for r in counts) == 11_310_425
    )
    assert max(float(r["nu_max"]) for r in counts) < 0.136
    scores = [r for r in read("label_scores") if r["width"] == "primary"]
    assert len(scores) == 17 * 16
    for size, expected in [("25", [19.4, 11.5]), ("50", [6.1, 4.8])]:
        winner = max(
            (r for r in scores if r["size"] == size and float(r["d"]) == 3.0),
            key=lambda r: float(r["score"]),
        )
        assert tuple(int(winner[k]) for k in ("n", "m", "k", "angles")) == (
            1,
            -1,
            -1,
            27,
        )
        np.testing.assert_allclose(
            [float(winner[k]) for k in ("median_meV", "control_meV")],
            expected,
            atol=0.05,
            rtol=0,
        )
    for width, expected in [
        ("primary", [6, 16, 31]),
        ("two_ranks", [23, 15, 34]),
        ("double", [3, 10, 34]),
    ]:
        rows = [r for r in read("label_controls") if r["width"] == width]
        assert sorted(int(r["shift"]) for r in rows) == list(range(-20, 21))
        target = next(r for r in rows if r["shift"] == "0")
        for field, count in zip(("size_300", "any_pair", "joint"), expected):
            assert (
                sum(float(r[field]) >= float(target[field]) - 1e-12 for r in rows)
                == count + 1
            )
    pair = next(r for r in read("label_reordered") if r["comparison"] == "any_pair")
    assert tuple(
        int(pair[k]) for k in ("permutations", "at_least", "block_at_least")
    ) == (999, 2, 74)


def check_sheets():
    rows = read("sheet_series")
    assert len(rows) == 3 * 16 * 17
    for r in rows:
        assert 19 <= int(r["angles"]) <= 33
    shared = {
        r["test"]: (float(r["rank"]), int(r["controls_ge"]))
        for r in read("sheet_comparison")
        if r["group"] == "joint"
    }
    for test, rank, controls in [
        ("cell", 0.526, 31),
        ("area", 0.593, 12),
        ("sheet", 0.613, 7),
        ("sharp", 0.583, 12),
        ("narrow", 0.609, 8),
        ("wide", 0.638, 2),
        ("minus", 0.564, 23),
        ("plus", 0.618, 5),
        ("fixed", 0.622, 4),
        ("two", 0.585, 9),
        ("double", 0.697, 1),
    ]:
        observed, count = shared[test]
        assert abs(observed - rank) < 0.000501 and count == controls
    for n, basis, rank in [
        ("25", "SZV", 0.613),
        ("50", "SZV", 0.651),
        ("25", "DZVP", 0.636),
    ]:
        best = max(
            (
                r
                for r in rows
                if r["test"] == "sheet"
                and float(r["d"]) == 2.2
                and r["size"] == n
                and r["basis"] == basis
            ),
            key=lambda r: float(r["rank"]),
        )
        assert best["triple"] == "-3 3 1" and int(best["angles"]) == 30
        assert abs(float(best["rank"]) - rank) < 0.000501


def main():
    check_labels()
    check_sheets()
    check_rotation()
    groups = inventory()
    sel = samples(groups)
    assert list(map(len, sel.values())) == [43, 43, 43]
    with (DATA / "calculations.csv").open() as fp:
        records = list(csv.DictReader(fp))
    assert len(records) == 808
    assert sum(r["scf_converged"] == "True" for r in records) == 796
    assert sum(r["input_scf_guess"] == "RESTART" for r in records) == 191
    assert sum(r["atomic_fallback"] == "True" for r in records) == 107
    assert sel[50] == sel["size"] and sel[25] != sel[50]
    actual = {
        (int(r["size"]), r["basis"], float(r["d"]), int(r["index"]))
        for r in read("angles")
    }
    assert actual == {(*k, i) for k, g in groups.items() for i in g}
    assert len(actual) == 793
    rows = read("distances")
    assert len(rows) == 22 and len(read("coverage")) == 44
    for r in rows:
        n = int(r["size"])
        assert int(r["valid"]) == len(groups[n, r["basis"], float(r["d"])])
        assert abs(float(r["fine"]) - float(r["pz"])) < 0.000006
        assert abs(float(r["alpha"]) - float(r["beta"])) < 0.0002
        m = int(r["angles"])
        assert int(r["pairs"]) == m * (m - 1) // 2
    checks = [
        (
            "primary",
            "50",
            "SZV",
            [3.0, 2.55, 2.2],
            ["pz", "count", "centered", "matched", "step1", "step5"],
            [
                [21.0, 21.7, 20.2, 5.8, 2.6, 10.2],
                [42.1, 42.1, 40.1, 13.7, 5.0, 19.3],
                [59.2, 70.9, 39.1, 20.0, 10.0, 38.2],
            ],
        ),
        (
            "primary",
            "25",
            "SZV",
            [3.3, 2.25, 2.2, 2.15, 2.0],
            ["pz"],
            [[27.7], [55.7], [58.1], [51.0], [49.0]],
        ),
        ("primary", "25", "DZVP", [2.25, 2.2, 2.15], ["pz"], [[41.3], [43.0], [39.1]]),
        ("size", "25", "SZV", [3.0, 2.55, 2.2], ["pz"], [[32.3], [41.1], [63.2]]),
        ("size", "50", "SZV", [3.0, 2.55, 2.2], ["pz"], [[21.0], [42.1], [59.2]]),
    ]
    for sample, size, basis, ds, labels, expected in checks:
        series = {
            float(r["d"]): r
            for r in rows
            if (r["sample"], r["size"], r["basis"]) == (sample, size, basis)
        }
        values = [[float(series[d][k]) * 1000 for k in labels] for d in ds]
        np.testing.assert_allclose(values, expected, rtol=0, atol=0.050001)
    a = read("model")
    np.testing.assert_allclose(
        [float(r["full"]) for r in a], [0.02338, 0.03532, 0.05033], atol=5e-6, rtol=0
    )
    with np.load(DATA / "monolayer_spectra.npz") as spectra:
        assert len(spectra.files) == 18
    print("Both spins, angle selection, rounded distances and model checks passed.")


if __name__ == "__main__":
    main()
