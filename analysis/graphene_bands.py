"""Periodic 28-orbital control for the site-centered coincidence rotation."""

import csv
from itertools import product
from pathlib import Path

import numpy as np


def blocks(distance, shift):
    # Row-vector convention. The translations have index 7 in both layers.
    a = np.array([[np.sqrt(3), 0.0], [np.sqrt(3) / 2, 1.5]])
    c, s = 11 / 14, 5 * np.sqrt(3) / 14
    rot = np.array([[c, s], [-s, c]])
    cell = np.array([[-1, 3], [-3, 2]]) @ a
    assert np.allclose(cell, np.array([[1, 2], [-2, 3]]) @ a @ rot)
    mono = np.array([i * a[0] + [0.0, b] for i, b in product(range(7), [0, 1])])
    xy = np.vstack((mono, mono @ rot + [0.0, shift]))
    frac = np.round(xy @ np.linalg.inv(cell), 13) % 1
    assert all(len(np.unique(layer, axis=0)) == 14 for layer in np.split(frac, 2))
    translations = np.array(list(product(range(-2, 3), repeat=2)))
    delta = (
        translations[:, None, None, :] + frac[None, None, :, :] - frac[None, :, None, :]
    )
    z = np.repeat([0.0, distance], 14)
    r = np.hypot(np.linalg.norm(delta @ cell, axis=-1), z[:, None] - z)
    assert np.sum(r == 0) == 28
    r[(r == 0) | (r > 2.05)] = np.inf
    h = np.exp((1 - r) / 0.03)
    assert np.allclose(h, h[::-1].transpose(0, 2, 1))
    # Row-sum bound in the Bloch gauge including intra-cell positions.
    bound = np.pi * np.max((h * np.abs(delta).sum(axis=-1)).sum(axis=(0, 2)))
    nonzero = h.any(axis=(1, 2))
    return translations[nonzero], h[nonzero], bound


def edges(distance, shift, mesh):
    translations, h, bound = blocks(distance, shift)
    k = np.array(list(product(np.arange(mesh) / mesh, repeat=2)))
    top, bottom = -np.inf, np.inf
    for start in range(0, len(k), 1024):
        phases = np.exp(2j * np.pi * (k[start : start + 1024] @ translations.T))
        hk = (phases @ h.reshape(len(h), -1)).reshape(-1, 28, 28)
        assert np.allclose(hk, hk.conj().transpose(0, 2, 1))
        levels = np.linalg.eigvalsh(hk)
        top = max(top, levels[:, 25].max())
        bottom = min(bottom, levels[:, 26].min())
    return distance, shift, mesh, top, bottom, bottom - top, bound / mesh


if __name__ == "__main__":
    path = Path(__file__).resolve().parents[1] / "data/angular/ids_bands.csv"
    cases = [(0.99, 0.0), (0.98, 0.0), (0.97, 0.0), (0.97, 0.25)]
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as fp:
        writer = csv.writer(fp, lineterminator="\n")
        writer.writerow("d,shift_y,mesh,top26,bottom27,indirect,edge_bound".split(","))
        for d, y in cases:
            for n in (48, 96, 192):
                row = edges(d, y, n)
                writer.writerow([*row[:3], *(f"{v:.10f}" for v in row[3:])])
