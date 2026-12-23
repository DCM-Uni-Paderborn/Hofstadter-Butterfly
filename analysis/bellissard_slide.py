"""Sliding the commensurate spinless bilayer. Lengths in a, energies in t_nn."""
import argparse
import csv
from concurrent.futures import ProcessPoolExecutor
from itertools import product
from pathlib import Path

import numpy as np

OUT = Path(__file__).resolve().parents[1] / "data/bellissard_local/slide"
A = np.array([[np.sqrt(3), 0.0], [np.sqrt(3) / 2, 1.5]])
ROT = np.array([[11, 5 * np.sqrt(3)], [-5 * np.sqrt(3), 11]]) / 14
PRIM = np.array([A, A @ ROT])
M = np.array([[[-1, -3], [3, 2]], [[1, -2], [2, 3]]])
CELL = M[0].T @ A
assert np.allclose(CELL, M[1].T @ PRIM[1])
INV = np.linalg.inv(CELL)
MONO = np.array([i * A[0] + [0.0, b] for i, b in product(range(7), range(2))])
POS = np.round(np.vstack((MONO, MONO @ ROT)) @ INV, 13) % 1
LAYER = np.repeat([0, 1], 14)
XI, D, RANK, CUT = .03, .92, 23, 2.05
TAU = 2 * np.pi
EF = 2.34
CORNERS = np.array(list(product([-1, 1], repeat=2)))


def save(path, header, rows):
    with path.open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(rows)


def grid(n):
    return np.indices((n, n)).reshape(2, -1).T / n


class Slide:
    """Fixed site labels, with centers allowed to leave the reference cell."""

    def __init__(self, layer=1, axis=0, sign=1, offset=0, d=D):
        self.layer = layer
        self.start = POS + LAYER[:, None] * (offset * PRIM[1, 1] @ INV)
        self.step = (LAYER == layer)[:, None] * (sign * PRIM[layer, axis] @ INV)
        # Keep a bond if it ever reaches CUT. The perpendicular cell height
        # exceeds 3.96, so the omitted translations cannot enter the cutoff.
        tr = np.array(list(product(range(-3, 4), repeat=2)))
        delta = tr[:, None, None] + self.start[None, None, :] - self.start[None, :, None]
        vel = self.step[None, :, :] - self.step[:, None, :]
        x, v = delta @ CELL, vel @ CELL
        t = -np.sum(x * v, axis=-1) / np.maximum(1., (v * v).sum(axis=-1))
        z = d * (LAYER[:, None] - LAYER[None, :])
        r = np.hypot(np.linalg.norm(x + np.clip(t, 0, 1)[..., None] * v, axis=-1), z)
        mask = (r > 0) & (r <= CUT)
        take = mask.any(axis=(1, 2))
        self.tr = tr[take]
        self.index = np.where(mask[take])
        _, i, j = self.index
        self.delta, self.vel = delta[mask], vel[i, j]
        self.dz = z[i, j]

    def distance(self, delta):
        return np.hypot(np.linalg.norm(delta @ CELL, axis=-1), self.dz)

    def blocks(self, s):
        r = self.distance(self.delta + s * self.vel)
        h = np.zeros((len(self.tr), 28, 28))
        h[self.index] = np.exp((1 - r) / XI)
        assert np.allclose(h, h[::-1].transpose(0, 2, 1), atol=1e-12, rtol=0)
        return h.reshape(len(h), -1)

    def matrices(self, k, h):
        return (np.exp(1j * TAU * (k @ self.tr.T)) @ h).reshape(*k.shape[:-1], 28, 28)

    def bound(self, s, half, n):
        """Row-sum bound from center to any point of an s,k1,k2 box."""
        delta = self.delta + s * self.vel
        v = self.vel @ CELL
        closest = -np.sum((delta @ CELL) * v, axis=1) / np.maximum(1., (v * v).sum(1))
        low = self.distance(delta + np.clip(closest, -half, half)[:, None] * self.vel)
        high = np.maximum(self.distance(delta - half * self.vel),
                          self.distance(delta + half * self.vel))
        center = np.exp((1 - self.distance(delta)) / XI)
        dh = np.maximum(np.exp((1 - low) / XI) - center, center - np.exp((1 - high) / XI))
        dk = (np.pi / n) * np.abs(delta).sum(axis=1) * center
        return np.bincount(self.index[1], weights=dh + dk, minlength=28).max()


def cover(index):
    """Cover 1/256 of the slide, bisecting only unresolved boxes."""
    slide = Slide()
    record = []
    stack = [((index + .5) / 256, .5 / 256, 16, grid(16) + .5 / 16)]
    while stack:
        s, half, n, k = stack.pop()
        assert n <= 1024, "unresolved box"
        radius = slide.bound(s, half, n) + 1e-8
        h = slide.blocks(s)
        refine = []
        accepted = 0
        margin = np.inf
        for start in range(0, len(k), 256):
            points = k[start:start + 256]
            matrices = slide.matrices(points, h)
            e, u = np.linalg.eigh(matrices)
            assert np.max(np.linalg.norm(matrices @ u - u * e[:, None, :], axis=(1, 2))) < 1e-10
            assert np.max(np.linalg.norm(u.conj().transpose(0, 2, 1) @ u - np.eye(28),
                                         axis=(1, 2))) < 1e-10
            lower = np.minimum(EF - e[:, RANK - 1], e[:, RANK] - EF) - radius
            ok = lower > .01
            accepted += ok.sum()
            if ok.any():
                margin = min(margin, lower[ok].min())
            if not ok.all():
                refine.append(points[~ok])
        if accepted:
            record.append((n, accepted, margin))
        if refine:
            sub = (np.vstack(refine)[:, None, :] + CORNERS / (4 * n)).reshape(-1, 2)
            for sign in (-1, 1):
                stack.append((s + sign * half / 2, half / 2, 2 * n, sub))
    assert sum(count * (1024 // n)**3 for n, count, _ in record) == 256 * 64**3
    return record


def certify(pool, out):
    cases = [row for result in pool.map(cover, range(256)) for row in result]
    totals = []
    for side in sorted(set(n for n, _, _ in cases)):
        count = sum(c for n, c, _ in cases if n == side)
        margin = min(m for n, _, m in cases if n == side)
        totals.append((side, side * 16, count, margin))
    print("Gap cover", totals, flush=True)
    save(out / "cover.csv", "nk ns accepted_boxes minimum_margin", totals)


def band_slice(args):
    m, j = args
    s = j / (2 * m)
    slide = Slide()
    h = slide.blocks(s)
    e, c = np.linalg.eigh(slide.matrices(grid(m), h))
    assert np.all(e[:, RANK - 1] < EF) and np.all(e[:, RANK] > EF)
    population = np.sum(abs(c[:, 14:, :RANK])**2, axis=(1, 2)).mean()
    stats = (m, s, e[:, 22].min(), e[:, 22].max(), e[:, 23].min(), e[:, 23].max(),
             (e[:, 23] - e[:, 22]).min(), population)
    occ = c[..., :RANK].reshape(m, m, 28, RANK)
    pos = slide.start + s * slide.step
    loops = []
    for i in range(2):
        embed = np.exp(-1j * TAU * pos[:, i] / m)
        link, sv = det_link(occ, embed[:, None] * np.roll(occ, -1, axis=i))
        assert sv > .8
        loops.append(link.prod(axis=i))
    return stats, loops


def det_link(x, y):
    raw = x.conj().swapaxes(-1, -2) @ y
    u, sigma, vh = np.linalg.svd(raw)
    # Product of polar eigenvalues avoids determinant underflow.
    phase = np.linalg.eigvals(u @ vh).prod(axis=-1)
    assert np.max(abs(abs(phase) - 1)) < 1e-10
    return phase / abs(phase), sigma.min()


def endpoint(slide, k, occ):
    # End-site i equals start-site p[i] translated by the integer row R[i].
    delta = slide.start[:, None] + slide.step[:, None] - slide.start[None]
    same = np.max(abs(delta - np.rint(delta)), axis=-1) < 1e-9
    same &= LAYER[:, None] == LAYER[None, :]
    assert np.all(same.sum(0) == 1) and np.all(same.sum(1) == 1)
    p = same.argmax(axis=1)
    lattice = np.rint(delta[np.arange(28), p])
    return np.exp(1j * TAU * (k @ lattice.T))[..., None] * occ[..., p, :]


def winding(args):
    layer, j, i, sign, m = args
    slide = Slide(layer, j, sign)
    ns = 2 * m
    transverse = [0., 1/6, 1/3, .5, .72]
    k = np.empty((len(transverse), m, 2))
    k[:, :, i] = np.arange(m) / m
    k[:, :, 1-i] = np.array(transverse)[:, None]

    def occupied(s):
        e, c = np.linalg.eigh(slide.matrices(k, slide.blocks(s)))
        assert np.all(e[:, :, 22] < EF) and np.all(e[:, :, 23] > EF)
        return c[..., :RANK]

    first = occupied(0)
    end = endpoint(slide, k, first)
    independent = occupied(1)

    def projector(x):
        return x @ x.conj().swapaxes(-1, -2)

    closure = np.max(abs(projector(end) - projector(independent)))
    assert closure < 1e-9
    uk, us, sigma = [], [], []
    occ = first
    for t in range(ns):
        pos = slide.start + (t / ns) * slide.step
        right = occupied((t + 1) / ns) if t + 1 < ns else end
        embed = np.exp(-1j * TAU * pos[:, i] / m)
        a, b = det_link(occ, embed[:, None] * np.roll(occ, -1, axis=1))
        c, d = det_link(occ, right)
        uk.append(a)
        us.append(c)
        sigma.append(min(b, d))
        occ = right
    uk, us = np.array(uk), np.array(us)
    flux = -np.angle(uk * np.roll(us, -1, axis=2)
                     * np.roll(uk, -1, axis=0).conj() * us.conj())
    loops = uk.prod(axis=2)
    steps = np.angle(np.roll(loops, -1, axis=0) * loops.conj())
    path = np.vstack((np.zeros(len(transverse)), steps.cumsum(axis=0) / TAU))
    chern = flux.sum(axis=(0, 2)) / TAU
    assert min(sigma) > .5 and abs(flux).max() < np.pi / 2 and abs(steps).max() < np.pi
    assert np.max(abs(chern - chern[0].round())) < 1e-9
    assert np.max(abs(chern - path[-1])) < 1e-9
    summary = (*args, ns, chern.mean(), path[-1].mean(), min(sigma), abs(flux).max(),
               abs(steps).max(), closure)
    return summary, path[:, 0]


def pumps(pool, out):
    meshes = [24, 48]
    bands, loops = zip(*pool.map(band_slice, [(m, j) for m in meshes for j in range(2*m)]))
    save(out / "edges.csv", "nk s min23 max23 min24 max24 direct upper_population", bands)
    charge = []
    for m in meshes:
        e = np.array([b for b in bands if b[0] == m])
        z = np.array([w for b, w in zip(bands, loops) if b[0] == m])
        steps = np.angle(np.roll(z, -1, axis=0) * z.conj())
        assert np.max(abs(steps)) < np.pi / 2
        assert np.max(abs(steps.sum(axis=0) / TAU - np.array([[-5], [3]]))) < 1e-9
        q = steps.mean(axis=-1).cumsum(axis=0) / TAU
        weights = e[:, 7]
        drag = -np.cumsum((weights + np.roll(weights, -1)) / (4*m))
        rigid = drag[:, None] * np.linalg.inv(M[1])[:, 0]
        assert np.max(abs(rigid @ [2, 3])) < 1e-12
        charge.append((m, 0., 0., 0., 0., 0.))
        charge.extend((m, (j+1)/(2*m), *x, *y) for j, (x, y) in enumerate(zip(q, rigid)))
        print("Mesh, common, indirect, direct, upper population", m, e[:, 4].min() - e[:, 3].max(),
              (e[:, 4] - e[:, 3]).min(), e[:, 6].min(), e[:, 7].mean(), flush=True)

    save(out / "charge.csv", "nk s q1 q2 drag1 drag2", charge)

    # A registry outside the four primitive cycles and a weaker-coupling control.
    examples = []
    for d, r, s, offset in [(D, 23, 1/3, 1/3), (.97, 26, 0., 0.), (.97, 26, 1/3, 0.)]:
        slide = Slide(d=d, offset=offset)
        e = np.linalg.eigvalsh(slide.matrices(grid(96), slide.blocks(s)))
        examples.append((d, r, s, offset, e[:, r-1].max(), e[:, r].min(),
                         (e[:, r] - e[:, r-1]).min()))
    save(out / "controls.csv", "d rank s1 s2 top bottom direct", examples)

    results = list(pool.map(winding, product(range(2), range(2), range(2), [1, -1], meshes)))
    save(out / "tensor.csv", "layer slide current sign nk ns chern winding min_sv max_flux "
         "max_wilson_step closure", [r for r, _ in results])
    tensor = np.zeros((2, 2, 2))
    paths = {}
    for row, path in results:
        layer, j, i, sign, m, ns, chern = row[:7]
        if sign == 1 and m == meshes[0]:
            tensor[layer, i, j] = round(chern)
        assert abs(sign * chern - tensor[layer, i, j]) < 1e-9
        if layer == 1 and j == 0 and m == meshes[-1]:
            paths[i, sign] = path

    assert np.array_equal((tensor @ M).sum(0), -RANK * np.eye(2))
    print("Layer tensors", tensor, flush=True)
    s = np.arange(ns + 1) / ns
    save(out / "loops.csv", "s forward1 reverse1 forward2 reverse2",
         zip(s, paths[0, 1], paths[0, -1], paths[1, 1], paths[1, -1]))
    # With all states filled the ordered atomic frame is already orthonormal.
    # Measure its Wilson winding as a control for the intracell phase.
    full = []
    for layer, j in product(range(2), repeat=2):
        slide = Slide(layer, j)
        pos = slide.start + s[:, None, None] * slide.step
        z = np.exp(-1j * TAU * pos).prod(axis=1)
        w = np.angle(z[1:] * z[:-1].conj()).sum(axis=0) / TAU
        assert np.allclose(w, -14 * np.linalg.inv(M[layer])[:, j])
        full.append((layer, j, *w))
    save(out / "filled.csv", "layer slide winding1 winding2", full)



def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--out", type=Path, default=OUT)
    parser.add_argument("--part", choices=["all", "gap", "pump"], default="all")
    args = parser.parse_args()
    args.out.mkdir(exist_ok=True, parents=True)
    with ProcessPoolExecutor(args.workers) as pool:
        if args.part != "pump":
            certify(pool, args.out)
        if args.part != "gap":
            pumps(pool, args.out)


if __name__ == "__main__":
    main()
