"""Recompute window-integrated site weights and resolve a registry peak."""
from pathlib import Path
import numpy as np
import scipy
from scipy.linalg import eigh
from scipy.spatial import cKDTree
from scipy.spatial.distance import cdist

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "data/bellissard_local"
OUT.mkdir(exist_ok=True)
XI = 0.03
print("NumPy", np.__version__, "SciPy", scipy.__version__, flush=True)


def rotate(x, angle):
    t = np.deg2rad(angle)
    return x @ np.array([[np.cos(t), np.sin(t)], [-np.sin(t), np.cos(t)]])


for radius in (20, 25, 30):
    with np.load(ROOT / f"data/bellissard_robustness/R{radius}_controls.npz") as f:
        x = f["sites"]
        assert f["a"] == 1 and f["xi"] == XI and f["angles_degrees"][2] == 30
        assert np.allclose(f["distances"], [0.99, 0.97])
        archived = f["eigenvalues"][:, 2]
    n = len(x)
    y = rotate(x, 30)
    intra = np.exp((1 - cdist(x, x)) / XI)
    np.fill_diagonal(intra, 0)
    for i, d in enumerate((0.99, 0.97)):
        inter = np.exp((1 - np.hypot(cdist(x, y), d)) / XI)
        h = np.block([[intra, inter], [inter.T, intra]])
        low, high = [(2.70, 3.02), (3.0, 3.5)][i]
        e, v = eigh(h, subset_by_value=(low, high), driver="evr")
        ref = archived[i]
        ref = ref[(ref > low) & (ref <= high)]
        err = np.max(abs(e - ref))
        residual = np.max(np.linalg.norm(h @ v - v * e, axis=0))
        ortho = np.max(abs(v.T @ v - np.eye(len(e))))
        assert max(err, residual, ortho) < 1e-9
        np.savez_compressed(OUT / f"R{radius}_d{d}.npz", energy=e,
                            weights=v**2, sites=np.vstack([x, y]),
                            residual=residual, error=err, orthogonality=ortho)
        print(radius, d, len(e), err, residual, ortho, flush=True)

    # Contributions beyond a lateral distance of 2a are bounded per site by
    # N exp(2(1-sqrt(4+d^2))/xi). No cutoff enters the eigensolver.
    theta_star = np.rad2deg(np.arccos(11/14))
    angles = np.unique(np.r_[np.linspace(37, 39.5, 101), theta_star])
    tree = cKDTree(x)
    scan = []
    for angle in angles:
        dist = tree.sparse_distance_matrix(cKDTree(rotate(x, angle)), 2.0,
                                           output_type="coo_matrix").data
        scan.append([np.sum(np.exp(2*(1 - np.hypot(dist, d)) / XI)) / n
                     for d in (0.99, 0.97)])
    np.savez_compressed(OUT / f"R{radius}_registry.npz", angles=angles,
                        theta_star=theta_star, moment=np.array(scan))
    print("Registry maximum", radius, angles[np.argmax(np.array(scan)[:, 1])], flush=True)
