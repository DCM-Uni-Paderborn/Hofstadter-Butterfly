# From Bellissard's gap labeling to atomistic quasiperiodic bilayers

Run the commands below from the [repository root](../../). The numerical inputs,
scripts and checks cover all four figures and both numerical tables in the
CML and arXiv versions. The third table summarizes theoretical criteria.
There is no random sampling.

## Replot from archived data

Use Python with NumPy and Matplotlib for the Harper calculation, registry
curves and plateau analysis. The butterfly plot also uses SciPy.

```sh
mkdir -p figures
python3 analysis/bellissard_response.py
python3 analysis/bellissard_butterfly.py --plot-only
python3 analysis/bellissard_size_counts.py | diff -u data/bellissard_local/plateau_sizes.csv -
```

The first command after directory creation regenerates three figures and
refreshes [pump.csv](pump.csv), [plateaus.csv](plateaus.csv) and [rim.csv](rim.csv).
The second reconstructs the bilayer butterfly, its state counts and the
uncoupled reference without diagonalizing any new bilayer matrices. It
refreshes the derived files in [bellissard_butterfly](../bellissard_butterfly/).
The first two scripts write plots to `figures/`. The third checks the
30-degree size series against the archived table. It needs SciPy 1.18.1.
Use a disposable checkout if
you want to compare to the unmodified archive. Keep Python assertions enabled.

## Reproduction from geometry

For an independent calculation, copy the [analysis](../../analysis/) directory
into a new empty directory and run the following there. When eigenvalue files
are present the solvers reuse them. The local-weight solver always recomputes
the selected windows. The full sequence requires hundreds of dense
diagonalizations. Use a compute node for this step.

```sh
mkdir -p figures
python3 analysis/reproduce_tb.py
python3 analysis/bellissard_model_moments.py
python3 analysis/bellissard_butterfly.py --calculate-only
python3 analysis/bellissard_robustness.py
python3 analysis/bellissard_butterfly.py --plot-only
python3 analysis/bellissard_local.py
python3 analysis/bellissard_response.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 analysis/bellissard_size_counts.py --recompute
```

The new window and angular calculations used Python 3.12.4, NumPy 2.1.3 and
SciPy 1.16.0. The Harper and plotting calculations used Python 3.14.6,
NumPy 2.4.6 and Matplotlib 3.10.9. For the original butterfly figure layout
use Matplotlib 3.11.2 (Python 3.12, NumPy 2.5.3 and SciPy 1.18.1). Replotting
with 3.10.9 changes the layout slightly, not the numerical values.
Compare numerical results rather than
PDF bytes or individual eigenvectors within degenerate multiplets.

## Figure and table guide

**Harper pump (CML Fig. 3.1, arXiv Fig. 1).**
[The response script](../../analysis/bellissard_response.py) generates the
matrices at V/t = 2. Panel (a) uses reduced fractions with denominator 3 to
45. At E/t = −1 the pump calculation fills p bands at p/q = 2/5, 3/8, 5/13
and 8/21. Both orientations on meshes with M = 16, 32 and 64 points per
direction give the 24 rows in [pump.csv](pump.csv). The sampled gap margin
must exceed 3π/M. The last columns give the minimum overlap singular value,
maximum absolute plaquette phase in radians, first Chern estimate, Wilson
winding and maximum spectral discrepancy between orientations. The integer
tests have a tolerance of 10⁻¹⁰.

**Registry average (CML Fig. 4.1, arXiv Fig. 2).**
The model uses open honeycomb disks with one spinless orbital per site and
a shared site at the origin. Lengths are in nearest-neighbor spacings and
energies in nearest-neighbor intralayer hopping units. The decay length is
0.03. The three 41-angle spectra at this decay length in
[tb_reproduction](../tb_reproduction/) yield the 123 direct checks in
[the moment table](../bellissard_model_moments.csv). The refined spectra
below supply the two curves at d/a = 0.99 and 0.97. In each
`R*_registry.npz`, `angles` and `theta_star` are in degrees. The columns of
`moment` correspond to d/a = 0.99 and 0.97. Divide the second by the analytic
value `bulk(0.97)` to reproduce the peak near arccos(11/14). This fine angular scan
truncates lateral separations at 2a.

**Bilayer spectra (CML Fig. 4.2, arXiv Fig. 3).**
[The butterfly script](../../analysis/bellissard_butterfly.py) uses the
two `R25_d*_xi0.03_n241.npz` series in
[bellissard_butterfly](../bellissard_butterfly/) from 0 to 60 degrees in steps
of 0.25 degrees. Stored angles are in radians. The Gaussian width is 0.02.
The uncoupled reference uses the monolayer spectrum in
[R25_controls.npz](../bellissard_robustness/R25_controls.npz).

**Size and width controls (CML Table 4.1, arXiv Table 1).**
[The robustness script](../../analysis/bellissard_robustness.py) computes
monolayer and bilayer spectra at radii 20, 25 and 30 and bilayer angles
0, 15 and 30 degrees. For each radius pair take column maxima over the six
configurations in [size_comparisons.csv](../bellissard_robustness/size_comparisons.csv).
Use the 30-degree rows of [coupling_comparisons.csv](../bellissard_robustness/coupling_comparisons.csv)
for the distances from the uncoupled references.

**Plateaus and spatial weights (CML Fig. 4.3, arXiv Fig. 4).**
[plateaus.csv](plateaus.csv) gives counts and adjacent eigenvalues at
30 degrees for [2.860, 2.893] at d/a = 0.99 and [3.198, 3.324] at 0.97.
Count each monolayer level twice for the uncoupled disk.
[The local solver](../../analysis/bellissard_local.py) generates the six
`R*_d*.npz` files. They contain `energy` in (2.70, 3.02] at 0.99 and
(3.0, 3.5] at 0.97, `sites` in planar coordinates, squared amplitudes
`weights[site, state]` and checks on energies, residuals and orthogonality.
At 0.97 the maps average all states within [3.098, 3.198] and [3.324, 3.424].
[rim.csv](rim.csv) compares their summed weight at radii above R−2 to the
fraction of sites in that annulus. The 0.99 windows independently check the
levels on either side of the first plateau.

## Fixed windows at 30 degrees

**CML Table 4.2, arXiv Table 2 and the abstract.**
[The size script](../../analysis/bellissard_size_counts.py) produces
[plateau_sizes.csv](plateau_sizes.csv). R and d are in units of a and the
energies in units of the nearest-neighbor hopping. At d/a = 0.99 use
[2.860, 2.893). At 0.97 use [3.20, 3.32), a subinterval of the wider
small-disk plateau in the figure. Subtract the counts strictly below the
two endpoints (upper minus lower) and divide by the total number of sites
in both layers for the per-site result. The finite counts are not centered.
At R/a = 150 the two fractions are 24/108806 and 72/108806, respectively.

The default check uses the complete 30-degree spectra in the
[R20, R25 and R30 controls](../bellissard_robustness/) and only the ten
30-degree rows of [ids_counts.csv](../angular/ids_counts.csv) at R/a = 25,
50, 75, 100 and 150. It also recomputes all three thresholds for each small
disk in both strip orderings. At radius 25 all three sources must agree.

To rebuild the table without the angular archive, retain the three control
files and run the following from the root with SciPy 1.18.1.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 analysis/bellissard_size_counts.py --recompute | diff -u data/bellissard_local/plateau_sizes.csv -
```

[The inertia solver](../../analysis/graphene_inertia.py) constructs open disks
with one orbital per site, decay length 0.03a and a three-dimensional cutoff
of 2.05a. It counts negative eigenvalues of each shifted matrix by block
factorization in x and y strips of widths 2.05a and 2.31a, respectively.
The original counts agree in both orderings (Linux x86-64, Python 3.13.5,
NumPy 2.5.5, SciPy 1.18.1). The archived-data check also runs with Python
3.14.6, NumPy 2.4.6 and SciPy 1.18.1. No random seed is needed.
