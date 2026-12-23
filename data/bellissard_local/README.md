# From Bellissard's gap labeling to atomistic quasiperiodic bilayers

Run the commands below from the [repository root](../../). The numerical inputs,
scripts and checks cover all six figures and both numerical tables in the
CML and arXiv versions. The third table summarizes theoretical criteria.
The geometries are deterministic. The sparse eigensolver uses a fixed seed.

## Replot from archived data

Use Python with NumPy and Matplotlib for the Harper calculation, registry
curves and plateau analysis. The butterfly plot, size checks and spatial
plot also use SciPy.

```sh
mkdir -p figures
python3 analysis/bellissard_response.py
python3 analysis/bellissard_butterfly.py --plot-only
python3 analysis/bellissard_size_counts.py | diff -u data/bellissard_local/plateau_sizes.csv -
python3 analysis/bellissard_spatial_plot.py
python3 analysis/bellissard_slide_plot.py
```

The first command after directory creation regenerates three figures and
refreshes [pump.csv](pump.csv), [plateaus.csv](plateaus.csv) and [rim.csv](rim.csv).
The second reconstructs the bilayer butterfly, its state counts and the
uncoupled reference without diagonalizing any new bilayer matrices. It
refreshes the derived files in [bellissard_butterfly](../bellissard_butterfly/).
The first two scripts write plots to `figures/`. The third checks the
30-degree size series against the archived table. It needs SciPy 1.18.1.
The fourth produces the spatial comparison in `figures/`.
The fifth checks the sliding data and draws the transport figure.
Use a disposable checkout if you want to compare to the unmodified archive. Keep Python assertions enabled.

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
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 analysis/bellissard_size_counts.py --recompute > data/bellissard_local/plateau_sizes.csv
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 analysis/bellissard_spatial.py --out data/bellissard_local/spatial
python3 analysis/bellissard_spatial_plot.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 analysis/bellissard_slide.py --workers 4
python3 analysis/bellissard_slide_plot.py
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

## Spatial weights in the two windows

**CML Fig. 4.4, arXiv Fig. 5, Section 4.7 and the abstract.**
[The plotting and validation script](../../analysis/bellissard_spatial_plot.py)
reads the compact [spatial data](spatial/) and the inertia counts. It needs no
eigenvector files. To check a fresh calculation without replacing the archive,
run from the repository root with the archived [plateau_sizes.csv](plateau_sizes.csv).

```sh
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 analysis/bellissard_spatial.py --workers 4 --out tmp/spatial
python3 analysis/bellissard_spatial_plot.py --data tmp/spatial
```

[The solver](../../analysis/bellissard_spatial.py) uses the geometry and
thresholds from [graphene_inertia.py](../../analysis/graphene_inertia.py)
with the same 2.05a cutoff. It assembles the sparse matrix from all unordered
site pairs within the cutoff. The inertia table supplies the seven nonempty
cases and their expected counts, not the eigenvalues or vectors. The 180
levels include 96 at R/a = 150. The other radii check the size dependence.
Use Python 3.12.13, NumPy 2.4.6 and SciPy 1.18.0 on x86-64 Linux for the
original sparse calculation. The archive checks and plots also ran on
Python 3.14.6 with NumPy 2.4.6, SciPy 1.18.1 and Matplotlib 3.10.9.

The shift is the midpoint of the full window at each separation. The
number k of requested eigenpairs per case is specified in `PAIRS`. The real
symmetric Lanczos solver uses ncv = max(2k + 8, 75), tolerance 2e-13 and
a standard normal starting vector from NumPy default_rng(625). The largest
residual in the archived run was below 2e-14. The script rejects a
wrong count, a maximum residual above 1e-10 or a Frobenius orthogonality
error above 1e-10. Compare subspace averages and bounds at the precision
reported in the paper. Nearly degenerate vectors can rotate between runs.

- **(a–d)** [density.npz](spatial/density.npz) contains mean probabilities
  summed over sites in both layers per square bin of side 2a. Rows are y,
  columns x, both increasing from −150a to 150a. Each array sums to one.
  Keys encode 100d/a and 1000 times the lower energy endpoint. Use
  `d99_2860`, `d97_3210`, `d97_3201` and the level-weighted average
  (2 × `d97_3200` + `d97_3205`)/3. The displayed color scale starts at
  1e-8. These bins are only for display. Ring tests use exact site radii.
- **(e)** [windows.csv](spatial/windows.csv) gives radii and separations in
  units of a, half-open energy groups [lo, hi), their multiplicities,
  extreme energies, mean radius and coupling norm. Energies and coupling
  norms are in nearest-neighbor hopping units. The groups partition the
  observed clusters, not putative bulk bands. For each width w in 2, 5, 10
  and 20, `fraction` is the fraction of all sites with radius greater than
  R − wa. The other fields are the smallest eigenvalue, normalized trace
  and largest eigenvalue of the ring projector restricted to the given
  group. Combine the two means for (d) with weights 12/18 and 6/18.
  At R/a = 150 the 10a ring holds 14016 of 108806 sites. Compare mean10
  and min10 for (a,b), max20 for (c) and mean10 versus mean20 for (d).
- **(f)** [cluster.csv](spatial/cluster.csv) selects all six states in
  [3.2049, 3.2050) at d/a = 0.97 for each of the three radii. Its mean_r
  is the mean in-plane radius, not the magnitude of the mean position.
  In both tables exterior_norm is the largest singular value of the
  hopping block to the added sites multiplied by the orthonormal window
  basis. The states are extended by zero to R + 3a. No second eigensolve
  on the enlarged disk is involved. At R/a = 75, 100, 150 the cluster
  gives 1.2e-3, 1.2e-6 and 9.5e-11 to two significant digits.

## Commensurate sliding pump

**CML Fig. 6.1, arXiv Fig. 6 and Section 6.** The [solver](../../analysis/bellissard_slide.py)
generates all geometry, hopping and quadrature inputs internally. The last
two commands used Python 3.13.5 and NumPy 2.4.2 for the calculation and
Python 3.14 with NumPy 2.4.6 and Matplotlib 3.10.9 for the
[plot and checks](../../analysis/bellissard_slide_plot.py). Use `--part gap`
or `--part pump` to repeat just the adaptive bound or the transport analysis.
Use `--out tmp/slide` to keep the archived numbers unchanged. Worker count
affects throughput only. Compare at the precision given in the paper.

Lengths are in nearest-neighbor distances and energies in nearest-neighbor
hoppings. The unit cell contains seven honeycomb primitive cells per layer.
The bottom and top layers are numbered 0 and 1 in the files. Indices
`current` (row) and `slide` (column) start at zero. The cell vectors are
rows in the code, columns in the paper. All runs start with a common A site
unless both components of the upper displacement are specified.

- [Band edges](slide/edges.csv) give ranges of bands 23 and 24 at every
  displacement for meshes 24² × 48 and 48² × 96, the direct separation and
  the mean upper-layer occupation. The periodic endpoint in (a) repeats s=0.
- [Adaptive cover](slide/cover.csv) groups accepted boxes by reciprocal
  and slide subdivisions. The center margin about 2.34 is reduced by the
  absolute row bound and 1e-8. Box volumes sum to one. The solver checks
  the eigensystem residual and orthogonality at each center. This is a
  floating-point calculation, not directed interval arithmetic.
- [Controls](slide/controls.csv) give the band extrema and minimum direct
  separation on 96² meshes at the displaced registry and at the two
  weaker-coupling registries for rank 26. Negative bottom minus top
  demonstrates overlap even without a mesh bound.
- [Tensors](slide/tensor.csv) give averages of signed plaquette sums and
  Wilson windings for transverse fractions 0, 1/6, 1/3, 1/2 and 0.72. Each
  must agree to 1e-9 with the same integer. The diagnostics include minimum
  singular value, largest absolute flux and phase increment (radians) and
  maximum entrywise projector mismatch after endpoint sewing. The [loops](slide/loops.csv)
  give unwrapped phase changes in turns for transverse fraction zero in (b).
- [Electronic charge](slide/charge.csv) in (c,d) averages the unwrapped
  increments over all transverse strings. The rigid term integrates the
  moving population by trapezoidal quadrature. The [filled control](slide/filled.csv)
  checks the embedding phase with every site occupied. These are signed
  charges in units of positive e, without an ionic current.

The plot script checks both tensors against the integer layer-translation
identity. The centered filling is 23/28 − 1/2 = 9/28. Substitution of
cos θ = 11/14 and sin θ = 5√3/14 gives 14n + 11m + 5k = 18 in the article's
gap-label convention. No continuation of the pump to arbitrary offsets
or incommensurate angles is assumed.
