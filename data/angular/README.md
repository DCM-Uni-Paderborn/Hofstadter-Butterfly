# Angular spectral reconstruction in twisted graphene

Run from the repository root in a fresh checkout. Tested with Python 3.14.6,
NumPy 2.4.6, SciPy 1.18.1 and Matplotlib 3.10.9. The angular
permutations use a fixed seed. No external download or new electronic-structure
calculation is needed.

```sh
python3 analysis/graphene_inputs.py
python3 analysis/check_model.py
python3 analysis/make_figures.py
python3 analysis/graphene_distances.py
python3 analysis/graphene_figures.py
python3 analysis/graphene_rotation.py
python3 analysis/graphene_ids.py
python3 analysis/graphene_labels.py
python3 analysis/graphene_sheet.py
python3 analysis/graphene_check.py
```

The check compares the numerical results with the published precision. To
compare all unrounded reference tables on the same platform, use
`git diff -- data/angular`. Small floating-point changes and differences in
PDF metadata or fonts are not changes in the underlying observables.

## Figure and table sources

The PDFs in `figures/` have the same names as in the article and supplement.
The table references below link to the numerical data before rounding.

| Result | Script in `analysis/` | Figure or numerical source |
|---|---|---|
| Figs. 1, S1 · Geometry and atom counts | make_figures.py | graphene_geometry.pdf, graphene_geometry_counts.pdf, [counts](../geometry_counts.csv) |
| Figs. 2, S8 · Layer spectra and energy ranks | graphene_figures.py | graphene_maps.pdf, graphene_ranks.pdf |
| Fig. 3 · Spectral distances | graphene_distances.py and graphene_figures.py | graphene_angles.pdf, [disk distances](model.csv) |
| Figs. 4, S2 · Rotation increments | graphene_rotation.py | graphene_rotation.pdf, graphene_rotation_checks.pdf |
| Figs. 5, S6 · Model spectra and hopping range | make_figures.py | graphene_tb_main.pdf, graphene_tb_range.pdf |
| Figs. 6, S12, S13 · Filling curves and matched sheets | graphene_sheet.py | graphene_fillings.pdf, graphene_shifts.pdf, graphene_sheet_survey.pdf |
| Figs. S3, S4 · Cell size and basis | graphene_figures.py | graphene_survey.pdf, graphene_basis.pdf |
| Fig. S5 · Monolayer spectra | graphene_figures.py calls plot_dft_references.py | graphene_mono.pdf |
| Fig. S7 · Cumulative distributions | graphene_figures.py | graphene_counts.pdf |
| Fig. S9 · State counts near a commensurate rotation | graphene_ids.py | graphene_ids.pdf |
| Fig. S10 · Opposite angular offsets | graphene_figures.py calls graphene_levels.py | graphene_offsets.pdf |
| Fig. S11 · Ranks of candidate labels | graphene_labels.py | graphene_label_scores.pdf |
| Tables S1, S2 · Series and sensitivity | graphene_distances.py | [distances](distances.csv), [coverage](coverage.csv), [angles](angles.csv) |
| Table S3 · Distance ratios | graphene_rotation.py | [rotation](rotation.csv), [controls](rotation_controls.csv) |
| Table S4 · Disk counts | graphene_ids.py | [counts](ids_counts.csv) |
| Table S5 · Translations | graphene_labels.py | [shift controls](label_controls.csv) |
| Table S6 · Monolayer correction | graphene_sheet.py | [matched comparisons](sheet_comparison.csv) |

For Figs. 1 and S1, `make_figures.py` selects the 51 angles of
`SZV/IL_25_z2-15` from [the inventory](../dft_audit/calculations.csv).
It verifies each coordinate file in [the input archive](../dft_audit/inputs.npz)
against its SHA-256 digest and uses the 45° structure for Fig. 1(a).
For calculations, extract the [angle-specific CP2K inputs](#atomistic-data)
to retain the original restart and convergence settings. The five
disk series are in ../tb_reproduction. The isolated disk spectrum in
../bellissard_robustness/R25_controls.npz is checked for identical sites.
See the [main guide](../../README.md) for the all-pairs Hamiltonian and
the [model guide](../bellissard_local/README.md) for regenerating the control.
The model uses all 3020 eigenvalues and units of nearest-neighbor hopping.

## Unbroadened spectra and paired counts

The graphene_figures.py command above also runs graphene_levels.py.
The inputs for Figs. 2(d,e) and S8 are the individual eigenvalues of both
spins in the three 50 by 50 SZV series. [dft_levels.csv](dft_levels.csv)
gives the 145 accepted columns and marks the 43 common angles per series.
Count levels at most u using the printed energies relative to the common
spin Fermi level (27.211384 eV per hartree). The ceiling is the smaller
spin maximum. A window (a,b] contains N(b) minus N(a) levels. Neither
occupations, projections nor Gaussian broadening enter. For Figs. 2(d,e)
take the count in (−50,50] meV and maximum consecutive spacing with both
energies in (−4,0] eV. The 25, 50 and 100 meV half-width controls and the
angle-by-angle comparisons are asserted by the script. For S8 use the
one-based rank ceil(2 B p) at 700 bin centers from 0.43 to 0.50 with
B = 4 C + H. Remove the median at each rank over the matched orientations.
Columns 13 and 14 retain the direct count curves.

For Fig. S10 the input [ids_fine.csv](ids_fine.csv) has one row per radius
and angle. The five N columns give raw counts below E/t = 2.900, 2.975,
3.000, 3.025 and 3.100. The paired test uses 3.000 and the inner window
uses N3025 minus N2975. The outer thresholds bound the inner counts.
The grid has 27 angles per radius plus a pair including 38.25 degrees
for R/a = 100 and 150. [ids_cross.csv](ids_cross.csv) contains the
independent y-strip checks at offsets ±0.015 and ±0.035 degrees.
Recompute the two tables with single-threaded BLAS as below using

```sh
python3 analysis/graphene_inertia.py --fine --workers 4
python3 analysis/graphene_inertia.py --fine --axis 1 --workers 4
python3 analysis/graphene_figures.py
```

## Counts relative to neutrality

Run `python3 analysis/graphene_labels.py` from the root for Fig. S11 and Table S5.
Add `--atlas` to plot all 16 series in `figures/graphene_spacing_atlas.pdf`.
This step uses only the calculations table and the spin lists in
[the electronic structure archive](../dft_audit/). No orbital weights or
occupation factors enter the count.

- [neutral_counts.csv](neutral_counts.csv) gives the carbon and neutral
  electron counts, numbers of levels up to −4 and 0 eV relative to each
  Fermi energy and the upper count through the lower of the two spin
  cutoffs. The centered value after level j is (j − neutral)/(2 × carbon).
  The 793 spectra give 11,310,425 consecutive spacings, including zeros.
- [label_scores.csv](label_scores.csv) gives the mean rank and median peak
  spacing in each strip. The control column takes the median over the 40
  translations at each angle before taking the median over angles. The three
  widths use 2b, 2 and 4b spacings with b the nearest integer to carbon/1000.
  Fig. S11
  (`graphene_label_scores.pdf`) uses the primary width for all 17 eligible
  curves and 16 series.
- [label_controls.csv](label_controls.csv) repeats the curve selection
  at every shift in units of 0.001. The score is the largest minimum
  across the two sizes at 3.00 Å (`size_300`), across the three series
  at 2.20 Å (`joint`) or across the members of the best of six size or
  basis pairs (`any_pair`). The `single` column maximizes over all individual
  series and curves.
- [label_reordered.csv](label_reordered.csv) ranks the targets against
  other angles on the same curve instead of translations. The two counts
  give how often individual permutations or permutations of 3° blocks
  match or exceed the observed score. The 999 draws of each type use the
  same order across series (NumPy PCG64, seed 42). These are sensitivity
  checks, not independent samples of a gap probability.

## Matched monolayers

Run `python3 analysis/graphene_sheet.py` for Figs. 6, S12 and S13 and Table S6.

- Fig. 6 (`graphene_fillings.pdf`) combines both SZV spacing maps at 3.00 Å
  with the three filling assignments at 2.20 Å. The maps use all available
  angles at each size. The ranks use the 454 matched curve–angle pairs.
- Fig. S12 (`graphene_shifts.pdf`) compares translations at fixed curve
  (1, −1, −1) over 27 angles at 3.00 Å with a new selection at each shift
  over all 17 curves at 2.20 Å. Panel (a) uses the original whole-cell
  selection, panel (b) the matched subset as in Fig. 6(c–e).
- Fig. S13 (`graphene_sheet_survey.pdf`) shows the reference counts and
  the change in mean rank for the full series of separations.

The comparison uses all 16 series, not the nine DOS curves in Fig. S5.
For each series [matched_sheets.csv](matched_sheets.csv) identifies the
bilayer source and angle index, carbon count, orbitals per spin, SCF steps, total
and Fermi energies and SHA-256 digests of the two atom-list PDOS files.
Each array in [matched_sheets.npz](../dft_audit/matched_sheets.npz) is
indexed by spin (alpha, beta), orbital and field (eigenvalue in hartree,
occupation). The key gives basis, in-plane size and parent separation,
e.g. `SZV_50_2.20`. Both spins have the same Fermi level.
`SZV_25_2.15_outer` applies only at index 33 (49.8°), the one accepted
bilayer with an outer SCF cycle. All other angles use the index 0 reference
of the same series. Within each series all input variants have identical
lower coordinates, cell and electronic settings apart from initial guesses,
iteration limits and the outer cycle.

- [sheet_series.csv](sheet_series.csv) compares the original filling
  (`cell`), area rescaling alone (`area`) and subtraction followed by
  rescaling (`sheet`). Each spectrum uses its own Fermi reference.
  Evaluate the monolayer excess count at each bilayer spacing midpoint
  by linear interpolation on a 0.25 meV grid. The Gaussian standard
  deviation is 0.10 eV. Neither occupations nor projections enter. The code also
  evaluates the Gaussian sum directly at the midpoints for all 3690 strips
  of (−3, 3, 1) at 2.20 Å and checks that all maxima agree.
- [sheet_comparison.csv](sheet_comparison.csv) repeats the best common
  rank and translation count for each group above. The primary strip
  keeps b spacings on either side in order of assigned filling.
  Alternatives use a fixed full width b/carbon (`fixed`), one or 2b
  spacings on either side (`two`, `double`), smoothing widths 0, 0.05 or
  0.20 eV (`sharp`, `narrow`, `wide`) or add −0.10 or +0.10 eV to the
  argument of the monolayer count (`minus`, `plus`). Each curve needs
  at least 19 angles valid for all 16 series and all 41 shifts.
  The primary assignments share 454 of the 462 original curve–angle
  combinations. The `curve_angles` column gives the support of each test.
  The ranks in Fig. S13(b) use the matched support on both sides.
- [sheet_order.csv](sheet_order.csv) compares the three assignments under
  the angular permutations and block permutations described above.

### Repeating the isolated-sheet calculations

Run `python3 analysis/graphene_sheet_inputs.py --extract inputs` in a fresh
checkout. This reads the 16 verified 30° inputs and the 49.8° variant from
[inputs.npz](../dft_audit/inputs.npz) and preserves the CP2K input and
cell files byte for byte. Only the atom count and list change. The first
1250 or 5000 atoms are the entire lower sheet. The script keeps their
original coordinate records and removes the upper carbon and hydrogen
atoms. No relaxation or extra vacuum is applied.

In each new directory run `cp2k.psmp -i input_proj_dos.inp -o sheet.out`
under MPI with CP2K 2023.1. Use 32 ranks and one thread for 25 SZV and
64 ranks with two threads each for 25 DZVP and 50 SZV. Use single-threaded
BLAS and no initial restart files. The 50 SZV and outer-cycle inputs
request a restart, so CP2K falls back to atomic densities. File checksums
(SHA-256) for these runs are

```text
686dd72e7601ee41d4a173e4c7c3946f1e750f03095090f44d3821c180a81a61  BASIS_MOLOPT
5b76a7b1653c41c67a38cc466c275cef47c9f3263e116bd08b38f838e475e545  GTH_POTENTIALS
1f5041914fb3a7fa6c97602d82da6cb9129c1c1dba675db23522de9c2837dafd  dftd3.dat
```

After all 17 runs, `python3 analysis/graphene_sheet_inputs.py --collect inputs`
checks inputs, convergence, electron counts, state lists against the
carbon-kind outputs and normalization of the projections. This command
replaces the matched archive and inventory in the checkout. Rerun
`python3 analysis/graphene_sheet.py` to compare with the stored tables.

## State counting near a commensurate rotation

Run `python3 analysis/graphene_ids.py` from the root to check the archived
values and draw `figures/graphene_ids.pdf`. Units are the intralayer
nearest-neighbor spacing a and hopping t. The decay length is 0.03a.
The centered count is the fraction below a threshold minus 1/2, not the
change from an isolated disk or a projected DFT weight.

- Fig. S9(a) uses `../bellissard_butterfly/DOS_IDS_d0.97.npz` (0.02t Gaussian).
  Panels (b,c) use sorted eigenvalues in `R25_d0.97_xi0.03_n241.npz` in the
  same directory. Plot rank j divided by 3020 minus 1/2 for spacings of at
  least 0.04t with midpoint in [2.4,4]t. The spacing at 38.25 degrees follows
  level 2809. The 0.99 series is a counting control. See the [geometry and
  eigensolver instructions](../bellissard_local/README.md#reproduction-from-geometry).
- Eq. (8) and Fig. S9(c,d) use `label` in `graphene_ids.py`. The two
  triples (1,0,2) and (-1,3,1) intersect at arccos(11/14). Panel (d) compares
  each finite count with (1,0,2) at the same angle. The intersection alone
  cannot select a unique triple.
- Fig. S9(d), Table S4 and Sec. S7 use [ids_counts.csv](ids_counts.csv).
  Each row records R/a, angle in degrees, d/a, total sites M and three
  thresholds x in units of t followed by the corresponding raw counts.
  For the table take count2 and count3 minus count1 at 0.97 for the exact
  angle and 38.25 degrees. The script constructs the exact angle before
  rounding it for CSV output. The other rows test the choice of angle,
  separation and radius. Each layer has the two-site basis of Sec. S7.
- [ids_bands.csv](ids_bands.csv) gives the periodic control at the exact
  angle. For each d/a, vertical in-plane shift along y in units of a and
  mesh size q, the last four fields give max band 26, min band 27, their
  signed separation (27 minus 26) and the per-edge mesh error bound in
  units of t. Use q=192 for the reported values. Negative means overlap.
  The translations, basis and Bloch sums are in `graphene_bands.py`.
  Both new solvers omit terms beyond 2.05a. No precomputed Hamiltonian
  or private inputs are needed.

To recompute the raw tables and repeat the independent strip ordering,
run the following in a fresh clone. Reduce the worker count on small hosts.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 analysis/graphene_inertia.py --workers 12
python3 analysis/graphene_inertia.py --axis 1 --workers 10 --out transverse.csv
cmp data/angular/ids_counts.csv transverse.csv
python3 analysis/graphene_bands.py
python3 analysis/graphene_ids.py
```

The two decompositions (strip widths 2.05a and 2.31a) gave identical
integer counts on x86-64 Linux, Python 3.13.5, NumPy 2.5.5 and SciPy 1.18.1.
Use this SciPy version for the symmetric indefinite LAPACK solve.
The Bloch calculation and figure used Python 3.14.6, NumPy 2.4.6 and
Matplotlib 3.10.9. Compare floating-point results at reported precision.
A finite-disk spacing is not an assertion of a gap for every registry.

## Rotation increments and the scaling test

`analysis/graphene_rotation.py` generates `figures/graphene_rotation.pdf`
(article) and `figures/graphene_rotation_checks.pdf` (Supplemental Material).
Its two tables contain every plotted value and the sensitivity checks.
Run it after graphene_distances.py. It reads no image pixels.

- [rotation.csv](rotation.csv) uses one row per sample, observable and
  positive integer rotation step. primary50 is the original 43-angle set.
  common25 and common50 use the 43 angles in the six-series size test.
  The disk sample is the 21 angles from 30 to 60 degrees. Steps are 0.6
  degrees for DFT and 1.5 degrees for the disks. No reflected angles or
  interpolation across missing angles enter the pairs. The 50 or 20 bins
  contain exactly 903 or 210 unordered pairs per observable.
- For DFT the suffixes 0, 1, 2 denote 3.00, 2.55, 2.20 angstrom, respectively.
  The distances in this table and rotation_controls.csv are **meV**, unlike
  distances.csv. For the disks the suffixes mean d/a = 0.99, 0.98, 0.97.
  Disk distances are in units of the intralayer nearest-neighbor hopping.
  q25 and q75 are descriptive pair quantiles with linear interpolation,
  not uncertainty estimates. Open symbols denote fewer than ten pairs.
- pz and count use the original Fermi reference. centered and centered_count
  translate each normalized, windowed spectrum to a common centroid before
  computing distances. centered_wide, centered_narrow and centered_below
  recompute both normalization and centroid over [-7,0], [-3,0] and
  [-4,-0.2] eV. centroid reports the absolute shift of the first moment,
  a lower bound on each uncentered distance, not an additive component.
  full uses the ordered disk eigenvalues, without broadening.
- ratio_1 and ratio_2 divide the corresponding median by the preceding
  median at the same rotation, without fitting. A separation-dependent
  amplitude multiplying one angular curve would give constant ratios.
  The comparison of 3 and 15 degrees is descriptive. These examples do
  not define an estimated transition angle or a universal scaling law.
- [rotation_controls.csv](rotation_controls.csv) gives results for these
  two increments on the primary50 set. all uses every available pair.
  midpoints retains the same eleven mean twist angles at both increments.
  Each entry lists those angles in degrees. paired_median is the median
  of the individual pair ratios, unlike ratio_2. loo_min and loo_max bound
  ratio_2 after deleting each one of the 43 angles and all its incident
  pairs in turn from the full set. These are sensitivity ranges, not
  independent-sample confidence intervals.

## Atomistic data

[calculations.csv](../dft_audit/calculations.csv) contains one row per supplied
bilayer configuration, including exclusions, CP2K version, convergence,
state counts, input hashes and provenance of the output and spin lists.
Folder names are identifiers, not physical measurements. The coordinates
give 2.84 and 2.55 angstrom for the historical labels z2-85 and z2-54.
The scan index i corresponds to 30 + 0.6 i degrees. Out of 816 possible
columns, 808 have inputs, 796 converged and 793 also terminated normally
and passed both spin-list checks. Missing columns (23 of 816) are linearly
interpolated for display only, after peak normalization or median subtraction.
Orange ticks flag these columns in Figs. 2, S3, S4 and S8. Pixels outside the
two neighbors' joint coverage remain masked. No imputed data enter statistics.

To recover all 808 original sets (input_proj_dos.inp, atoms.xyz, cell.dat)
from 682 SHA-256 keyed objects in ../dft_audit/inputs.npz, run
`python3 analysis/graphene_inputs.py --extract tmp/cp2k` into a new directory.
The extraction verifies every file and refuses to overwrite an existing one.
New calculations require the corresponding CP2K distribution, BASIS_MOLOPT,
GTH_POTENTIALS and dftd3.dat. Run CP2K in the configuration directory
with `-i input_proj_dos.inp`. Of 191 restart requests, 107 outputs report
an atomic fallback. The original wavefunction restarts were not supplied.
An atomic start is a new calculation and may reach a different solution.

Each archive in ../dft_audit/spectra replaces / in the series identifier
with __. iNNN_alpha and iNNN_beta contain printed energy in hartree,
occupation, lower-layer p_z weight and lower-layer all-orbital weight.
The _fermi_ha and _angle_deg fields accompany each list. The inventory
records the original file hashes, not hashes of the compressed arrays.
These are the numerical inputs, not images digitized from plots. The
original full log files are not needed for reconstruction. The optional
audit_dft_data.py --source command is for re-extraction from the original
author archive (Results_from_cluster and Single_layer). Its historical
coverage table counts alpha columns only and is not the article table.

The nine spin-resolved binned DOS arrays in monolayer_spectra.npz use the
original energy, density and integrated density columns for each spin.
monolayer_geometries.npz provides cells and coordinates for sizes 4 and 10
from the available outputs. Larger sizes are supplied labels. Original
input decks for these nine monolayers were not available. Fig. S5 uses
only the binned data. The separate matched calculations above use
reconstructed inputs and individual levels.

## Table conventions

All atomic distances d are in angstrom, angle differences in degrees,
spectral distances and state cutoffs in eV. Multiply by 1000 for meV.
In distances.csv, primary selects the intersection within one size (all
bases and distances), size the six common single-zeta series. The size test now
coincides with the 50-cell sample. All selections have 43 angles, but
the 25-cell primary sample has different membership. See angles.csv
for membership, including every accepted column. min_end and max_end
bound the smaller of the two spin cutoffs over all valid columns.

pz, count and layer use both spins. alpha and beta are separate p_z
controls. centered translates the windowed masses to a common mean.
wide, narrow and below use [-7,0], [-3,0] and [-4,-0.2] eV. inner drops
30 and 60 degrees. double doubles the Gaussian width and fine halves the
grid step. step1 and step5 use separations of 0.6 and 3 degrees. matched
restricts the absolute change in upper/lower carbon count ratio to 0.01.
coverage.csv also gives the 0.02 threshold, pair counts and median angular
separation. Pairwise distances share spectra and are not independent samples.
