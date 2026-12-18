# Angular spectral reconstruction in twisted graphene

Run from the repository root in a fresh checkout. Tested with Python 3.14.6,
NumPy 2.4.6, SciPy 1.18.1, Matplotlib 3.10.9 and Pillow 12.2.0. No random
sampling, external download or new electronic-structure calculation is needed.

```sh
python3 analysis/graphene_inputs.py
python3 analysis/check_model.py
python3 analysis/make_figures.py
python3 analysis/graphene_distances.py
python3 analysis/graphene_figures.py
python3 analysis/graphene_check.py
```

The check compares the numerical results with the published precision. To
compare all unrounded reference tables on the same platform, use
`git diff -- data/angular`. Small floating-point changes and differences in
PDF metadata or fonts are not changes in the underlying observables.

## Figure and table sources

| Content | Script in analysis/ | Output in figures/ or data/angular/ |
|---|---|---|
| Geometries and atom counts | make_figures.py | geometry.pdf, geometry_counts.pdf, ../geometry_counts.csv in data/ |
| 50 by 50 lower-layer maps | graphene_figures.py | graphene_maps.pdf |
| Distance trends, size, basis and coverage | graphene_distances.py and graphene_figures.py | graphene_angles.pdf, distances.csv, coverage.csv, angles.csv |
| Model maps and range dependence | make_figures.py | tb_main.pdf, tb_range.pdf |
| Cumulative distributions and isolated reference | graphene_figures.py | graphene_counts.pdf |
| Smaller-cell survey and basis comparison | graphene_figures.py | graphene_survey.pdf, graphene_basis.pdf |
| Monolayer controls | graphene_figures.py calls plot_dft_references.py | graphene_mono.pdf |
| Disk distances and isolated comparison | graphene_distances.py | model.csv |

The geometry illustration uses the 2.15 angstrom input series. The five
disk series are in ../tb_reproduction. The isolated disk spectrum in
../bellissard_robustness/R25_controls.npz is checked for identical sites.
See the [main guide](../../README.md) for the all-pairs Hamiltonian and
the [model guide](../bellissard_local/README.md) for regenerating the control.
The model uses all 3020 eigenvalues and units of nearest-neighbor hopping.

## Atomistic data

[calculations.csv](../dft_audit/calculations.csv) contains one row per supplied
bilayer configuration, including exclusions, CP2K version, convergence,
state counts, input hashes and provenance of the output and spin lists.
Folder names are identifiers, not physical measurements. The coordinates
give 2.84 and 2.55 angstrom for the historical labels z2-85 and z2-54.
The scan index i corresponds to 30 + 0.6 i degrees. Out of 816 possible
columns, 807 have inputs, 792 converged and 789 also terminated normally
and passed both spin-list checks. No angles are interpolated.

To recover all 807 original sets (input_proj_dos.inp, atoms.xyz, cell.dat)
from 679 SHA-256 keyed objects in ../dft_audit/inputs.npz, run
`python3 analysis/graphene_inputs.py --extract tmp/cp2k` into a new directory.
The extraction verifies every file and refuses to overwrite an existing one.
New calculations require the corresponding CP2K distribution, BASIS_MOLOPT,
GTH_POTENTIALS and dftd3.dat. Run CP2K in the configuration directory
with `-i input_proj_dos.inp`. Of 189 restart requests, 106 outputs report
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
monolayer input decks were not available. The monolayer figure is a
postprocessing control, not an independent rerun or a subtraction.

## Table conventions

All atomic distances d are in angstrom, angle differences in degrees,
spectral distances and state cutoffs in eV. Multiply by 1000 for meV.
In distances.csv, primary selects the intersection within one size (all
bases and distances), size the six common single-zeta series. The two
42-angle selections need not contain the same angles. See angles.csv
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
