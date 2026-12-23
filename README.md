# Hofstadter Butterfly

The archived spectra, inputs and Python scripts reproduce 25 figures and the numerical tables of two papers. Run either sequence below from the root of a fresh checkout. Neither requires new electronic-structure calculations. The scripts write the publication figures to `figures/` and refresh numerical tables in `data/`.

| Study | Figures | Reproduction guide |
|---|---|---|
| *From Bellissard's gap labeling to atomistic quasiperiodic bilayers* | 6 shared by the CML and arXiv versions | [Models, figures and numerical tables](data/bellissard_local/README.md) |
| *Interlayer coupling controls angular spectral reconstruction in twisted graphene* | 6 in the article and 13 in the Supplemental Material | [Atomistic inputs, figures and tables](data/angular/README.md) |

The analysis was tested with Python 3.14.6, NumPy 2.4.6, SciPy 1.18.1 and Matplotlib 3.10.9. For the original Bellissard butterfly layout, run `bellissard_butterfly.py` with Matplotlib 3.11.2. The [Bellissard guide](data/bellissard_local/README.md#reproduction-from-geometry) describes the separate eigensolver environment.

## Bellissard perspective

To regenerate the six figures and check the fixed-window counts, run

```sh
python3 analysis/bellissard_response.py
python3 analysis/bellissard_butterfly.py --plot-only
python3 analysis/bellissard_size_counts.py | diff -u data/bellissard_local/plateau_sizes.csv -
python3 analysis/bellissard_spatial_plot.py
python3 analysis/bellissard_slide_plot.py
```

- [Harper and local bilayer data](data/bellissard_local/) include the Harper pump mesh tests, registry scans, plateau counts and state weights at three radii.
- [Commensurate sliding pump](data/bellissard_local/README.md#commensurate-sliding-pump) gives the two layer tensors, gap bounds and transverse charge. These calculations use a periodic 28-site cell, not a disk.
- [Fixed-window counts at 30 degrees](data/bellissard_local/plateau_sizes.csv) give the raw and per-site counts for seven radii up to 150 at both separations. [Recompute just this comparison](data/bellissard_local/README.md#fixed-windows-at-30-degrees) independently of the angular scan.
- [Spatial weights](data/bellissard_local/spatial/) give the energy groups, rim weights and size control at 30 degrees. [Recompute from the geometry](data/bellissard_local/README.md#spatial-weights-in-the-two-windows) or plot from the archived subspace averages.
- [Spectral moments](data/bellissard_model_moments.csv) compare direct hopping sums with the eigenvalue moments of the 41-angle series.
- [Bilayer spectra](data/bellissard_butterfly/) refine two series to 241 angles, with a Gaussian width of 0.02 in nearest-neighbor hopping units. The finite state counts use the unbroadened eigenvalues.
- [Size and resolution controls](data/bellissard_robustness/) compare three radii, three broadening widths and two layer separations against the uncoupled reference. Regenerate the numerical table with `python3 analysis/bellissard_robustness.py`.

## Twisted graphene

To reproduce the article and Supplemental Material from both spin channels and the archived model spectra, run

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

The [figure and table index](data/angular/README.md#figure-and-table-sources) lists the output for each result. The first command verifies all 808 bilayer input sets in [inputs.npz](data/dft_audit/inputs.npz). The geometry plots read the 51 configurations at 2.15 Å directly from this archive.

For independent CP2K calculations, see [extracting the bilayer inputs](data/angular/README.md#atomistic-data) and [reconstructing the 17 matched monolayers](data/angular/README.md#repeating-the-isolated-sheet-calculations). The original bilayer wavefunction restarts and the inputs for the nine older monolayer spectra in Fig. S5 were unavailable. The archived spin-resolved spectra suffice to reproduce that figure.

### Tight-binding calculations

The [five eigenvalue series](data/tb_reproduction/) underlie the [model checks](data/model_checks.json) and [rendering parameters](data/tb_rendering.json).

For fresh eigenvalues, copy [analysis](analysis/) into an empty working directory and run the following there. Existing spectra are reused.

```sh
python3 analysis/reproduce_tb.py
python3 analysis/reproduce_tb.py --distances 0.97 --xi 0.1
python3 analysis/reproduce_tb.py --distances 0.97 --xi 0.3
```

The tight-binding code implements the supplied all-pairs exponential-hopping model, divided by its nearest-neighbor intralayer hopping. It is not a fitted graphene Hamiltonian. The small raw scale exp(-1/0.03) is handled by an exact energy and DOS change of variables. No electronvolt conversion, topological index, or bulk convergence is inferred from it.

The checks in `data/model_checks.json` validate exact energy rescaling, angle-reflection symmetry, the DOS Jacobian, sorted finite eigenvalues, and zero matrix trace. They do not validate the DFT data or establish a topological gap.
