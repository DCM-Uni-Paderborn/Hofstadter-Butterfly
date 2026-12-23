# Hofstadter Butterfly

This repository contains the inputs, numerical results and analysis scripts for the twisted-graphene study and the Bellissard perspective. Run the commands from the repository root with Python, NumPy, SciPy, Matplotlib and Pillow. Generated figures and typeset tables stay local.

## Bellissard perspective

The [reproduction guide](data/bellissard_local/README.md) for *From Bellissard's gap labeling to atomistic quasiperiodic bilayers* maps the figures and numerical tables to their data in both the CML and arXiv versions. It also gives the [full sequence starting from the model geometry](data/bellissard_local/README.md#reproduction-from-geometry).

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

The study *Interlayer coupling controls angular spectral reconstruction in twisted graphene* uses both spin channels. See the [complete figure and table guide](data/angular/README.md) for reproduction from the archived states, the 808 original CP2K input sets and the limits of independent reruns.

```sh
python3 analysis/graphene_inputs.py
python3 analysis/graphene_distances.py
python3 analysis/graphene_figures.py
python3 analysis/graphene_rotation.py
python3 analysis/graphene_ids.py
python3 analysis/graphene_labels.py
python3 analysis/graphene_sheet.py
python3 analysis/graphene_check.py
```

[State counting near a commensurate rotation](data/angular/README.md#state-counting-near-a-commensurate-rotation) covers Fig. S9, Table S4, the integer labels, the two strip factorizations and the 28-orbital Bloch calculation.

[Unbroadened state counts](data/angular/README.md#unbroadened-spectra-and-paired-counts) documents the two-spin distributions, matched near-Fermi counts and paired angle scan for Figs. 2, S8 and S10.

[Counts relative to neutrality](data/angular/README.md#counts-relative-to-neutrality) covers the comparison of two-spin spacings with candidate gap labels, translations and angular controls in Figs. 6(a,b), S11 and S12(a).

[Matched monolayers](data/angular/README.md#matched-monolayers) describes the isolated-sheet inputs, spin lists and exposed-area controls for Figs. 6(c–e), S12(b) and S13.

### Geometry and tight-binding calculations

[The 51 configurations](data/structures_d2p15/) supply coordinates, cells and CP2K inputs at a layer separation of 2.15 angstrom. The [13 original image panels](data/original_panels/) are inputs to [the DFT panel script](analysis/assemble_dft_panels.py). These panels and the earlier single-spin replot are historical comparisons only. The article and supplement use the new two-spin reconstructions throughout.

```sh
python3 analysis/check_model.py
python3 analysis/make_figures.py
```

These commands check the [five archived eigenvalue series](data/tb_reproduction/) and generate the geometry, site counts, DFT panels and tight-binding plots. The scripts update [the model checks](data/model_checks.json), [geometry counts](data/geometry_counts.csv) and [rendering parameters](data/tb_rendering.json). To generate only the image panels, run `python3 analysis/assemble_dft_panels.py`.

For fresh eigenvalues, copy [analysis](analysis/) into an empty working directory and run the following there. Existing spectra are reused.

```sh
python3 analysis/reproduce_tb.py
python3 analysis/reproduce_tb.py --distances 0.97 --xi 0.1
python3 analysis/reproduce_tb.py --distances 0.97 --xi 0.3
```

The tight-binding code implements the supplied all-pairs exponential-hopping model, divided by its nearest-neighbor intralayer hopping. It is not a fitted graphene Hamiltonian. The small raw scale exp(-1/0.03) is handled by an exact energy and DOS change of variables. No electronvolt conversion, topological index, or bulk convergence is inferred from it.

The checks in `data/model_checks.json` validate exact energy rescaling, angle-reflection symmetry, the DOS Jacobian, sorted finite eigenvalues, and zero matrix trace. They do not validate the DFT data or establish a topological gap.

The plotting and archive checks were run with Python 3.14.6, NumPy 2.4.6, SciPy 1.18.1, Matplotlib 3.10.9 and Pillow 12.2.0. The [Bellissard guide](data/bellissard_local/README.md) lists the separate eigensolver environment.
