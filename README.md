# Hofstadter Butterfly

This repository contains the inputs, numerical results and analysis scripts for the twisted-graphene study and the Bellissard perspective. Run the commands from the repository root with Python, NumPy, SciPy, Matplotlib and Pillow. Generated figures and typeset tables stay local.

## Bellissard perspective

The [reproduction guide](data/bellissard_local/README.md) for *From Bellissard's gap labeling to atomistic quasiperiodic bilayers* maps the figures and finite-size table to their data in both the CML and arXiv versions. It also gives the [full sequence starting from the model geometry](data/bellissard_local/README.md#reproduction-from-geometry).

To regenerate the four figures from the archived data, run

```sh
python3 analysis/bellissard_response.py
python3 analysis/bellissard_butterfly.py --plot-only
```

- [Harper and local bilayer data](data/bellissard_local/) include the pump mesh tests, registry scans, plateau counts and state weights at three radii. The Chern numbers and Wilson windings refer to the Harper pump.
- [Spectral moments](data/bellissard_model_moments.csv) compare direct hopping sums with the eigenvalue moments of the 41-angle series.
- [Bilayer spectra](data/bellissard_butterfly/) refine two series to 241 angles, with a Gaussian width of 0.02 in nearest-neighbor hopping units. The finite state counts use the unbroadened eigenvalues.
- [Size and resolution controls](data/bellissard_robustness/) compare three radii, three broadening widths and two layer separations against the uncoupled reference. Regenerate the numerical table with `python3 analysis/bellissard_robustness.py`.

## Twisted graphene

### Geometry and tight-binding calculations

[The 51 configurations](data/structures_d2p15/) supply coordinates, cells and CP2K inputs at a layer separation of 2.15 angstrom. The [13 original image panels](data/original_panels/) are inputs to [the DFT panel script](analysis/assemble_dft_panels.py). They are needed for the survey and basis comparison, including cases with missing state-resolved data.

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

### DFT data provenance

The [CP2K inventory](data/dft_audit/calculations.csv) and [summary](data/dft_audit/summary.json) document the available spin-resolved spectra and the coverage of the angular survey. The survey output headers identify CP2K 2023.1 except for the supplied d = 3.30 angstrom, theta = 49.8 degree record (2026.1 development version). The ancillary 3.35 angstrom series has separate versions and settings and is not part of the ten-distance image survey.

The July 23, 2026 package supplies the original image panels, 51 detailed input configurations at d = 2.15 angstrom, and the model notebooks. The September 16, 2026 package additionally supplies CP2K inputs, outputs, PDOS files, plotting and structure-generation notebooks, and seven monolayer DOS files. The original bilayer images remain unchanged. The state-resolved SZV output for d = 2.15 angstrom is still absent from the additional package. Some other PDOS files are incomplete, including truncated files associated with converged outputs. The inventory flags these cases.

The bilayer plotting notebooks read **alpha-spin p_z weights on lower-layer atoms 1--1250**, not the full layer PDOS or the sum of both spins. Their Hartree-to-eV factor is 27.211384. They select eigenvalues in [-7, 3] eV relative to each file's header Fermi energy and sum `exp(-(E-e)^2/eta^2)/(2*pi*eta)` with eta = 0.02 eV on 6000 points. This corresponds to Gaussian standard deviation 0.01414 eV and FWHM 0.03330 eV. Each angular column is divided by its own maximum. No occupation factor is applied. The kernel's non-unit integral cancels under this maximum normalization. The highest printed unoccupied state can be below +3 eV, especially for DZVP, so dark regions above that limit are not physical gap evidence.

### Reproduce the DFT postprocessing

The source directory and image named `2-85` actually have a planar separation of **2.84 angstrom** in all 51 coordinate files. The coverage table uses the coordinate-derived value. The original filenames are retained for traceability. No geometry or calculation was changed.

Replot the archived spectra and regenerate the coverage table without a new electronic-structure calculation.

```sh
python3 analysis/plot_dft_references.py
python3 analysis/replot_pdos.py --series SZV/IL_25_z2-20 --output tmp/szv_d2p20_replot
python3 analysis/audit_dft_data.py --summary data/dft_audit/summary.json --output output
```

The first command reproduces the SI monolayer figure from the archived binned total DOS, adding both spins and using a common Gaussian standard deviation of 0.10 eV. Only the header Fermi energy is subtracted, without the empirical size-dependent shifts in the original notebook. Each curve is normalized to its maximum within [-7, 3] eV. The source size labels are retained because the monolayer input geometries are not supplied.

The second command reconstructs the supplied bilayer display convention from the spectral extracts, with explicit masks for incomplete columns and energies above the last printed state. It writes a diagnostic PDF and numerical arrays under `tmp/`. Gaussian-tail truncation at eight kernel widths is checked against direct summation at 31 energies per column. The `coverage` array uses 0 for unavailable columns, 1 for the printed-state region, and 2 above the last printed state. Colors remain separately maximum-normalized for each angle, not an absolute DOS.

The third command recreates the coverage table in `output/` from the archived summary, without the original cluster files.

Each file in [the spectral extracts](data/dft_audit/spectra/) contains arrays keyed by configuration index and spin. Their four columns are the printed eigenvalue in hartree, occupation, lower-layer p_z weight, and summed lower-layer orbital weight. Separate scalar keys store the Fermi energy in hartree and angle in degrees. The CSV provides row counts, output-orbital counts, convergence and termination flags, energy limits, and source SHA-256 hashes. Records with incomplete PDOS are retained and flagged, not silently treated as full spectra. The monolayer archive retains all six numerical columns of the original `.dos` files and both header Fermi energies.

To regenerate the inventory and extracts from the complete author-supplied data folder, run

```sh
python3 analysis/audit_dft_data.py --source /path/to/raw-data --output tmp/dft-audit
```

This reads raw data only and copies no private correspondence, account-specific logs, cluster scripts, or access links into the public archive. The full raw archive is retained by the authors. A monolayer reference on its own Fermi-energy axis is not a vacuum-aligned, matched noninteracting-layer subtraction.
