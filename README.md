# Similar single-bond force responses in W- and Mo-doped VO₂ — How cancellation amplifies small differences

**Kay de la Haye** · [kay.delahaye.contact@gmail.com](mailto:kay.delahaye.contact@gmail.com) · Preprint · 1 January 2027

[Abstract](https://k4yde.github.io/vo2-w-mo/) · [Read the paper and Supplemental Material (PDF)](Similar%20single-bond%20force%20responses%20in%20W-%20and%20Mo-doped%20VO%E2%82%82%20%E2%80%94%20How%20cancellation%20amplifies%20small%20differences.pdf)

## Reproduce the force comparisons

**v1.1.0** adds the electronic matrices and calculation inputs behind the original preprint. [Download the full ZIP](https://github.com/k4yde/vo2-w-mo/archive/refs/tags/v1.1.0.zip) and extract it. With Python 3.11 or later and NumPy installed, run this command from the extracted folder.

```sh
python -B repro/check.py
```

The check derives 36 weights from the Mo and W electronic blocks before reading the force tables. It then uses those weights with the stored forces to reproduce the cancellation in Table S6.7 and the W–Mo comparison in Section 3.6. [See the steps, file formats and limits](repro/README.md) or [explore the research data](https://k4yde.github.io/vo2-w-mo/data/).

## Citation

de la Haye, K. (2027). *Similar single-bond force responses in W- and Mo-doped VO₂ — How cancellation amplifies small differences* (v1.0.0) [Preprint]. Zenodo. [https://doi.org/10.5281/zenodo.25860006](https://doi.org/10.5281/zenodo.25860006)

Use **Cite this repository** for the original paper. When reporting results from the expanded data and code, also cite **[v1.1.0 on Zenodo](https://doi.org/10.5281/zenodo.25890185)** (2 January 2027, DOI `10.5281/zenodo.25890185`).

[GitHub release](https://github.com/k4yde/vo2-w-mo/releases/tag/v1.1.0) · [All versions on Zenodo](https://doi.org/10.5281/zenodo.25860005)

## Licenses

Copyright © 2027 Kay de la Haye.

- The Python scripts in `data/` and `repro/` are licensed under the [MIT License](LICENSES/MIT.txt).
- The preprint, Supplemental Material, figures, electronic tables, numerical data, input files and documentation are licensed under [Creative Commons Attribution 4.0 International (CC BY 4.0)](https://creativecommons.org/licenses/by/4.0/).

## Data and code availability

The [data directory](data/) contains numerical records and eight Python scripts for checking selected force comparisons in the paper. The checks use stored results from the electronic-structure calculations. The archive does not rerun Quantum ESPRESSO or include its source, patches, pseudopotentials or restart files. The density maps in Section S8 and convergence to the original electronic states are outside the scope of these checks.

The **dimer partner** is the V atom paired with the dopant at site 1. It is labelled V88 in the structure and bond tables (site 88, array index 87 in Python).

## Electronic tables and figures

The PDF contains the main text and seven pages of Supplemental Material. The electronic tables retain the identifiers used in the paper.

- [Tables S1–S5 and Section S1.4](data/S1-structure.md) give the reference inputs, atom labels, selected force components and relaxed distances.
- [Sections S2.2, S2.4 and S2.5](data/S2-classification.md) give the calibration, force checks, level and force changes and two-strength classification rules.
- [Table S3.1 and Sections S3.3–S3.4](data/S3-orbitals.md) give orbital indices, translations, hopping norms, interpolation parameters and the O68 force check (Table S3.3). Table S3.2 is in the PDF.
- [Tables S4.2–S4.4](data/S4-replay.md) contain the energy levels, signed weights and forces for twelve references and twenty perturbations. For the eight electronic states we checked the XML valence-band maxima and projected O 2p levels. For W at −1.65 eV the gap is 0.3695298 eV at full precision. Subtracting the two band edges printed to four decimals gives 0.3696 eV as in Section S2.4.
- [Tables S6.1–S6.5, S6.6a and S6.8](data/S6-reconstruction.md) give the full comparisons. Table S6.6a gives the uniform d-shift component before projection. Section S6.8 describes the bond-length grouping controls. Table S6.4 and Section S6.9 use the unprojected W800 minus Mo800 total force difference. [Fig. S6.2](data/Fig-S6.2.pdf) shows the ranked weight assignments.

For the calibration in Section S2.2, the ortho-atomic change before O referencing was 0.184922 eV. The ratio of the unreferenced changes was 0.91099492. In the force derivative check we compared the operator applied to the stored bands with the independently constructed Hamiltonian action at zero displacement. We amended the O68 signal rule on 11 December 2026 after examining the six-bond 2p sum (Section S3.4). The forces and weights were unchanged.

The original calculations used three builds of Quantum ESPRESSO 7.5. The replay uses the stored quantities. Independent compilation and convergence to the same electronic state remain unverified.

## Run the checks

Use Python with NumPy. The checks were tested with Python 3.13.13 and NumPy 2.4.4. From the extracted folder run the following commands. Each script reads files in its own directory and prints the results.

```sh
python -B data/replay.py
python -B data/patterns.py
python -B data/cross.py
python -B data/force_difference.py
python -B data/subspace.py
python -B data/cancellation.py
python -B data/bond_groups.py
python -B data/pair.py
```

| Manuscript | Script | What to check |
|---|---|---|
| Sections 3.1–3.4 and selected controls | [replay.py](data/replay.py) | Checks selected tabulated results at printed precision. |
| Tables S6.1–S6.5 | [patterns.py](data/patterns.py) | Checks the rows in [S6-reconstruction.md](data/S6-reconstruction.md), including the W columns in S6.3 and all 720 paired weight assignments. S6.4 gives the separate total-force comparison. |
| Section 3.5 and Fig. 5(f) | [cross.py](data/cross.py) | Checks archived predictions and Cartesian components. In the printed labels, the target comes first. For example, `W_from_Mo_V10_projected` is the Mo → W comparison on ten V sites. Relative squared errors are fractions. |
| Sections 3.6 and 4.4, Table S6.9 | [force_difference.py](data/force_difference.py) | Checks the unprojected W800 minus Mo800 total force difference, all 4,096 sign choices, both conventions for the d-level response and the doubled mean-weight control. Errors are percentages. Keep replay.py in the same folder. |
| Table S6.6 | [subspace.py](data/subspace.py) | Compare the printed values with the PDF. For ten V sites after projection, the 2s responses reduce squared error outside the 2p span by 72.5% for Mo and 64.0% for W. |
| Table S6.7 and Fig. S6.1 | [cancellation.py](data/cancellation.py) | The W weights remain fixed. The signed sum along the target and the norm ratio are different quantities. The former is 0.662 for the W responses on ten V sites and the latter is 0.677. Add `--plot` with Matplotlib installed to draw the figure. |
| Electronic Table S6.8 and [Fig. S6.2](data/Fig-S6.2.pdf) | [bond_groups.py](data/bond_groups.py) | Checks all eight rows in [S6-reconstruction.md](data/S6-reconstruction.md) from each cell's own forces and 720 assignments per atom list. Add `--plot bond_groups.pdf` with Matplotlib installed to draw both panels. |
| Tables S7.2 and S7.3 and the chain-axis comparison in Section S7.1 | [pair.py](data/pair.py) | The first block uses the short bond and prints pristine, Mo, W in that order. The force component equals the negative initial energy slope. The last block uses the chain axis and reports signed percentages of the net W–Mo difference over all 96 atoms. |

## Read the numerical records

- [S1-structure.md](data/S1-structure.md) gives the atom order, cell, pseudopotential identifiers and reference energies. [S2-classification.md](data/S2-classification.md) gives the classification rules for the level shifts.
- [S4-replay.md](data/S4-replay.md) holds the levels, signed weights and Cartesian forces. [forces.csv](data/forces.csv) is a copy of the S4.4 force block in Ry/bohr. Keep the Markdown files in their original form because the readers parse their tables.
- [W800-local.csv](data/W800-local.csv) contains the W local perturbation and its matched reference in Ry/bohr. Use this pair for the local response in Table S6.3. The level shifts use the reference in S4.4. [W800-tables.json](data/W800-tables.json) stores derived values and provenance for the original calculations. The relative paths in the SHA-256 record identify the original inputs. The scripts do not require those paths.
- [W-residual.csv](data/W-residual.csv) gives W residual forces in eV/Å. [weights.json](data/weights.json) gives the probe order, weights and mean applied shifts for both dopants. [before.csv](data/before.csv) records the predictions before the W target was available and [final.csv](data/final.csv) includes the target.
- [S8-bonds.csv](data/S8-bonds.csv) pairs each O–V bond with the +0.10 eV dopant d–O 2p perturbation on that O. `drho` is the change in midpoint density (electrons/Å³, Gaussian width 0.20 Å) and `Fr` is the outward residual force change on V (meV/Å). For each dopant, subtract `Pplus_norm` from `P0_norm` to obtain D. Multiply D by 1000 for Table S8.1 or divide D by `P0_norm` for the fractional decrease. The four bonds at O9 and O42 have blank norm fields because the perturbed W wavefunctions were unavailable for comparison.

The direction cosines and magnitude errors in the abstract use each dopant's own responses on six O and ten V sites after projection. The cross-dopant exchanges are a separate test. Neither comparison measures the fraction of the total substitution force caused by hopping.
