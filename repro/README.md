# From electronic blocks to force comparisons

The paper asks how similar responses to single bonds can produce different net forces. This directory lets you reconstruct the weights from saved electronic matrices, then combine measured force responses using those weights.

## Run offline

Extract the entire release. From its top directory, run the following commands with Python 3.11+ and NumPy. We tested Python 3.11.15 and NumPy 2.4.4.

~~~sh
python -B repro/check.py
python -B repro/check.py --verbose
~~~

The first command prints a summary. The second includes the output of the eight table readers. Both use temporary copies of the data and leave the archive unchanged. To inspect the electronic quantities alone, run the following command.

~~~sh
python -B repro/electronic.py
~~~

This prints JSON without reading the tabulated weights or any forces. The two scripts need no web access or electronic-structure software.

## Checkpoints

| Quantity | Expected result | Where to look |
|---|---|---|
| Fraction of squared odd field norm in the 12 probes | Mo 93.9555%, W 94.2129% | [Probe order and archived weights](../data/weights.json) |
| Signed contributions along the W target on ten V sites | Nearest pairs 1.845, other sites −1.183, sum 0.662 | Table S6.7, [cancellation.py](../data/cancellation.py) |
| Norm of that sum relative to the target norm | 0.677 | Same calculation, before taking its component along the target |
| Direction cosine with the total W−Mo force difference on ten V sites | Hopping 0.981, mean d level 0.972, sum 0.994 | Section 3.6, [force_difference.py](../data/force_difference.py) |
| Relative squared error of the sum | 2.91% | Table S6.9, $100\|\hat{F}-F\|^2/\|F\|^2$ for $F=F_\mathrm{W}-F_\mathrm{Mo}$ |

The first checkpoint measures coverage of an electronic perturbation. The cancellation comparison uses projected residual forces. Section 3.6 uses an unprojected total force difference. The 2.91% is a squared vector error. The estimated norm is 1.127 times the actual norm. Table S6.9 also evaluates the doubled mean-weight control.

## Derivation

1. [electronic.py](electronic.py) reads the selected Hamiltonian and overlap blocks. For each dopant it constructs $C_+=\alpha P P^\dagger$ with the atomic shift from the input files (+1.85 eV for Mo, −1.60 eV for W). Reversing the d–O blocks gives $C_-$. The upper right block of $(C_+-C_-)/2$ is $B$.
2. Extract each nearest-image hopping $t_j$ with the phase and translations in [Table S3.1](../data/S3-orbitals.md). Set $D_j=t_j/(\sqrt{2}\|t_j\|_F)$. The 0.10 eV step includes the Hermitian adjoint. The code compares all 26 stored matrices entry by entry, including both signs for both dopants. Two W 2p probes used a different input format. Their stored directions differ from the recalculated directions by about $4\times10^{-8}$ and $5\times10^{-8}$ in relative norm. We use the applied tensors for these two probes.
3. For the nearest-image block $X_j$, compute $w_j=2\,\mathrm{Re}\,\mathrm{Tr}(D_j^\dagger X_j)/(0.10\,\mathrm{eV})$. Using $B$ gives 12 coefficients per dopant. Using $H_\mathrm{W}-H_\mathrm{Mo}$ with Mo directions gives 12 more for Section 3.6. No force enters this step.
4. [check.py](check.py) checks the input hashes, the 24 hopping norms in Table S3.1, the weights, eight rows of shell levels and band edges, and the W force components. It substitutes the derived values into temporary copies of [S4](../data/S4-replay.md), weights.json and W-residual.csv, then runs the [eight readers](../README.md#run-the-checks). The readers retain their original rounding conventions and controls. Some comparisons are printed for inspection. The check also tests the ten-site S6.6 reductions and the W S6.7 signed sum and norm ratio.

## Files and conventions

- [blocks/](blocks/) contains 27 column-major, little-endian complex128 blocks per binary file with no record markers. Mo800.bin and W800.bin contain $5\times24$ d–O blocks of $Q^\dagger H_\mathrm{KS}Q$ in Ry. P-Mo.bin and P-W.bin contain $29\times5$ dimensionless blocks of $Q^\dagger\Phi_d$. The selected rows begin with the dopant d shell, then O 2s and three O 2p orbitals at each of six sites. The first five columns of mesh.tsv give the index, three Cartesian k components and the weight before normalisation. [Parent hashes](blocks/source-hashes.txt) identify the original larger files outside this archive.
- [levels/](levels/) holds eight selected on-site Hamiltonians. Hsel.bin uses the same storage convention with $11\times11$ blocks in Ry. The one-based orbital order in select.txt covers the dopant d shell and O9 and O42 2p shells. The two band energies in edges.csv are in Hartree. The highest band-400 energy gives the valence edge.
- [inputs/cases.csv](inputs/cases.csv) lists 32 cases from Table S4.4. The [W manifest](W/cases.csv) covers 14 additional perturbed inputs and one matched reference output. The reference row has no separate input here. The manifests identify original and portable files by SHA-256. Local paths have been replaced with relative paths. See [S1](../data/S1-structure.md) for the cell and pseudopotential identifiers.
- For each level_matrix.bin the little-endian int32 header holds 20261207, the orbital count $n$, 27 and the $n$ one-based orbital indices. Each record contains three float64 k coordinates and one column-major complex128 $n\times n$ matrix in eV. [O9](W/O9/direction.dat) and [O42](W/O42/direction.dat) use real and imaginary columns in row-major $5\times3$ order.
- [W/components.csv](W/components.csv) gives 15 cases × 96 atoms × three Cartesian axes in Ry/bohr. The native force includes the SCF correction. Native plus direct equals total. Subtracting the printed Hubbard component from native gives the residual before unit conversion. The original [32-case force table](../data/forces.csv) uses the total, Hubbard and direct components with the conventions in S4. The [W local comparison](../data/W800-local.csv) retains its own reference.

## Scope

This is a numerical replay starting from saved electronic blocks and force outputs. It verifies the connection between these records and selected paper results. The SCF files document the calculations. Some require saved initial states or modified operators. The release omits solver builds, patches, pseudopotentials, restart states and wavefunctions. It does not independently establish SCF convergence, regenerate density maps or rerun the first-principles calculations.

[Licences and citation](../README.md#citation)
