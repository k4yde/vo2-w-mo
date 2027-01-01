## S1. Structure, atom labels and electronic-structure inputs

### S1.1. Cell and atom order

We used the same fixed M1 structure for all twelve reference calculations in Section 3.1. The following three rows are the supercell lattice vectors in ångström, in the order used for `CELL_PARAMETERS angstrom`. Let $L$ denote the matrix with these rows.

```text
 11.486000000000  0.000000000000  0.000000000000
  0.000000000000  9.034000000000  0.000000000000
 -5.791785939000  0.000000000000  9.056363268000
```

Table S1 gives the first block of positions in **fractional coordinates of the supercell**. To generate the 96 rows of `ATOMIC_POSITIONS crystal`, use $a,b,c\in\{0,1\}$ and $i=1,\ldots,12$. For each combination, assign

$$
j=i+12(4a+2b+c),\qquad
\mathbf f_j=\mathbf f_i^{(0)}+\tfrac12(a,b,c).
$$

Write the rows in order of increasing $j$. In pristine $\mathrm{VO_2}$ (P), all metal sites are V. In a substituted cell, replace V by W or Mo **only at $j=1$**. Labels such as O9 and V88 refer to the one-based row number across all species.

**Table S1.** First block of the pristine cell.

| $i$ | Species | $f_x^{(0)}$ | $f_y^{(0)}$ | $f_z^{(0)}$ |
|---:|:---:|---:|---:|---:|
| 1 | V | 0.1210 | 0.4875 | 0.0125 |
| 2 | V | 0.1210 | 0.2625 | 0.2625 |
| 3 | V | 0.3790 | 0.2375 | 0.2375 |
| 4 | V | 0.3790 | 0.0125 | 0.4875 |
| 5 | O | 0.0500 | 0.1050 | 0.1000 |
| 6 | O | 0.0500 | 0.1450 | 0.3500 |
| 7 | O | 0.4500 | 0.3550 | 0.1500 |
| 8 | O | 0.4500 | 0.3950 | 0.4000 |
| 9 | O | 0.1950 | 0.3450 | 0.1450 |
| 10 | O | 0.1950 | 0.4050 | 0.3950 |
| 11 | O | 0.3050 | 0.0950 | 0.1050 |
| 12 | O | 0.3050 | 0.1550 | 0.3550 |

### S1.2. Reference calculations

We ran `pw.x` from Quantum ESPRESSO 7.5. Table S2 gives the `ATOMIC_SPECIES` entries and the MD5 checksums that `pw.x` printed for the scalar-relativistic PseudoDojo v0.4 PBE standard norm-conserving pseudopotentials. List V first, O second and, if present, the substituent third. This species order makes V species 1 even when the first atom is W or Mo.

**Table S2.** Pseudopotential identifiers.

| Species | Mass (u) | File | Valence electrons | MD5 |
|:---|---:|:---|---:|:---|
| V | 50.9415 | V.upf | 13 | `40fb93c06b4f9d8c28c5ccd071294a04` |
| O | 15.9994 | O.upf | 6 | `3e3f909f7470e8921608ab6b1f57bbae` |
| W | 183.84 | W.upf | 14 | `cb94e439a9e4ea809831d6e90c63864e` |
| Mo | 95.95 | Mo.upf | 14 | `7ca7a9feba7bf08d88d14bc7fbf60c1e` |

The following namelists specify the Mo800 reference at $U=3.4$ eV. Assign a separate output directory and prefix to each reference and set `pseudo_dir` to the directory containing the files in Table S2.

```text
&CONTROL
  calculation='scf', restart_mode='from_scratch',
  verbosity='high', tstress=.false., tprnfor=.true.,
  disk_io='medium', max_seconds=64800,
/
&SYSTEM
  ibrav=0, nat=96, ntyp=3, input_dft='PBE',
  ecutwfc=96, ecutrho=768, nbnd=481,
  occupations='smearing', smearing='cold', degauss=0.0037,
  nspin=1, tot_charge=1.0, nosym=.true., noinv=.true.,
  Hubbard_occ(1,1)=3.0,
  starting_ns_eigenvalue(1,1,1)=0.3,
  starting_ns_eigenvalue(2,1,1)=0.3,
  starting_ns_eigenvalue(3,1,1)=0.3,
  starting_ns_eigenvalue(4,1,1)=0.3,
  starting_ns_eigenvalue(5,1,1)=0.3,
/
&ELECTRONS
  conv_thr=1.0d-10, electron_maxstep=80,
  mixing_mode='local-TF', mixing_beta=0.1, mixing_ndim=12,
  diagonalization='david', diago_thr_init=1.0d-8,
  diago_david_ndim=4, diago_full_acc=.true.,
  startingpot='atomic', startingwfc='atomic+random',
/
```

After the species, cell and position cards, append

```text
K_POINTS automatic
3 3 3 0 0 0
HUBBARD (ortho-atomic)
 U V-3d 3.4
```

The grid contains 27 points. For P use `ntyp=2`. Set `tot_charge` as in Table S3. For $U=0$, omit the `HUBBARD` card and its data line, `Hubbard_occ` and all five `starting_ns_eigenvalue` entries. For P and W use `max_seconds=32400` and omit `disk_io` in their $U=0$ runs. Each of the twelve reference calculations starts independently. The perturbed calculations use the reference densities as specified in Sections 2.3–2.5.

**Table S3.** Charge settings and final `! total energy` values (Ry) for checking individual reference calculations. The neutral electron counts are 800 for P and 801 for both substitutions. Compare each energy only with the corresponding calculation at the same composition, charge and $U$.

| Cell | `tot_charge` | $U=0$ | $U=3.4$ eV |
|:---|---:|---:|---:|
| P800 | 0 | −6846.62255413 | −6838.31494383 |
| P801 | −1 | −6845.77874220 | −6837.44780128 |
| W800 | +1 | −6851.43913016 | −6843.41187596 |
| W801 | 0 | −6850.58357266 | −6842.53563825 |
| Mo800 | +1 | −6840.26820679 | −6832.22404478 |
| Mo801 | 0 | −6839.41625063 | −6831.35781039 |

### S1.3. Local coordinates and force checks

For atom $j$, choose the translation $\mathbf n_j\in\{-1,0,1\}^3$ that minimises the length of the Cartesian row vector $\mathbf r_{1j}=(\mathbf f_j+\mathbf n_j-\mathbf f_1)L$. Positive radial displacements point from atom 1 to this image of $j$.

**Table S4.** Six closest O atoms, ordered by distance. Each row lists the two nearest V atoms to that O after excluding site 1. The vectors $\mathbf n_j$ also fix the hopping phases in Section 2.5.

| Atom | $\mathbf n_j$ | Distance (Å) | V neighbours |
|:---|:---|---:|:---|
| O9 | $(0,0,0)$ | 1.761816 | V2, V3 |
| O68 | $(-1,0,-1)$ | 1.859859 | V88, V63 |
| O29 | $(0,0,0)$ | 1.871674 | V88, V26 |
| O22 | $(0,0,-1)$ | 2.007552 | V14, V40 |
| O35 | $(0,0,0)$ | 2.033222 | V27, V40 |
| O42 | $(0,0,-1)$ | 2.050875 | V87, V38 |

The dimer partner (V88) is the nearest metal neighbour at 2.6542 Å, with $\mathbf n_{88}=(-1,0,-1)$. It shares O68 and O29 with site 1. The V group in Sections 3.3–3.5 contains all ten distinct V atoms in Table S4, in order of increasing atom index (V2, V3, V14, V26, V27, V38, V40, V63, V87 and V88). We counted V40 and the dimer partner once each, even though each shares two O neighbours with site 1. Within each group we used increasing atom index and Cartesian order $x,y,z$ within each atom.

To construct breathing, assign each O in Table S4 its outward unit vector and set all other displacements to zero. Subtract the mean displacement of site 1 and the six O atoms from these seven sites only. Normalise the resulting vector to unit Euclidean length. For equalization, reverse the three long-bond directions in the initial assignment, remove the same seven-site translation using the new mean, then subtract the component parallel to normalised breathing and normalise. For the pair stretch assign $-\hat{\mathbf r}_{1,88}/\sqrt 2$ to site 1 and $+\hat{\mathbf r}_{1,88}/\sqrt 2$ to the dimer partner, with all other entries zero. Its scalar products with breathing and equalization are $-0.0080$ and $+0.1340$, respectively. We retained these overlaps.

Read the 96 total-force rows following the final `Forces acting on atoms` heading in each converged output. Multiply the values in Ry/bohr by $13.605693122994/0.529177210903$ to obtain eV/Å. At fixed $U$ and electron count $N$, define $\mathbf K_X=\mathbf F(X,N)-\mathbf F(\mathrm P,N)$ for $X=\mathrm W,\mathrm{Mo}$. Use all 288 Cartesian entries for the norms and cosine, and take the dot product of $\mathbf K_{\mathrm W}-\mathbf K_{\mathrm{Mo}}$ with each of the three unit vectors above.

**Table S5.** Checks for Section 3.1. The first three force columns give the W minus Mo differences in the force components along the three coordinates. All force components and norms are in eV/Å. The cosine compares the two substitution forces.

| $U$ (eV) | $N$ | Breathing | Equalization | Pair stretch | $\lVert\mathbf K_{\mathrm W}\rVert$ | $\lVert\mathbf K_{\mathrm{Mo}}\rVert$ | Cosine |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 800 | −1.0165 | +0.5838 | +1.0519 | 5.532 | 4.737 | 0.930 |
| 0 | 801 | −1.0200 | +0.5846 | +1.0112 | 5.535 | 4.765 | 0.932 |
| 3.4 | 800 | −0.5037 | +0.6155 | +0.6797 | 5.769 | 4.517 | 0.970 |
| 3.4 | 801 | −0.9945 | +0.5275 | +0.7549 | 5.777 | 4.600 | 0.955 |


### S1.4. Checks on the reference structure

**Second M1 geometry.** We used the 300 K structure in [Tables S2–S3 of Ref. 43](https://www.rsc.org/suppdata/d5/sc/d5sc04769b/d5sc04769b1.pdf). After shifting the conventional origin by $(0,0,1/2)$, we matched the sites and rebuilt the three unit vectors. The W801 minus Mo801 differences at $U=3.4$ eV were −0.959, +0.509 and +0.686 eV/Å for breathing, equalization and pair stretching, respectively. We did not repeat the orbital perturbations at this geometry.

**Numerical sensitivity.** For each row of Table S5 we recomputed the W substitution force on an unshifted $4\times4\times4$ mesh. Pair stretching at $U=0$ and 800 electrons showed the largest absolute change (0.0168 eV/Å). For W801 and P801 at $U=0$ on the original $3\times3\times3$ mesh, raising the wavefunction and charge-density cutoffs from 96 and 768 Ry to 120 and 960 Ry changed the W substitution force by 0.0194 eV/Å in norm. These checks do not establish convergence for Mo or for the perturbation responses.

**Relaxed M1 distances (Å).** At one dopant per 32 metal sites, we used CONTCAR files 63582291 (W) and 63582555 (Mo) from [dataset version 1](https://doi.org/10.6084/m9.figshare.31971567.v1) (Refs. 44–45). Searches over 27 and 125 periodic images gave the same six nearest oxygen neighbours.

| Dopant | Three shortest M–O | Three longest M–O | Mean of six | Long–short gap |
|---|---|---|---:|---:|
| W | 1.868219, 1.914059, 1.921490 | 2.002837, 2.013132, 2.031499 | $1.9585$ | $0.1146$ |
| Mo | 1.886880, 1.935180, 1.944208 | 2.041030, 2.043510, 2.049225 | $1.9833$ | $0.1225$ |

The mean and the difference between the means of the two groups use unrounded distances. The numerical uncertainty in the 0.0079 Å difference between gaps is unknown. Along the metal chain, the long and short dopant–V distances differed by 0.542 Å for W and 0.611 Å for Mo.
