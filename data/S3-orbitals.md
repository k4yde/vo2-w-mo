# S3.1. Orbital selection and hopping blocks

**Electronic Table S3.1.** The indices refer to the 576 Löwdin orbitals, starting at 1. We formed $H=Q^\dagger H_{\rm KS}Q$ for each unperturbed 800-electron cell, including the V 3d Hubbard potential. In $Q^\dagger\Phi_d$ we selected the five dopant d rows (5–9) followed by the O rows in the order below, with 2s first at each site. The last four columns give the Frobenius norms of the rectangular metal d–O hopping blocks in eV for the nearest periodic images in [Table S4](S1-structure.md).

| O site | Translation | 2s | 2p | Mo 2p | Mo 2s | W 2p | W 2s |
|---:|:---|---:|---:|---:|---:|---:|---:|
| 9 | (0,0,0) | 57 | 58–60 | 5.248466 | 5.422291 | 5.705641 | 5.881450 |
| 22 | (0,0,-1) | 133 | 134–136 | 3.596895 | 3.760142 | 3.965382 | 4.073835 |
| 29 | (0,0,0) | 185 | 186–188 | 4.495786 | 4.582100 | 4.897939 | 4.957007 |
| 35 | (0,0,0) | 209 | 210–212 | 3.458005 | 3.624716 | 3.820421 | 3.927749 |
| 42 | (0,0,-1) | 261 | 262–264 | 3.345952 | 3.585249 | 3.711834 | 3.889545 |
| 68 | (-1,0,-1) | 413 | 414–416 | 4.584304 | 4.678710 | 4.989083 | 5.063142 |

The extraction phase is $e^{-2\pi i\mathbf k\cdot\mathbf n_j}$ in fractional reciprocal coordinates. Only the lattice translation enters the exponent. We used the conjugate phase to add the perturbation. On the 27 equally weighted points of $(0,1/3,-1/3)^3$ and the 27 translations in $\{-1,0,1\}^3$, the matrix $E_{\mathbf k,\mathbf n}=e^{2\pi i\mathbf k\cdot\mathbf n}$ satisfied $\|E^\dagger E/27-I\|_{\rm F}<10^{-12}$. For each Mo800 bond the nearest image gave the largest norm for both orbital sets.

The local shift coefficients were +1.85 eV for Mo and −1.60 eV for W. On the shortest Mo–O bond the +0.10 eV 2p probe multiplied the hopping block by $1+0.10/(\sqrt{2}\times 5.248466)$. The signed amplitude of −0.41343 eV gave a weight of −4.13429 (Table S3.2). The force checks for O68 are in Section S3.4 of the PDF.


## S3.3. Removing the uniform shift and testing the weights

We concatenated Cartesian triples in site order for the six O or ten V atoms in [Table S4](S1-structure.md). For W we interpolated between the −0.50 and −1.65 eV shifts at $\bar d=-1.49604222261272$ eV. For Mo, with energies in eV,

$$
\mathbf r_G=(1-t)\mathbf R_{0.50,G}+t\mathbf R_{1.90,G},\qquad
t=\frac{1.7370629078531465-0.50}{1.90-0.50}.
$$

We applied the projection of Section 2.4 to both vectors, recomputing $\mathbf r_G$ for each alternative V group. The projection therefore changes even at sites common to two groups.

**Sign and site controls.** For Mo800 we fixed the target, $\mathbf r_G$ and weight magnitudes. We counted $c\geq c_{\rm obs}-10^{-12}$ over 64 sign choices for 2p, 4,096 for all weights and 64 for paired reversals on each bond. We also counted $c<c_{\rm obs}$ in 2,000 shuffles of Cartesian triples within each group before projection (PCG64, seed 20261210, sequence in patterns.py).

## S3.4. Analysis sequence and the O68 check

We initially tested six 2p responses on the six O atoms and the nine V atoms other than the dimer partner. We added the ten- and 31-site V groups after inspecting the results.

We specified the combined test after examining the apical bonds, with five 2p runs complete but before evaluating the six-bond sum. We saw partial sums with one through five 2s responses before adding O68 2s.

**O68 2p.** Direction 2 failed only the signal floor. After inspecting the six-bond 2p result, we allowed replacement only if the signal floor alone failed. We selected the first unused direction (3–32) with $|f|\geq10^{-5}$ Ry/bohr at the first k point and repeated the original checks at all three points.

**Table S3.3.** Mo 4d–O68 2p force check over three k points. The replacement rule was amended on 11 December 2026.

| Direction | Minimum absolute signal (Ry/bohr) | Maximum relative error | Outcome |
|---|---:|---:|---|
| 1 | $1.03433\times10^{-4}$ | $7.83\times10^{-12}$ | Pass |
| 2 | $6.72574\times10^{-7}$ | $2.97\times10^{-9}$ | Below floor |
| 3 | $5.97944\times10^{-5}$ | $3.17\times10^{-11}$ | Pass (new) |

All twelve perturbations passed under the amended rule. The forces and weights were unchanged.
