## S6. Finite perturbations and the reconstruction error

### S6.1. The operator represented by the twelve perturbations

We consider the Mo800 comparison in Sections 3.4 and 4.3 at the fixed geometry of Section S1. All matrices below describe additions to the same reference Hamiltonian. Define

$$
C_0=\frac{C_++C_-}{2}=\begin{pmatrix}A&0\\0&D\end{pmatrix},
\qquad
X_B=\frac{C_+-C_-}{2}=\begin{pmatrix}0&B\\B^\dagger&0\end{pmatrix}.
$$

The reversal changes only the added Mo–O couplings. The original hopping remains in the reference Hamiltonian.

Use $i=(j,\mu)$ to label one O neighbour and one orbital set, $\mu=2p$ or $2s$. Write $H_i=\Delta H_{j\mu}$ for the full Hermitian test perturbation of Section 2.5, including its $+0.10$ eV step. We use the real inner product

$$
\langle U,V\rangle
=\sum_{\mathbf k} w_{\mathbf k}\,\operatorname{Re}\operatorname{Tr}
\left[U(\mathbf k)^\dagger V(\mathbf k)\right].
$$

Each $H_i$ occupies a different pair of conjugate blocks, so the twelve matrices are mutually orthogonal, with $\langle H_i,H_i\rangle=\delta^2$. The coefficients in Table S3.2 are therefore

$$
w_i=\frac{\langle H_i,X_B\rangle}{\langle H_i,H_i\rangle}
=\frac{b_{j\mu}}{\delta},\qquad
X_{12}=\sum_i w_i H_i,\qquad E=X_B-X_{12}.
$$

The remainder $E$ is orthogonal to every $H_i$. Both $X_{12}$ and $E$ contain only Mo–O terms and their Hermitian conjugates. The full Hermitian matrix has twice the squared norm of its rectangular Mo–O block, so this factor cancels in the fraction represented. Using the weights in Section S4.3 gives $\|X_{12}\|^2/\|X_B\|^2=0.93956$, compared with $0.49965$ for 2p alone. These fractions measure the representation of the applied potential. They do not quantify the chemical bonding contribution of each orbital or bound the error in the forces.

### S6.2. Exact identity at finite strength

For a given atom group $G$, write $F(X)=\Pi_G^\perp\mathbf R_G(X)$, where $\mathbf R_G$ is the change in the residual force $\mathbf F^{\rm tot}-\mathbf F^{\rm Hub}-\mathbf F^{\rm dir}$ relative to unperturbed Mo800. Thus $F(0)=0$. We hold the linear projection $\Pi_G^\perp$ of Section 2.4 fixed for the entire comparison. The response $F$ can be nonlinear. Setting $\Pi_G^\perp$ to the identity gives the comparison before removal of the uniform shift component.

The measured target and the reconstruction are

$$
\mathbf y=\frac{F(C_0+X_B)-F(C_0-X_B)}{2},
\qquad
\mathbf p=\sum_i w_i F(H_i).
$$

Assume that the same self-consistent solution branch defines a continuously differentiable map $F$ on an open neighbourhood of the line segments below. Let $DF(Z)[U]$ denote its derivative at $Z$ in direction $U$. Averaging derivatives along the reversal path and the single-bond paths gives two types of linear map.

$$
\begin{aligned}
\overline J[U]&=\frac12\int_{-1}^{1} DF(C_0+sX_B)[U]\,ds,\\
J_i[U]&=\int_0^1 DF(sH_i)[U]\,ds .
\end{aligned}
$$

The fundamental theorem of calculus gives $\mathbf y=\overline J[X_B]$ and $F(H_i)=J_i[H_i]$. Substituting the decomposition of $X_B$ yields

$$
\boxed{\displaystyle
\mathbf y-\mathbf p=
\overline J[E]+\sum_i w_i\big(\overline J-J_i\big)[H_i].
}
$$

The first term applies the derivative averaged along the full reversal path to the omitted operator. The sum compares the response along that path with the responses along the twelve separate paths starting at zero. These vectors can reinforce or cancel one another. In particular, $\overline J$ itself depends on the full $X_B$, including $E$. The split depends on the paths chosen. It gives no unique attribution of the norm deficit to $E$ or to nonlinearity.

The identity requires more information than the endpoint calculations provide. We have neither evaluated the derivatives along the paths nor established that a single smooth branch connects the endpoints. The measured half-difference and weighted sum remain defined without that assumption.

### S6.3. What survives the sign reversal

To compare the two constructions near zero perturbation, scale **all** added matrices by the same dimensionless $t$, holding the weights and the force projection fixed. Define

$$
\begin{aligned}
\mathbf y(t)&=\tfrac12\left[F(tC_0+tX_B)-F(tC_0-tX_B)\right],\\
\mathbf p(t)&=\sum_i w_i F(tH_i).
\end{aligned}
$$

Here $t$ scales the common blocks as well as the couplings. In contrast, the integral over $s$ in Section S6.2 holds $C_0$ fixed. Let $L=DF(0)$ and let $K=D^2F(0)$ be the symmetric bilinear second derivative. If $F$ is three times continuously differentiable near zero, Taylor expansion gives

$$
\begin{aligned}
\mathbf y(t)&=tL[X_B]+t^2K[C_0,X_B]+O(t^3),\\
\mathbf p(t)&=tL[X_{12}]+\tfrac12t^2\sum_i w_i K[H_i,H_i]+O(t^3),\\
\mathbf y(t)-\mathbf p(t)
&=tL[E]+t^2\left(K[C_0,X_B]
-\tfrac12\sum_i w_i K[H_i,H_i]\right)+O(t^3).
\end{aligned}
$$

In the half-difference, $K[C_0,C_0]$ and $K[X_B,X_B]$ cancel. The mixed term $K[C_0,X_B]$ changes sign under $X_B\to-X_B$ and survives, even though it is second order in $t$. Each one-sided probe retains its own quadratic term. At third order the target can also contain terms involving more than one hopping direction. For example, a contribution proportional to $x_i^2x_j$ for $i\ne j$, with $x_i$ and $x_j$ the two hopping amplitudes, vanishes in every single-direction test but changes sign when both amplitudes reverse. Testing each bond separately cannot exclude such terms.

The expansion describes the limit $t\to0$. We have no bound on the higher orders at the calculated strength $t=1$. Neither the derivative identity nor the fraction of the operator norm represented predicts the observed cosine.

### S6.4. Direction, magnitude and assignment of the weights

Run `python -B patterns.py` in this directory to reproduce Tables S6.1–S6.5 from [Section S4](S4-replay.md), [W800-local.csv](W800-local.csv) and [weights.json](weights.json). The [reader](patterns.py) uses the same force definitions and units as [replay.py](replay.py). See the PDF for Sections S6.6–S6.7 and the README for their replay commands.

The main figures and tables use the six O atoms and **all ten V atoms** sharing at least one of these O neighbours with Mo. We also report the original nine V atoms (the same group without the dimer partner (V88)) and all 31 V atoms (sites $j=i+12n$ with $i=1,\dots,4$ and $n=0,\dots,7$, excluding Mo at $j=1$). These three V groups are nested. We selected the ten- and 31-site comparisons after inspecting the original results (Section S3.4).

For each group, concatenate the Cartesian triples in increasing site order. Form the uniform Mo 4d shift response $\mathbf r_G$ for **that group** as in Section S3.3. In the rows marked *Removed*, subtract the component along $\mathbf r_G$ from both the half-difference and the weighted sum. This removes one direction from a space of 18, 27, 30 or 93 components. Changing the atom list changes the projection even at sites common to both lists. In the rows marked *Retained*, omit this subtraction. Both comparisons use the same residual forces.

For nonzero target and reconstruction vectors, let $r=\|\mathbf p\|/\|\mathbf y\|$ and $c=\mathbf y\cdot\mathbf p/(\|\mathbf y\|\|\mathbf p\|)$. For any real scale factor $s$,

$$
\frac{\|\mathbf y-s\mathbf p\|^2}{\|\mathbf y\|^2}
=(sr-c)^2+1-c^2 .
$$

The minimum $1-c^2$ permits one scale factor per atom group. We report the minimising scale $s_G=c/r$ as a diagnostic and evaluate the error at $s=1$.

**Table S6.1.** Odd residual response in Mo800. The 2p sum uses six terms and the 2p + 2s sum uses twelve. Error denotes the unscaled relative squared error.

| Group | O orbitals | Uniform shift component | Cosine | $s_G$ | Norm ratio | Error |
|---|---|---|---:|---:|---:|---:|
| Six O | 2p | Retained | 0.932159 | 0.553680 | 1.683570 | 0.695700 |
| Six O | 2p | Removed | 0.951774 | 0.821285 | 1.158884 | 0.137020 |
| Six O | 2p + 2s | Retained | 0.995215 | 1.207749 | 0.824025 | 0.038853 |
| Six O | 2p + 2s | Removed | 0.992686 | 1.245063 | 0.797298 | 0.052751 |
| Nine V | 2p | Retained | 0.976492 | 1.096397 | 0.890638 | 0.053834 |
| Nine V | 2p | Removed | 0.933786 | 0.931468 | 1.002489 | 0.132763 |
| Nine V | 2p + 2s | Retained | 0.998007 | 1.125182 | 0.886974 | 0.016310 |
| Nine V | 2p + 2s | Removed | 0.993002 | 1.149776 | 0.863648 | 0.030680 |
| Ten V | 2p | Retained | 0.987998 | 1.184304 | 0.834244 | 0.047500 |
| Ten V | 2p | Removed | 0.946899 | 0.957376 | 0.989057 | 0.105159 |
| Ten V | 2p + 2s | Retained | 0.997699 | 1.194252 | 0.835418 | 0.030932 |
| Ten V | 2p + 2s | Removed | 0.990084 | 1.083599 | 0.913700 | 0.025567 |
| All 31 V | 2p | Retained | 0.987048 | 1.175995 | 0.839330 | 0.047557 |
| All 31 V | 2p | Removed | 0.939877 | 0.945508 | 0.994044 | 0.119566 |
| All 31 V | 2p + 2s | Retained | 0.997262 | 1.196305 | 0.833619 | 0.032247 |
| All 31 V | 2p + 2s | Removed | 0.986789 | 1.084520 | 0.909886 | 0.032162 |

The primary 2p test met the original criteria ($c\geq0.8$, $0.5\leq s_G\leq2.0$) for both the six O and the nine V after removal of the uniform shift component. The expanded 2p + 2s test also met these criteria for both groups. The rows with ten and 31 V show sensitivity to the atom list. They do not enter the original decision.

In a post hoc comparison we kept the two weights for each bond together and reassigned the six pairs to the six bonds in all $6!=720$ ways. We held the target, force responses, atom order and projection fixed. For each permutation $\pi$, calculate

$$
\mathbf p_\pi=\sum_{j=1}^6\sum_{\mu\in\{2p,2s\}}
w_{\pi(j),\mu} F(H_{j\mu}),
\qquad
S_\pi=1-\frac{\|\mathbf y-\mathbf p_\pi\|^2}{\|\mathbf y\|^2}.
$$

Use the full-precision `w_odd` column in [Section S4.3](S4-replay.md) and the force triples in Section S4.4. The bond order is O9, O22, O29, O35, O42, O68 for both orbital sets. Remove the uniform shift component in each group. Rank the original assignment as one plus the number of scores exceeding its score by more than $10^{-12}$. In every group only the original assignment fell within $10^{-12}$ of its score.

**Table S6.2.** Scores for all 720 assignments, including the original assignment. Higher scores indicate smaller relative squared errors.

| Group | Original | Median | Best | Original rank |
|---|---:|---:|---:|---:|
| Six O | 0.947249 | 0.812907 | 0.947868 | 7 / 720 |
| Nine V | 0.969320 | 0.729135 | 0.970987 | 8 / 720 |
| Ten V | 0.974433 | 0.706337 | 0.976766 | 8 / 720 |
| All 31 V | 0.967838 | 0.695629 | 0.970120 | 8 / 720 |

Six assignments for O and seven for each V group gave smaller errors than the assignment derived from $B$. The bonds are inequivalent, and we chose this comparison after inspecting the results. The ranks are descriptive and have no interpretation as $p$ values.

### S6.5. Sensitivity of the other comparisons to the atom list

For Section 3.3 we apply the projection in Section 2.4 separately for each dopant and group. The ratio is the projected norm of the $C_+$ response divided by that of the atomic shift. For W, subtract `W800_reference` from `W800_Cplus` in W800-local.csv. Use `u34_W800` as the reference for the atomic and ortho-atomic shifts in S4.4. For Mo, the last two columns give the norms of the projected half-difference and half-sum of the $C_+$ and $C_-$ responses.

**Table S6.3.** Local operator and atomic shift in Mo800 and W800. Mo odd and even norms are in eV/Å.

| Group | Mo cos | Mo ratio | W cos | W ratio | Mo odd | Mo even |
|---|---:|---:|---:|---:|---:|---:|
| Six O | 0.969797 | 1.098822 | 0.962959 | 1.177383 | 0.401897 | 0.048445 |
| Nine V | 0.825826 | 0.876770 | 0.858565 | 0.988301 | 0.137051 | 0.013533 |
| Ten V | 0.735330 | 0.980964 | 0.700304 | 1.065172 | 0.154796 | 0.014269 |
| All 31 V | 0.719252 | 0.977818 | 0.690779 | 1.059696 | 0.156389 | 0.015497 |

For the total-force comparison in Table S6.4 use the `w_WMo` column in Section S4.3. The target is the total W800 minus Mo800 force difference. The single-bond responses retain the Hubbard force and exclude the explicit force from the added operator. Retain all vector components. For the mean control, average the weights separately over the six 2p and six 2s terms.

**Table S6.4.** W800 minus Mo800 force comparison. The last column gives one minus the unscaled relative squared error.

| Group | Weights | Cosine | Norm ratio | $S$ |
|---|---|---:|---:|---:|
| Six O | Bond-specific | 0.766548 | 0.668609 | 0.578004 |
| Six O | Mean | 0.847615 | 0.737025 | 0.706221 |
| Nine V | Bond-specific | 0.967036 | 0.542806 | 0.755187 |
| Nine V | Mean | 0.989211 | 0.570723 | 0.803407 |
| Ten V | Bond-specific | 0.981474 | 0.502622 | 0.733993 |
| Ten V | Mean | 0.988762 | 0.511335 | 0.749714 |
| All 31 V | Bond-specific | 0.979436 | 0.496187 | 0.725765 |
| All 31 V | Mean | 0.986823 | 0.504829 | 0.741502 |

For the twelve-term controls in Section 3.4 return to the odd residual response with the uniform shift component removed. Use the mean of each orbital set for the first two columns of results. For the sign controls, preserve the magnitudes and count cosines at least as high as the original cosine minus $10^{-12}$. Change the twelve signs independently or change both signs on each bond together. For atom shuffles, record how often the cosine falls strictly below the original value. Shuffle whole triples before removing the uniform shift component. For each alternative V list, start from the same generator state after the two oxygen blocks in Section S3.3.

**Table S6.5.** Controls for the odd response. The mean-weight error is the unscaled relative squared error.

| Group | Cosine with mean weights | Error with mean weights | Independent signs / 4096 | Paired signs / 64 | Lower after shuffle / 2000 |
|---|---:|---:|---:|---:|---:|
| Six O | 0.958564 | 0.095140 | 1 | 1 | 1997 |
| Nine V | 0.939423 | 0.163107 | 1 | 1 | 2000 |
| Ten V | 0.909730 | 0.172807 | 1 | 1 | 2000 |
| All 31 V | 0.905913 | 0.179718 | 1 | 1 | 2000 |

### S6.8. Grouping the hopping weights by bond length

Run [bond_groups.py](bond_groups.py) for Table S6.8. For each cell the target is the projected odd residual response. The script subtracts the matching reference from each single-bond force and removes the uniform shift component on the specified sites. It uses the same weights and references as the within-cell comparisons in [cross.py](cross.py). The nine-site V list excludes the dimer partner. The ten-site list includes it.

In order of increasing distance from the dopant, the oxygen sites are 9, 68, 29, 22, 35 and 42 (Table S4). Group sizes refer to consecutive bonds in this order. Average separately for each orbital channel, keeping all twelve responses. All denotes one group of six. Individual uses each bond's original weights. The errors below are percentages of the squared target norm, without rescaling.

Reassign each bond's 2p and 2s weights together. Rank is one plus the number of assignments whose fractional squared error is lower than the original by more than $10^{-12}$. Top 12 counts assignments among the best twelve preserving the three groups (9), (68, 29) and (22, 35, 42). Top 120 counts assignments among the best 120 keeping the weights of site 9 in place. The averages are separate controls and are excluded from the ranks.

**Table S6.8.** Errors (%) and assignment counts for the two cells. This comparison is post hoc.

| Cell | Sites | All | 3+3 | 1+5 | 1+2+3 | Individual | Rank | Top 12 | Top 120 |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Mo800 | 6 O | 9.51 | 4.18 | 8.24 | 5.22 | 5.28 | 7 | 8 | 60 |
| Mo800 | 9 V | 16.31 | 6.46 | 4.95 | 2.99 | 3.07 | 8 | 12 | 93 |
| Mo800 | 10 V | 17.28 | 5.07 | 7.29 | 2.43 | 2.56 | 8 | 12 | 91 |
| Mo800 | 31 V | 17.97 | 5.76 | 7.85 | 3.09 | 3.22 | 8 | 12 | 91 |
| W800 | 6 O | 10.36 | 10.10 | 11.72 | 11.59 | 11.71 | 46 | 0 | 51 |
| W800 | 9 V | 28.50 | 13.65 | 14.33 | 9.40 | 9.42 | 6 | 12 | 84 |
| W800 | 10 V | 22.85 | 18.36 | 12.42 | 13.71 | 13.40 | 2 | 7 | 120 |
| W800 | 31 V | 23.49 | 18.52 | 12.68 | 13.78 | 13.46 | 2 | 8 | 120 |


**[Electronic Fig. S6.2. Ranked assignments on the ten V atoms](Fig-S6.2.pdf).** The first 150 ranks are shown separately for Mo800 and W800. Circles preserve the three groups of sizes 1, 2 and 3. Triangles keep the shortest bond's weights but mix the other groups. Crosses move the shortest bond's weights. The vertical scales differ between panels.

We chose the 1+2+3 grouping after inspecting the Mo ranks and then tested it unchanged for W. The 1+5 comparison followed inspection of the W ranks. Of the 120 assignments keeping the shortest bond fixed, twelve preserve all three groups. On the nine V atoms excluding the dimer partner these twelve assignments ranked first through twelfth in both cells. The 1+2+3 grouping had the smallest error on those nine V atoms and the 3+3 grouping had the smallest error on the six O atoms in both cells. The comparisons use a single geometry and do not establish that bond lengths alone predict the response.


For the ten V atoms, all twelve lowest-error assignments in Mo800 preserved the groups formed by the shortest bond, the next two and the three longest ($1+2+3$). In W800, all 120 assignments keeping the shortest bond's weights in place outperformed every assignment that moved them (Electronic Fig. S6.2).

Averaging the weights within the $1+2+3$ groups separately for 2p and 2s changed the relative squared error from 2.56% to 2.43% for Mo and from 13.40% to 13.71% for W. Grouping the five longer bonds together gave 7.29% and 12.42%, respectively.

### S6.6a. Uniform d-shift component before projection

**Table S6.6a.** For the odd residual response $\mathbf x_G$ and uniform d-shift response $\mathbf r_G$, the projection removes $\beta_G\mathbf r_G$, with $\beta_G=(\mathbf x_G\cdot\mathbf r_G)/\|\mathbf r_G\|^2$. The squared cosine gives the fraction of $\|\mathbf x_G\|^2$ removed.

| Atom group | Mo800 $\beta_G$ | Mo cosine | Mo removed (%) | W800 $\beta_G$ | W cosine | W removed (%) |
|---|---:|---:|---:|---:|---:|---:|
| Dimer partner | $-0.4053$ | $-0.9993$ | 99.9 | $-0.4145$ | $-0.9992$ | 99.8 |
| Other nine V | $-0.6236$ | $-0.8523$ | 72.6 | $-0.6240$ | $-0.8692$ | 75.5 |
| All ten V | $-0.4438$ | $-0.9256$ | 85.7 | $-0.4472$ | $-0.9414$ | 88.6 |

The dimer partner accounted for 82.4% of $\|\mathbf r_G\|^2$ on the ten V atoms for Mo and 84.4% for W.
