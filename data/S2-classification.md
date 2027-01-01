### S2.2. Calibration and energy references

We measured the mean dopant d level relative to the maximum of band 400 over 27 k points and to the mean of the six apical O 2p levels. The W800 minus Mo800 differences in $L_v=\epsilon_d-E_{\rm VBM}$ and $L_p=\epsilon_d-\epsilon_p$ were +0.51271901 and +0.61704765 eV. We reversed the signs for W and chose the ortho-atomic shifts closest to $\bar\rho=1$, preferring the larger magnitude in a tie.

**Calibration.** In the metallic 12-atom Mo cell ($6\times6\times6$ mesh), we referenced the d level to the mean 2p level of O sites 5 and 9. A $+0.50$ eV step raised $L_p$ by $0.15348845$ eV with the ortho-atomic projector and $0.15592898$ eV with the atomic projector. Their ratio, $0.98434849$, agreed within 10% with the ratio before O referencing ($0.91099492$).

We multiplied both second-stage shifts by 0.98434849 and rounded to the nearest 0.05 eV.

### S2.4. Numerical checks and level and force changes

**Force derivative.** For two directions $d$ at k points 1, 14 and 27 we checked $f=\mathbf F^{\rm dir}\cdot d$ against the negative central difference of the field energy (Richardson extrapolation, $h=10^{-3}$ bohr and $h/2$). We required $|f|\geq10^{-6}$ Ry/bohr and relative error $\leq10^{-5}$ (Section S3.4). The Hamiltonian tolerance was $10^{-8}$ Ry in Frobenius norm.

**Self-consistency.** Updating or freezing the V Hubbard potential in the 12-atom cell gave response norms of 0.256221 and 0.215966 eV/Å (cosine 0.978661). The norm of their difference was 24.63% of the self-consistent norm. At $\alpha=10^{-6}$ eV the largest atomic force changes were $1.85\times10^{-5}$ and $1.77\times10^{-5}$ eV/Å for Mo800 and W800. The classifications were unchanged.

**Electronic state.** We required an SCF correction $\leq0.005$ eV/Å, gap $\geq0.2$ eV and no per-spin occupation in $(0.01,0.99)$. Maximum allowed changes were $5\times10^{-4}$ electrons in total and $0.1$ electron in the 3d occupation trace at each V site.

Changes refer to the same unshifted cell. Applied shifts, level changes and gaps are in eV. The total force changes are in eV/Å for breathing ($B$), bond-length equalization ($E$) and pair stretching ($P$). Gaps use the printed edges of bands 400 and 401.

| Cell | Projector | Applied | $\Delta L_v$ | $\Delta L_p$ | $\Delta F_B$ | $\Delta F_E$ | $\Delta F_P$ | Gap |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| Mo800 | ortho-atomic | $+0.50$ | $+0.140082$ | $+0.158795$ | $-0.122734$ | $+0.004190$ | $+0.094367$ | $0.3141$ |
| Mo800 | ortho-atomic | $+1.90$ | $+0.546666$ | $+0.615152$ | $-0.405875$ | $+0.024847$ | $+0.378630$ | $0.3807$ |
| W800 | ortho-atomic | $-0.50$ | $-0.163318$ | $-0.181217$ | $+0.094198$ | $-0.013152$ | $-0.126894$ | $0.4212$ |
| W800 | ortho-atomic | $-1.65$ | $-0.530338$ | $-0.589881$ | $+0.358726$ | $-0.033850$ | $-0.393370$ | $0.3696$ |
| Mo800 | atomic | $+1.85$ | $+0.590756$ | $+0.589613$ | $+1.641241$ | $+0.324052$ | $+0.471064$ | $0.3159$ |
| W800 | atomic | $-1.60$ | $-0.563933$ | $-0.569332$ | $-1.442715$ | $-0.295251$ | $-0.443745$ | $0.4137$ |

### S2.5. Classification of the ortho-atomic shifts

The three signed denominators for Mo were $(-0.50369940,+0.61553627,+0.67969660)$ eV/Å for octahedral breathing, bond-length equalization and metal-pair stretching, respectively. Reverse all three signs for W. For a denominator $T$, set $\tau=\Delta F/T$ and $\sigma_\tau=\sigma_R/|T|$. We used $\sigma_R=\max(0.020\ {\rm eV/Å},\sqrt{2}\,c_{\max})$, where $c_{\max}$ is the largest total SCF correction for that dopant among the unperturbed and both shifted calculations. The $0.020$ eV/Å floor applied throughout. Its choice was guided by the largest change in the W substitution force components on refining the k mesh ($0.0168$ eV/Å, Section S1.4). These are numerical margins.

We classified each coordinate in the following order using $I=[\tau-2\sigma_\tau,\tau+2\sigma_\tau]$.

1. If $I$ lies strictly inside $(-0.10,+0.10)$, the response is negligible.
2. Otherwise, a positive lower endpoint means motion towards the other dopant and a negative upper endpoint means motion away.
3. Any remaining interval is unresolved.

For each direction we required $\rho_{\min}\geq0.20$. An away response on any coordinate took precedence. With no away response, an unresolved coordinate left the test inconclusive. This was the outcome for both dopants because of equalization. If all coordinates were towards, we tested the intervals divided by $r=1,\rho_{\min},\rho_{\max}$ in turn. A lower endpoint above 1.5 on any coordinate indicated overshoot. Otherwise, we asked whether the shift closed at least half the initial breathing force difference. This required the entire breathing interval to lie at or above 0.5. An interval strictly below 0.5 indicated a below-half response. Straddling the threshold or a disagreement between normalisations left the test inconclusive.

For two strengths with magnitude ratio $k=|\alpha_{\rm high}/\alpha_{\rm low}|$, we checked $|\Delta F_{\rm high}-k\Delta F_{\rm low}|\leq\max(0.2|\Delta F_{\rm high}|,2\sigma_R)$. A below-half classification required this check for breathing. A negligible response on all three coordinates required it for all three and negligible intervals under all three normalisations. A mixture of negligible and towards responses was classified as partial. The two-strength check concerns the ALPHA series only.

