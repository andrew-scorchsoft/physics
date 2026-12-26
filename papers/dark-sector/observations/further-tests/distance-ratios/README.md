# A BAO test of the strong-lens distance degeneracy

The time-delay calculation in the neighbouring lenses study uses dimensionless comoving distance r=H₀D_M/c in a flat geometry. Adding gamma to 1/r leaves all inverse time-delay differences unchanged at fixed H₀ and reference matter density. The corresponding transverse distance is r/(1+γr). The radial distance becomes 1/[E(1+γr)²]. Thus the transverse-to-radial Alcock–Paczyński ratio gains a factor 1+γr even though the delays are unchanged. The fractional-linear lensing distance transformation has prior art in Bernstein (2006), equation 32, https://doi.org/10.1086/498079.

We tested the sibling study's preselected γ=0.2 with the DESI DR2 13-component BAO vector and full covariance. Data are from CobayaSampler/bao_data commit bb0c1c9009dc76d1391300e169e8df38fd1096db, desi_bao_dr2/desi_gaussian_bao_ALL_GCcomb_{mean,cov}.txt. See DESI, arXiv:2503.14738, https://arxiv.org/html/2503.14738v2. We profiled the ruler amplitude A=c/(H₀r_d) analytically. All comparisons are against γ=0 with the same data, parameters and nuisance treatment. Fits with freely varied reference Ωm use the interval [0.05,0.8]. This is the matter fraction of the comparison background. It does not measure the true split between the coupled fields.

| Test | Reference Ωm | χ² at γ=0 | χ² at γ=0.2 | Difference |
| --- | --- | ---: | ---: | ---: |
| All BAO bins | Fixed at 0.297462, as in the six-lens example | 10.271 | 1137.979 | 1127.708 |
| All BAO bins | Refitted at each γ | 10.271 | 22.017 | 11.746 |
| Without z=2.33 | Refitted at each γ | 10.176 | 11.305 | 1.129 |

The freely refitted γ=0.2 background has reference Ωm=0.0682, a different model from the illustrative H0LiCOW fit with fixed Ωm. It cannot inherit that original lens fit. Geometry powerful enough to evade one observable can still fare poorly against a second. These are fixed-template likelihood differences; do not combine the reported BAO likelihoods with one another. A signed mathematical sensitivity scan is included in the CSV. Its one-unit intervals are local connected profile intervals for the signed kinematic template, not confidence bounds on every possible scalar model.

Run `python test_distance.py` to recreate the CSV and `python verify_distance.py` for a separate integration and two-parameter minimisation. Requires NumPy and SciPy. The primary script checks the published flat reference solution and the inverse-distance identity.
