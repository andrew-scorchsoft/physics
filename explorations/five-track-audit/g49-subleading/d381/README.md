# D381 · What fixes the D3 instanton measure and its first photon momentum correction?

31 December 2026 · Andrew Ward's question, calculations and checks by OpenAI Codex. **Partial physical result.** The charge dependence of one actual on-shell pole is fixed. A boundary formula on the real supersymmetric matrix cycle selects exactly its separated quadratic source. The last step to a local four-photon coefficient requires a signed Ward and source match. No specialist has checked these notes.

## What can be used now

**A physical calibration.** Insert four bulk gravitons and two D3 photons of the same active helicity. Take the pole carrying the four bulk momenta, then take that exchanged momentum soft. In string units the labelled residue per leading pure charge-k $R^4$ amplitude and per $F_1^-\cdot F_2^-$ is
\[
 4\pi k\kappa^2 y=256\pi^8 k g_B\alpha'^4,\qquad y=\operatorname{Im}\tau=1/g_B .
\]
[CHANNEL](CHANNEL.md) gives real on-shell kinematics, the bulk and D3 soft-theorem inputs and an independent cylinder calculation valid at every positive transverse distance. The canonical background response is $32\pi^5 k g_B\alpha'^4(F^-)^2/d^4$ in the logarithm. Its Taylor continuation to the triplet Fourier source is $-k|\eta|^2/|x|^4$ in matrix units. This fixes the sign, charge and absolute coefficient needed on the separated end. It does not decide how many times the physical relative cycle contains that end.

**A real integral.** At every fixed positive k, [SURFACE](SURFACE.md) gives the unnormalised marked density at trace triplet T on the undeformed real H1 plane. For any spin axis n,
\[
 I[Y_n\mid T]_{\rm raw}=\frac{\pi^2}{64}(64\pi^2)^k U_k^{\rm pure}|T|.
\]
Here the density is before convolution with the normalised trace Gaussian. $Y_n$ includes the joined disk and the two distinct relative translations, with their full rotation tensor. $U_k^{\rm pure}$ is the pure traceless ten-matrix integral in the stated measure. The proof transfers eight odd trace generators and isolates a single transverse shell. The mean-position volume, eight odd rows and the cylinder multiplicity give $k^3 k^{-4}k=1$. Split ends are estimated separately. No residue contour or modular function enters.

[REAL-IKKT](REAL-IKKT.md) combines this result with the positive-level normal tube of [G49](../../g49-all-k/PROOF.md) and weighted Euler integral of [D371](../d371/GEOMETRY.md). It recovers the **known** divisor sum $U_k^{\rm pure}/L_k=\sigma_{-2}(k)$ directly on the Hermitian plane, with the analytic dependencies listed there. Conversely an independent pure integral can calibrate the marked D3 moment. These are opposite uses of one identity. [NORMALISATION](NORMALISATION.md) gives the conversion to Sen. [PURE-TWO](PURE-TWO.md) evaluates the actual signed charge-two Pfaffian and Gram integral without a quotient or residue.

**Follow-up on 1 January 2027.** [THREE-BULK](THREE-BULK.md) and [THREE-OPEN](THREE-OPEN.md) give a conditional on-shell determination of the D3 $D^2R^2$ and $D^4RF^2$ terms in their own disk units from the bulk $R^4$ coefficient in sphere units. Two homogeneous solutions survive the open residues. The collinear little group removes both. The resulting $b_2=4\pi\sqrt k\,\sigma_{-2}(k)$ uses Sen's leading pure input. See [THREE-CUTS](THREE-CUTS.md) for the massless locality and threshold assumptions. Review of those assumptions is incomplete. The four-photon transfer below remains conditional.

**A second, local test.** The one-bulk scalar and two-photon amplitude has two protected coefficients. Define $b_1,b_2$ by its leading positive-charge terms $t_E^2 b_1+t_E^3 b_2$ relative to the elementary vertex after removing the classical exponential. In [MIXED](MIXED.md), $t_E=\alpha' P_\perp^2/(2\sqrt y)$. Under the common integrated source and finite Ward tests the four-photon coefficients in the table below are $b_1/\pi$ and $b_2/(4\pi)$. This works without choosing an absolute multiplicity and without assuming a modular completion for the photons. The independent optional calibration uses LSWY's equation and duality for the mixed vertex. The scalar disk contributes as much as the photon pair. Its two trace-weighted pieces give $4/3-1/3=1$ in units of the photon-pair slope H.

## Conditional four-photon answer

Use the [SWY v1](https://arxiv.org/pdf/2602.21281v1) (3.16) amplitude convention. Remove the tangent momentum delta and $e^{2\pi i k\tau}$. Write $\sigma_j(k)=\sum_{d\mid k}d^j$.

| Factor stripped | Remaining coefficient on matched H1 | k=1 | k=2 |
|---|---:|---:|---:|
| $4\pi^4\alpha'^4 y^{-2}\mathcal K\sum s^2$ | $\sigma_{-1}(k)$ | 1 | $3/2$ |
| $32\pi^4\alpha'^5 y^{-5/2}\mathcal K\,stu$ | $\sqrt k\,\sigma_{-2}(k)$ | 1 | $5\sqrt2/4$ |

Thus the charge-two coefficient at degree ten is $40\sqrt2\,\pi^4$ before the common dimensional factors. The answer is for fixed k. No sum over charges or complex conjugate is included.

### Discriminating tests

* [TRACE](TRACE.md) replaces the two photon slopes by a transverse mean square. If the four-open slope is F, the slope for two tangent spin-two gravitons and two photons is H and the two-graviton normal dot-product derivative is D, then $F=8H=-8D$. The normal derivative with the two photon spectators is $-2H/3$. The two traces are essential. [GRAVITONS](GRAVITONS.md) tests the odd part and the more demanding even part separately.
* [GG-ABSOLUTE](GG-ABSOLUTE.md) tests the absolute leading weight without mixed photon vertices. If the ordinary two pure disks exhaust the local spin-two answer, the lower gravitational benchmark requires $|N_2/N_1|=3/8$. Using both the printed centre power and partition count would give $1/4$. A phase cannot repair this discrepancy.
* [RAMOND](RAMOND.md) checks the printed free Gaussian and shows why pairing spectator strings cannot serve directly as a mass for every interacting string. The projected test in [PHASES](PHASES.md) preserves the unmarked limit but shifts the two slopes in ratio 6 to 1. [CONN](CONN.md) restores common modes and forms a labelled logarithm. Equal lifts cancel those shifts in the translation sector. Neither lift is identified with the physical regulator.
* [IKKT](IKKT.md) and [IKKT-TWO](IKKT-TWO.md) test a specific attempted continuation of the pure adjoint prescription. The latter gives a sharper charge-two test after doing the mixed fibre. [IKKT-ARMS](IKKT-ARMS.md) extends the obstruction to every fixed positive angle in this family at some finite charge. Other joint cycles remain open.
* [DD](DD.md) tests low-order dependence on the common odd variables. [LOCAL](LOCAL.md) controls the growing collision ball for smooth reductions with the listed disk jets. [ODD-TAIL](ODD-TAIL.md) treats the more delicate transverse square. [EXTERIOR](EXTERIOR.md) extends the estimate to separated connected hard graphs at a fixed cut. Pointwise removal of the long D3 strip fails for the isolated marked kernel. Its complementary piece restores the answer in this channel. The closed cutoff in CHANNEL has a different nonuniformity.

## What is still missing

[SUM](SUM.md) (2)–(4) give the smallest test we obtained. Once the local trees, subtractions and finite Ward transfers are transported, test a single compensated transverse moment against the shell carrying eight mean lifted fermions. Its value is fixed on real H1. The separated physical pole calibrates the kernel on this shell. It does not prove the absence of a further signed term when the full gauge quotient, propagator cuts and physical integration class are transported together. If the source conversion or the Ward transfers fail, their distinct signed errors also enter (4).

The next useful calculation is to perform that test at charge two with the same noncompact collective coordinates on both sides of the cuts. In particular one must keep a finite numerator left by any cancelled propagator, and count each retained mode once. At present there is no full proof of the two physical local coefficients. The result supplies string scattering checks, with no direct laboratory prediction.

## Checks and provenance

[Sources and comparisons](SOURCES.md) lists the primary literature and the earlier work used. The contour and force calculations were checked by different routes. Separate symbolic calculations checked the marked normalisations, spin matrices and charge-two integral. The finite scripts certify the indicated algebra and examples. The analytic estimates are written proofs with the hypotheses above, not machine-verified theorems.

Run from this directory in a checkout with Python 3, SymPy, NumPy and mpmath. Several checks import the earlier D306 or D371 code.

~~~sh
set -e
for script in check_*.py
do
    python -B "$script"
done
~~~

From the repository root also run `python tools/build.py` and `python tools/check.py`.
