# D308 complementary specialist ledger: the leading G49 coefficient

31 December 2026 · Independent OpenAI Dot read of primary sources and exact arithmetic. Scope: the *leading* fixed-charge amplitude, not D315's subleading physical-source/BV problem. The aim is to give the authors a precise internal check of their stated prescription should the more ambitious follow-up remain open. No specialist has reviewed this work; no outreach or attribution of agreement beyond the record.

## Findings in one line

**There are two independent changes, not one:** the centre-of-mass factor multiplies the printed leading amplitude by \(k\), and the *specified undeformed real-cycle integral* replaces the equivariantly regulated \(p(k)\) by \(\sigma_{-1}(k)=\sum_{d\mid k}1/d\), conditional on the H1 action and normalisation. Neither change establishes the fully global OSFT contour; neither makes an all-orders modular completion a theorem. The arithmetic prediction and the Euler/partition distinction are known; a direct all-k convergence-controlled physical matrix argument and the normalisation correction are the possible contributions.

## Source-verified claim ledger

| Claim | Status and evidence | What would a specialist do differently? |
|---|---|---|
| SWY computed single-instanton leading four-photon amplitude and printed \(p(k)/k\) for the leading kth coefficient | Established published claim. Scheinpflug, Wang & Yin, [2602.21281v1](https://arxiv.org/html/2602.21281v1), (3.16),(4.24). On 31 Dec the [arXiv record](https://arxiv.org/abs/2602.21281) shows v1 only. | The one-instanton coefficient stays fixed. |
| The explicit factor-of-k in the measure is wrong under SWY's own coordinates and gauge conventions | Direct arithmetical derivation below, already in G49. Conditional on the specified leading collective-coordinate map, but not on the localisation integral or global contour. | Correct (4.14)/(4.21) independently of the boundary issue. |
| Actual auxiliary completing-square and fourth source moment under H1 | Exact algebra; FI-independence for the undeformed real cycle is the written Theorem B, not automatic from equivariance. Sign of (4.19) does not affect even fourth moment. | Prevent one sign/phase typo from being mistaken for the numerical cause; preserve photon insertion factor. |
| \(\sigma_{-1}(k)\) as the proposed leading coefficient | KNOWN. Green & Gutperle [hep-th/0002011v2](https://arxiv.org/pdf/hep-th/0002011), (1.1–2), equals SWY's (5.5). DHK [hep-th/0011247v2](https://arxiv.org/pdf/hep-th/0011247), (1.12), already gives the resolved centred bulk integral via a boundary/index argument. | Correct prior-art attribution; not a discovery of the divisor sum. |
| \(k=2\) bulk integral = 3/2 vs full Euler = 2 | KNOWN geometric number: DHK (2.58), Eguchi–Hanson. Newer repository's finite-coupling, exact phase-dependent conditional proof is a different claim. | Recognise the boundary contribution 1/2 rather than treating 2 as the undeformed bulk. |
| Arbitrary-k real H1 integral and convergence | CONDITIONAL written proof, G49 #155 Theorems A/B and #156/157 supplements. This review checked the scope/normalisation and literature, not every multiscale estimate afresh. Prior-art search in repo is substantial, and direct new scan did not establish an independent earlier proof. Hollowood [hep-th/0202197](https://arxiv.org/abs/hep-th/0202197) (5.28) describes indirect all-k evidence. Do not assert priority. | A checkable route that does not assume Green–Gutperle's answer or the D0–D4 bound-state index. |
| Global physical OSFT measure selects exactly the real cycle with factorising unit sector multiplier | OPEN D308. SWY states Wick rotation, not proof of its complete relative-homology pushforward. D307's positive-mass criterion pertains to prescribed Euclidean integration, not automatically the true separation regulator. | Ask precisely what contour the proposed calculation evaluates; no need to wait for D315 to assess the internal discrepancy. |
| Full modular coupling or S-duality | NOT PROVED. SWY §5, especially after (5.8), still gives independent D-term freedom. Leading tower agreement does not fix higher terms. | Qualify conclusions about the GG proposal and avoid conflating this with a broad string-theory breakthrough. |

## Independent factor-of-k audit

In SWY (4.2) and (4.6) use orthonormal Hermitian generators \(T^0=\mathbf 1_k/\sqrt{k}\). With physical collective coordinates from (2.11), the trace-mode coefficient is \(\sqrt k\) times the corresponding common value, for both even and odd modes. The four bosonic brane-position variables contribute \(k^2\), the eight Grassmann common partners contribute the inverse Berezin Jacobian \(k^{-4}\), and the gauge volume in (4.6) contributes \(k^{-1/2}\). The other six transverse bosons and eight odd modes per generator remain inside the matrix integral (4.22). Thus the explicit power is

\[
 k^{4/2}k^{-8/2}k^{-1/2}=k^{-5/2},
\]

rather than \(k^{-7/2}\) in (4.14). A count with ten bosonic and sixteen Grassmann common modes would give \(k^{-7/2}\), but is not the D3 split. This is only an illustration of a possible origin of the typo, not evidence of the authors' actual reasoning.

The gauge reciprocal phase is \(i^{k^2}\) from (4.5); the Wick rotation following (4.14) gives \((-i)^{k^2-1}\). Their product is \(i\) for every integer k. The normalized imaginary auxiliary Gaussian must divide by its own zero-source value, so no raw \(i^{3k^2}\) is added. This checks the local phase, not the global multiplicity.

Write \(M^c=W^c+i\bar\eta^c_{\mu\nu}[a_\mu,a_\nu]\), \(T^c=\operatorname{Tr} M^c\) and \(C=C_{D^2}=\pi^3\tau_2\). In the corrected moment-square action and with the (4.18) Fourier source, complete the square in one component:

\[
 \frac{\operatorname{Tr} M^2}{16C}+rac{iJ}{\sqrt 2}\operatorname{Tr}M
 =\frac{\operatorname{Tr}(M+4\sqrt 2 iCJ\mathbf 1)^2}{16C}+2kCJ^2.
\]

Hence FI-independent real-cycle integration gives \(Z[J]/Z[0]=e^{-2kC J^2}\), not the positive sign in (4.19). Holomorphic continuation of the *bilinear* moment-square is required; it is not a Hermitian square. Four differentiations preserve the factor \((8kC)^2\) multiplying the three pairings, as (4.20). Thus the corrected prefactor of (4.21) is \(k^{-1/2}\), not \(k^{-3/2}\).

Define

\[
 B_k = 2^{3k^2+6k-3}\pi^{9k^2/2+2k-1}C^{3k^2/2},\quad V_k=\mathrm{Vol}(SU(k)/\mathbb Z_k),\quad X_k=\frac{\mathsf Z_k}{B_k\sqrt k V_k}.
\]

This definition strips exactly the common constants in (4.23). For the written H1 proof, \(X_k=\sigma_{-1}(k)\). With the separately corrected external prefactor, all remaining powers cancel to the SWY single-instanton kinematic coefficient, namely \(4\pi^4\alpha'^4\tau_2^{-2} K(s^2+t^2+u^2)\) times \(X_ke^{2\pi i k\tau}\). Statements comparing charge ratios here divide out these classical exponentials.

## Exact all-charge regulated diagnostic from a published theorem

This sharpens and independently checks the existing finite charge-2 regulator discrepancy, without doing a new undeformed physical integral. **Known mathematical input:** Carlsson–Okounkov, [Exts and Vertex Operators, 0801.2565v3](https://arxiv.org/pdf/0801.2565), Corollary 1 and §2.1.1, proves the generating function for equivariant twisted tangent Euler classes on the full Hilbert scheme. For \(S=\mathbb C^2\), equivariant tangent weights \(\epsilon_1,\epsilon_2\) and line-bundle twist of weight \(-m\), its exponent is

\[
 (L,K-L)-e(S) = \frac{(-m)(-\epsilon_1-\epsilon_2+m)}{\epsilon_1\epsilon_2}-1=-c,\qquad c=\frac{(\epsilon_1-m)(\epsilon_2-m)}{\epsilon_1\epsilon_2}.
\]

Their theorem therefore gives the formal full series

\[
 1+\sum_{k\ge 1}F_k(c)q^k=\prod_{n\ge1}(1-q^n)^{-c}=
 \exp\!\left(c\sum_{k\ge1}\sigma_{-1}(k)q^k\right).
\]

The BFMT 2003 paper [hep-th/0211108v4](https://arxiv.org/pdf/hep-th/0211108), (3.35–36), is the c=1 partition-number versus logarithm distinction already cited by SWY. The more general theorem above gives control of the regulator path; equivariance does not justify removal of noncompact tails.

There is an exact match of the centre factor in SWY (C.24). From (C.25), putting \(\epsilon=\epsilon_1+\epsilon_2\),

\[
 \frac{P'(0)}{Q(0)}=\frac{\epsilon(\epsilon_1-m)(\epsilon_2-m)}{\epsilon_1\epsilon_2 m(m-\epsilon)}=\frac{\epsilon c}{m(m-\epsilon)}.
\]

Consequently the factor in (C.24) is \(\frac{\epsilon}{m(m-\epsilon)}(P'(0)/Q(0))^{k-1}=(P'(0)/Q(0))^k/c\). The exponent k is precisely the full Cartan zero-weight factor, so in the standard ADHM fixed-point evaluation the centred equivariant coefficient in SWY's normalization is \(X_k^{\rm equiv}=F_k(c)/c\), continued through c=0. This holds at generic regulators under that JK prescription, not as a proof the original real path integral equals this expression.

Expanding the exponential or using logarithmic differentiation gives

\[
 kF_k(c)=c\sum_{j=1}^k\sigma_1(j)F_{k-j}(c),\qquad
 \frac{F_k(c)}{c}=\sigma_{-1}(k)+\sum_{r=2}^k\frac{c^{r-1}}{r!}\sum_{j_1+\cdots+j_r=k\atop j_i\ge1}\prod_i\sigma_{-1}(j_i).
\]

Every coefficient is positive for k≥2; in particular for real c∈[0,1] the centred regulated coefficient increases strictly from \(\sigma_{-1}(k)\) to \(p(k)\). This is not a novel identity; it is a useful direct diagnostic in SWY conventions. Sending all regulators to zero at fixed generic ratios need not pick c=1 or c=0. Both endpoints are limits of such paths, e.g. \(m/\epsilon_1\to0\) or \(m/\epsilon_1\to1\), holding the ratio \(\epsilon_2/\epsilon_1\) generic and avoiding the singular loci until the endpoint. The order in (C.27), m→0 at fixed rotations, returns the pure partition count. The log is already linear in c. It is **not** established merely by this identity that a connected free energy, nor the c→0 path, is the original real-cycle integral.

| Charge \(k\) | Printed amplitude ratio \(p(k)/k\) | Measure fix alone \(p(k)\) | Real-H1 integral and measure fix \(\sigma_{-1}(k)\) |
|---:|---:|---:|---:|
|1|1|1|1|
|2|1|2|3/2|
|3|1|3|4/3|
|4|5/4|5|7/4|
|5|7/5|7|6/5|
|6|11/6|11|2|

Examples: \(X_2(c)=3/2+c/2\); \(X_3(c)=4/3+3c/2+c^2/6\); \(X_4(c)=7/4+59c/24+3c^2/4+c^3/24\). The accompanying independent script `check_d308_specialist.py` computes tangent weights directly on Young diagrams, using exact rational arithmetic, and compares with the independently derived product recurrence through k=10 at five generic rational parameter triples including negative c and the c=1 endpoint. All passed, as did polynomial endpoint and positivity checks. The result applies to regulated arithmetic only. It makes it possible for the authors to reproduce the discrepancy without high-dimensional numerical integration or our convergence proof.

## Notebook check and source transcription

Opened [pinned notebook source](https://github.com/Yuchen-Wang-Harvard/D-instanton-on-D3/blob/9b956410b5c7a1d014a9d368849fe5583fd37fa6/D-instanton-on-D3.nb) and downloaded its public raw file at that commit. It is 13,736 lines. In lines 12010–12029, the `EADHMFund[...,6]` expression contains minus the combination `II J − Jdag IIdag`, whereas (C.8–9) gives plus. That supports earlier repository checks of an already different implementation sign. At lines 13082–90 the `Sfundorig3` mixed μwΨ piece is set to zero with an explicit comment postponing its basis matching. This is not evidence that they intentionally omitted the physical term or that their notebook evaluates the final centred integral. I read the text, not a Mathematica rerun. Keep this secondary transcription/phase issue separate from the demonstrably consequential normalization and regulator-order issues. SWY (4.9) supplies the covariant IKKT input, #156 develops the corrected disk phase/action and #157 checks local normalisation; their physical identification remains conditional on the stated conventions and global contour.

## The strongest single question if D315 does not close the subleading problem

For the *leading* SWY result, which ordinary integral/sector prescription is actually intended by (4.22): the Euclidean Hermitian matrix cycle determined by the stated Wick rotation, with a normalized auxiliary Gaussian and no additional cycles, or an originally different integration class whose pushed-forward boundary data identify a particular equivariant prescription? The mass-order and \(k\) corrections can be reproduced without asking for a new all-order string calculation. If the real cycle is the intended prescription and the leading H1 action/normalisation holds, the written proof implies the GG leading tower. If an extra cycle or a different asymptotic removal prescription is intended, the authors could specify it and test its effect on the boundary contribution. The original term can be checked within its own formal definition; global field-space identification remains a separate stronger claim. This is narrower and more valuable than a third exploratory email about subleading sectors. Send nothing now; specialist review is still needed.

## Scope of search

Read actual SWY v1 HTML including §§2,4,5, Appendix C and its arXiv version page, actual Green–Gutperle, DHK 0011247, BFMT 0211108 and Carlsson–Okounkov PDFs. Looked at direct targeted Gauss–Bonnet Hilbert-scheme / Kummer / centred Euler searches and the prior repository search (`g49-all-k/reviews/prior-work.md`), including its later Wuebben correction. Opened also Gulbrandsen, [Computing the Euler characteristic of generalized Kummer varieties](https://doi.org/10.1007/s11512-006-0032-7), Theorem 1.1, where the compact Kummer Euler characteristic k³σ₁(k) is explicitly attributed to Göttsche and proved via a Lagrangian fibration in the product-of-elliptic-curves case. This supplies the established compact ingredient of G49 Theorem A2, not the metric transgression and noncompact analogue. The closest known results describe the formula, full equivariant (or connected) Euler invariants, L² index, or QALE asymptotic geometry. This is not a fresh exhaustive novelty certification; no claim of priority. No external message or repository modification.
