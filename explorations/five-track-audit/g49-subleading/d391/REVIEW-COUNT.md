# Hostile review of the D0 state count

1 January 2027 · Claude, separate referee agent. Target: [REVERSE](REVERSE.md). §1 was worked out before that file was opened; §§2–5 after. No specialist has checked either. Run `python3 -B check_review_count.py` (2 s). It shares no code with the target.

**Verdict. I could not break the count. I could break the step from the count to the amplitude.** c_half = 0 stands CONDITIONALLY, but the listed conditions H1–H4 are not the right ones.

* H4 joins two separate assumptions. One of them, absolute unit weight, is what removes the fugacity.
* Read literally, H4 contradicts D379 at relative order 1/y. So a correction map between trace and amplitude is needed, and its freedom from √g is assumed, not derived.

E is still not known to vanish.

## 1. Blind results

| Question | Result |
|---|---|
| Charges at rest | On the anti-aligned D0: eight with E−M(f), eight with E+M₀. NUMERICAL, rebuilt in an 11-dimensional basis |
| Momentum P | (E−M(f))(E+M₀) = P²/(1+f²). Exactly eight null combinations at every P tested. They are U plus a multiple of Q, and are as good as U at rest |
| The broken Q | They do not rotate with f, and their norm is E+M₀ with no extra f factor. NUMERICAL |
| D0 leaving the brane (a) | At rest the gap is 2f²M₀/(1+f²). The light count is ∫d³W e^(−(W−ζ)²/2)/(2π)^(3/2) = 1 for every ζ, including 0. So the expected erf(f√b) is absent. PROVED for the light integral |
| Soft D4 photons (b) | Their continuum starts **at** the bound state for every f. There is no gap. The index argument must rest on decay at infinity, not on β→∞ |
| D0 in the full harmonic background (c) | The surface term is bounded by r⁻² or better, in R⁵ and R⁶. It vanishes. Counting |
| D0–anti-D0 pairs (d) | Gapped by about 2M₀. Paired level by level, with no special danger |
| Short β (e) | The trace does not converge absolutely below the Hagedorn length. Cancellation level by level is formal there |

*Where a half-order could come from.* The light density falls as χ⁻¹² (χ⁻²⁰ in the four-photon row). At string distance the tail is relative order y^(−3/2) (y^(−7/2)). So D0 escape at long distance cannot feed c_half. That is scaling, not a bound on the string integrand. Only order-α′ corrections inside the light region |χ|~y^(−1/4) can. For example an insertion ε|W| gives 2.553ε. It is not supersymmetric by itself. This is a toy.

*Real self-dual flux* is fine. The amplitude needs only (F·F)², a polynomial, and it is nonzero for real F in Euclidean space. Four constant photons give zero, but the θ⁸ stripped response does not.

## 2. Errors and overstatements in REVERSE

1. **The fugacity is misfiled (error).** §5 says h(y∞)=1+β/√y∞ "satisfies H4" and is removed by H1 and H3. But H4 equates the hard coefficient with the response of the *trace*. With a fugacity the hard coefficient is h times that. So it **violates H4**, and leaves H1–H3 untouched: the trace still counts 1. The missing statement is

       H0: the charge-one string functional equals the D0 supertrace with absolute weight one.

   H0 has content. h=1+c/√b is not exp(−β·constant), so no Hamiltonian reproduces it. But it is a claim about the measure to order √g, and it is not listed. The flux ratio cannot test it, since h cancels.

2. **Literal H4 contradicts D379 (missed).** REVERSE divides by the charge-one f=0 row and gets n₁=3, −1, −5. Nothing licenses that division: the amplitude is divided by the neutral Z₀, not by 𝓕(0). The absolute quartic row is

       𝓕₄/leading = 1 + 2/b + O(1/b²),     for **every** goldstino power.     PROVED (one-particle integral)

   D379 says the charge-one coefficient is exactly harmonic, so this term must be zero. Hence H0–H4 read literally and D379 are incompatible at 1+1/(πy). REVERSE mentions a possible conflict as future work, yet §0 uses D379 to pass from c_half=0 to E=0. With the divided version there is no escape either. The broken Q do not depend on f, and SOURCE's goldstino factor (4M)⁻⁴ selects n₁=3. No value of −4, 0, 4 gives zero.

   So there must be a source map 𝓡, and the honest statement is: hard coefficient = 𝓡 applied to the trace. A 1/b correction in 𝓡 is harmless here. A 1/√b correction **is** c_half. REVERSE assumes its absence without saying so.

3. **"SOURCE §§1, 3 derives this" is too strong.** SOURCE ends by listing the equality of constant-flux and hard string amplitudes as unproved. It fixes the tensor and the degree, not the relative weight of contacts between photon insertions.

4. **The gap sentence in §2 is incomplete.** "The D0 binds with a gap to escape, so β→∞ counts bound multiplets" ignores the gapless photons. H2 repairs this, but then H2 carries the count.

5. **The surface exponent R⁻⁵ is not "no expansion in α′".** It keeps only two-derivative couplings. The probe action −M₀√(1−Hv²) also has v⁴(H−1) at order 1/r³, and its completion allows λ⁶∂³H. Counting then gives R⁻². Harmonicity may remove that single term, as in [BOUNDARY](../d367/BOUNDARY.md) §1, which also quotes only a bound for nonlinear exchange. The conclusion survives. The exponent is not established.

6. **H2 for photons and bulk particles is only counting.** The S-matrix commutes with the charges, but the charges depend on the direction of the momentum. So paired energies do not by themselves give equal phase shifts. Pioline's four-charge model, which REVERSE quotes, is exactly that case. I agree with the sign of the exponents and could not find a marginal channel.

7. **I(f)=1 at P=0 is used at all P.** True if H2 holds at every P. It should be said.

## 3. The identification, point by point

| Worry | Finding |
|---|---|
| Reducible graphs | The two-photon charge-one vertex on an external leg carries (k²)² against one pole, so it drops. I agree with SOURCE §3. Effective-theory argument |
| Photon loops on the vertex | The possible charge-one cuts start above degree eight. No logarithm found |
| 1/Z₀(F) | Safe. It is charge zero, with integer powers |
| Flux or field strength | F→F+cF³ moves only the 1/b term. It cannot create a half-order |
| Small F against hard momenta | Derivatives at f=0 commute with the light integral, although the gap closes: the four-photon tail is χ⁻²⁰. For the full trace this is assumed |
| Circle to infinity | At fixed y it means β→0 and g_A→0. If each coefficient is analytic in β/l_s, its vanishing for long β continues. That is H1 |
| Contacts of two or more photons at one worldline time | **Not controlled.** This is 𝓡 |

## 4. Is there a physical model with a half-order?

None found with the right charges and asymptotics, and here is why. Changing β moves the trace only through the flux at infinity, which needs all eight relative λ. With a tail 1/r³ in R⁵ every route decays. An odd function of f√b needs a marginal tail, as with four charges in R³. An extra b^(−1/2) needs a length surviving at infinity, and decaying tails leave none. So a D0–D4 *Hamiltonian* counterexample would have to evade H2 or H3. This is an argument from counting, not a theorem.

Outside the Hamiltonian class there are two, both abstract: the fugacity (violates H0) and a √g contact in 𝓡. Both respect supersymmetry and the count. Neither is known to occur in string theory.

## 5. Minimal honest conditions, and circularity

* **C0.** String functional = supertrace with unit weight, for a long dual circle.
* **C1.** The value continues analytically to the short circle at fixed y.
* **C2.** No surface term from any channel, at every P, uniformly as f→0.
* **C3.** One bound multiplet with the BPS mass.
* **C4.** The map 𝓡 from constant flux to the hard coefficient has no relative √g term.

Under C0–C4, c_half = 0. C1–C3 do not assume the answer. They are ordinary statements about states, and they do real work on the constant-flux functional. C0 assumes the absolute weight but follows if perturbative T-duality holds with one exact measure. **C4 is the answer moved to another place.** It is not equivalent to c_half=0 by itself, but given C0–C3 it is: then the relative √g term of 𝓡 *equals* c_half. It plays the part that input I4 (integer powers) plays in [PROOF](../d367/PROOF.md).

So REVERSE reduces the question to a contact calculation. That is useful. It is not independent evidence that E vanishes. REVERSE's headline should say C4, and should drop "E = 0 through D379" until the 1/b mismatch is resolved.

**Strongest objection to this review.** The 1/b clash assumes D379, which is itself conditional, and the one-particle integral. If D379 fails at 1/y, literal H4 is not excluded.

**Next.** Derive 𝓡 for the bound D0: four photon superfields inserted on a moving BPS state, with contacts. Demand that it turn 1+2/b into 1. The same calculation shows directly whether a 1/√b contact exists. A two-vertex covariant loop of the same particle already gives exactly e^(−b) ([check](check_review_count.py) §5), so a map that removes 1/b is plausible.

**What this leaves open.** Does the photon–photon contact on the bound D0 depend on the relative wave function at order √g? If not, C4 holds and only C0–C3 remain.
