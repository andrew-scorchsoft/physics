# Log for T05-106

All entries are dated 2026-12-26, in the order they happened.

## 1. What wave 1 left

[t05-34](../../wave-1/t05-34/README.md) proved that in flat space a classical metric with finite noise, finite decoherence and exact Lorentz symmetry can't respond to a traceless conserved source. The proof uses momentum, which de Sitter space doesn't have. The scorer expected the claim to fail here, because de Sitter horizons decohere static superpositions.

## 2. Reading

Searched arXiv (its API and web search) for: classical-quantum or postquantum gravity with de Sitter; de Sitter-invariant noise or decoherence kernel; Källén-Lehmann in de Sitter, spin 2; tachyons and unitary representations of SO(4,1); shift-symmetric fields; horizon decoherence and classical gravity; conformal map, traceless conserved sources, spacelike momentum.

Opened (PDF text, the sections named):

- **2301.00026v2**, Danielson, Satishchandran, Wald. Section 4: eq (4.9), "<N> ~ m^2 d^4 T / R_H^5 (de Sitter, GR)". A held superposition decoheres at a steady rate because of the horizon. About a quantum field, not a classical metric.
- **1812.08167v3**, Bonifacio, Hinterbichler, Joyce, Rosen. Section 3.5: tachyonic fields of non-zero spin at the special masses are expected not to be unitary in de Sitter, "a result of relative signs between the helicity components". Scalars are.
- **2111.04591**, Sun. Eqs (4.55), (4.56): the invariant form on a spin-s representation has helicity weights with ratio (dual weight + l - 1)/(weight + l - 1). This gives the sign clash exactly.
- **2306.00090v5**, Loparco, Penedones, Salehi Vaziri, Sun. Two-point functions as sums over unitary representations, for quantum fields in the Bunch-Davies vacuum.
- **2203.13187v2**, **2605.05375v2**: flat only, as in wave 1.

Nobody we found joins these to a classical field's response. So the sign lemma is KNOWN and not ours.

## 3. Plan, before calculating

Idea. Traceless conserved sources don't notice a conformal rescaling, and de Sitter is conformally flat. The two flat-slicing halves of de Sitter (time eta > 0 and eta < 0) glue into one flat space. Look there for sources with no decoherence in any invariant theory ("blind" sources), and ask if they are rich enough to force a causal response to vanish.

**KT1: is there a blind source at all?** Find the helicity signs of the invariant form at decay index lambda. The idea fails if they agree for some lambda = 5/2, 7/2, ...
- Planted success: allowed masses (lambda < 1/2) must give a positive form. Scalars must not be excluded.

**KT2: is the claim false because of the horizon?** Take the graviton's own invariant kernel as decoherence. It is positive and gives static masses a non-zero rate. The registry claim dies if some *causal* response passes the trade-off with it.
- Test: a causal response must pair to zero with every blind source. Check Einstein's own retarded response.
- Planted success: the kernel itself, used as a response that isn't causal, must pair to zero and so pass.

**KT3: how big can an escape be?** For a theory living only on the expanding half, compute the decoherence of a wave packet of wavenumber k against H/k.
- Failing looks like: suppression by a power of H/k only.

## 4. Kill test outcomes (`scripts/verify.py`)

- **KT1: blind sources exist.** At lambda = 5/2, 7/2, 9/2 the only invariant form has helicity weights of clashing sign, by two methods (exact Ward identity, and a Fourier transform). The planted case lambda = 0.3 came out positive.
- **KT2: the claim survives the horizon.** The graviton's invariant kernel gives zero on every blind source tried, to 1e-28. It isn't zero on a source that oscillates faster than k. Einstein's causal response isn't zero on blind sources, so it fails the trade-off with any finite noise. The planted non-causal response passes.
- **KT3: suppression is exponential**, amplitude like exp(-k/2H), for three field masses. Not a power.
- **Published result reproduced.** The tidal noise on a geodesic is flat at zero frequency, which gives the H^5 growth of eq (4.9) in 2301.00026. We reproduced the scaling, not a coefficient (they give an estimate).

**False alarms on the way.** The first run had 9 failures. All were numerical: integrals cut off at eta = 60, a planted packet too narrow, and a Hankel function losing digits. One check also asked for a clash at the wrong helicity for lambda = 1 (there it is helicity 0 that clashes). Sloping the contour and using the K function fixed them. No claim changed.

## 5. What changed in the target

- The scorer was right that positive invariant kernels see static masses, and wrong that this breaks the claim. Decoherence is allowed. A *causal* response isn't.
- The response needn't share the symmetry. I had expected a non-invariant response to be an easy counterexample, by counting: each harmonic on the closed three-sphere has only finitely many blind sources. That count misses that the past of a small device never covers the whole sphere. See DEAD-ENDS.md.
- A theory living only on the expanding half isn't covered by the exact theorem: the blind sources need both halves. There we only have the exponential bound.

## 6. A gap in my own proof

The first draft of step 2 used a potential obtained by dividing by k^2. Near eta = 0 it is two powers of eta too big for the bound in step 3, so the sum over regions would diverge. Replaced by an electric potential integrated up from eta = 0 (checked with computer algebra), plus a line in Lemma 1 showing that the answer depends on the source only.

## 7. A test that doesn't use blind sources (`scripts/least_noise.py`)

At one wavenumber, take decoherence from the graviton plus 97 massive fields, and compute the least metric noise that allows a given response. Two responses that aren't causal settle at a finite noise (1.25). Three causal ones, Einstein's included, grow about 100 times for every 100-fold cut in the regulator, so they need infinite noise. This agrees with the theorem. My first version weighted heavy fields exponentially by mistake. The power-law weight in the final version gives the same verdict.

## 8. A stronger statement, thanks to a sister folder

[break-t05-34](../break-t05-34/README.md) removed the finite-noise assumption in flat space by letting a later source undo the lost coherence. My step from blind sources to "no response" is just what that argument needs in de Sitter space. So Theorem 1 now covers every record, with any noise and any (even non-linear) response. The idea is theirs. Checked: the argument uses only causality, the bound on decoherence, and the key proposition.

Also corrected a sign: with this signature the contracting patch is X.xi > 0, not < 0.

## 9. The expanding half on its own: inconclusive

I asked how much noise a response needs if only one half exists, for smooth responses eta^2 exp(-c eta) at k = 1. Per 100-fold cut in the regulator the noise grew by about 3 (c = 3), 8 (c = 1.5) and 25 (c = 0.7). With both halves it grew by about 80 to 100. So one half is much more forgiving, but none of these settled, and the mass cut-off matters. No claim made. It's the main open question, and it's in `proposals.jsonl`.

## 10. Second literature search, for the final claim

Searched arXiv's API and the web for: classical versus quantum and decoherence in de Sitter; cosmological horizon and decoherence; generalised free fields in de Sitter; no-go for causal classical fields with completely positive coupling; non-unitary partially massless and spin-2. Nothing states Theorem 1 or the key proposition. Abstracts and titles only, except for the papers in section 2. Not searched: papers citing 1812.08167 or 2111.04591, and GitHub.

## 11. State at the end

Registry claim: PROVED on paper in the form of Theorem 1, by one AI, unrefereed. Corollaries 1 and 2 and Theorem 2: same status. The step most in need of a hostile reader is section 3, steps 2 to 4 (behaviour near eta = 0), and Lemma 2 part 2.
