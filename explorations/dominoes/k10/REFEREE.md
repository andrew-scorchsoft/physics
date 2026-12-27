# K10 referee report

**27 December 2026.** Fresh agent. The blind part (section 1 and `referee-code/blind_k10.py`) was finished before `REPORT.md` was opened. The checks in `referee-code/attack_k10.py` came after. No specialist has looked at this.

## Verdicts

| Claim | Verdict |
| --- | --- |
| (i) Winding n times round one loop needs two energies only | **Holds with fix.** Say that the pair correlator is the right extension of eq. 6.12, not something the source writes down |
| (ii) Growth survives any density, F → 2 g₀ L ∫ du μ/u, "PROVED" | **Holds with fix.** The conclusion is right. The proof has a hole, which is closed below. The formula isn't true for "any" density |
| (iii) Exact statistics give L log L | **Holds with fix.** True only if no energy level is below zero. The averaged matrix integral does have levels there, and then the growth is far faster |
| (iii, table) Size of the extra term for L well below e^{S₀} | **False.** The power is wrong |
| (iv) The source's suggestion is fairly described | **Holds with fix.** Two sentences claim too much |
| (v) Quoted numbers | **Hold.** Parts AB and `C 60 1` were rerun. The five noisy batches weren't all repeated |
| No earlier example | **Holds.** One neighbour needs a proper mention |

**Overall:** the answer to the domino's question, "no, not by this route", survives. None of the fixes rescues the original hope. The most important one makes the growth worse.

## 1. Blind derivation

Put x = 4e^{-ℓ_i/2}, y = 4e^{-ℓ_f/2}, z = 4e^{-ℓ/2}. The source's I₄ contains one density, ρ₀(E), and four Bessel functions. Two standard Bessel integrals give it in closed form:

    ∫₀^∞ dν ν sinh(πν) K_{iν}(x) K_{iν}(y) K_{iν}(z)² = (π²/4) K₀( (x+y) cosh(u/2) )

(checked to 10 digits). So I₄ is positive. Changing variables from ℓ to u, and using K₀(a) = ∫₀^∞ dη e^{-a cosh η}, the weight of size u is, up to a positive constant,

    μ(u) = coth(u/2) sinh(u/2)^{2Δ_O} ∫₀^∞ dη Q_β(c) Q_β'(c),    c = cosh(u/2) cosh η
    Q_β(c) = ∫₀^∞ dx x^{Δ_O-1} e^{-xc} ψ_β(x),    ψ_β(x) = Σ_i e^{-βE_i} K_{2is_i}(x)

The source's I₄ has one energy. The two boundary wavefunctions bring two more. The middle one belongs to the ring, so it stays at leading order.

**Growth law.** With s = sin t₁ and L = ln(2/(ε cos t₁)), the n-th term has argument s + cosh(nu) ε cos t₁. So Σ_{n≠0} G → (2/u)(g₀L + constant), with g₀ = Q_{Δ-1}(s ∓ i0)/2π. This is never zero, because the Legendre functions P and Q have no common zero. The coefficient of L is then 2g₀ ∫du μ/u whenever that integral converges.

**Large u.** Each term of μ tends to a constant times e^{±iu(s₁±s₂)}. The s₁ = s₂ term has a positive coefficient, proportional to |Γ(iν)|² |Γ(Δ_O+iν)|², with ν = 2s. For discrete levels μ therefore tends to a positive constant P on average. That gives 2g₀ Σ_n P·(L/n) = 2g₀ P L log L.

**Numbers** (Δ = 2, Δ_O = 2, t₁ = 0.3):
- Leading density: slope over prediction is 1.006, 1.006, 0.999 and 0.994 at L = 10, 15, 20 and 25.
- Eight random positive levels: plateau 7.969e-5, predicted 7.959e-5. The real part of F/(2g₀PL) is 3.83, 4.14, 4.39 and 4.50 at L = 45, 60, 75 and 85, against ln L = 3.81, 4.09, 4.32 and 4.44.

## 2. Claim by claim

### (i) Two energies

The geometry is right. The lift of the ring to the hyperbolic plane is convex, so the geodesic for wⁿ stays inside. Cutting out the ring leaves two boundaries, whose sum over shapes is ⟨ρρ⟩. The warning not to replace the middle ρ₀ is also right.

Three things need saying:
- The source defines eq. 6.12 only at leading order. Its own I₄ has a single density. "Replace the pair, keep the middle one" is this report's extension, though it matches how the source treats the black-hole length after eq. 6.16.
- The pair correlator sums over every **simple** loop w that crosses the observer's line once. For n = 0 there's no loop, so that term has the single density ⟨ρ(E)⟩ and must not be summed over w. If you put the exact pair into the n = 0 term, or into the norm, the answer is infinite, because μ has a plateau.
- Self-crossing loops, and products of different loops, are left out. The report says so.

**Wording fix:** "PROVED for this family of paths" → "PROVED for powers of one simple loop, with the n = 0 term kept separate. This is our extension of eq. 6.12: the source writes only the leading order."

### (ii) Growth for any density

*The hole.* The heading says the growth survives any density, and says PROVED. The text then admits that "only an exact cancellation of ∫μ/u could stop the growth" and shows positivity only at leading order. "A product of positive wavefunctions" isn't enough even there, because the φ_s inside I₄ change sign.

*The repair.* From section 1, when the two states are equal (β = β', which is what an expectation value needs), Q_βQ_β' is a square. So μ(u) ≥ 0 for **every** list of energies, in every member of the ensemble. It can't vanish for all u, since the K_{2is} are linearly independent. Cancellation is impossible. For β ≠ β' we have no proof. On an 8 × 8 grid of energies, s = 0.1 to 4, every entry of ∫du μ(u;s₁,s₂)/u was positive (NUMERICAL).

*Convergence.*
- Small u: μ ~ u^{2Δ_O-1}, so Δ_O > 1/2 is needed, as stated. The source's heavy observer satisfies it.
- Large u: fine for the leading density, which falls faster than exponentially. It **diverges** for any discrete spectrum, and for the sine kernel plus contact term. There the formula 2g₀L∫μ/u is infinite, and L log L replaces it. So the displayed law holds for smooth densities only.

*Limits.* Swapping the winding sum for an integral is fine: M(x) is bounded, and the logarithmic spike in G can be integrated.

*When only part of the correlator is used.* At t₁ = 0 the real part of g₀ is zero for odd Δ, and the imaginary part (the commutator) is zero for even Δ. The Wightman function still grows.

*Both points near the crunch.* The L² remark is right. The coefficient is 2L²∫μ/u in units where G = Q_{Δ-1}, which we checked numerically.

**Wording fix:** head the section "The growth survives any allowed spectrum (PROVED for β = β' and Δ_O > 1/2, given eq. 6.12)". Replace the paragraph starting "The energy statistics enter only" with: "For β = β' the weight is an integral of squares, so μ(u) ≥ 0 for any spectrum and ∫μ/u can't cancel. If ∫μ/u converges, the growth is 2g₀L∫μ/u. If μ has a plateau, the integral diverges and the growth is faster than L."

### (iii) L log L, and the levels below zero

**For levels with E ≥ 0 the claim is right:** sign, coefficient 2g₀P with P = e^{-S₀}∫ds e^{-(β+β')s²/2} γ_{Δ_O}(s,s)/π, and the use of the plateau. The order of limits is legitimate. S₀ is fixed, L goes to infinity, and the sum really does reach sizes up to u ≈ L.

**But the exact statistics of the JT matrix integral aren't only the sine kernel.** Its averaged density leaks below E = 0, falling like exp(-e^{S₀}κ³/3) at E = -κ²/2 (small κ). For such a level s = iκ, and the plateau turns into exponential growth: μ ~ e^{2κu}. Then:
- One spectrum with a level at -κ²/2 gives F ~ ε^{-2κ}, a power law, not L log L. Test with κ = 0.2: measured rate 0.39995, predicted 0.4. If 2κ ≥ Δ, the winding sum diverges at every time, not just at the crunch.
- Averaged over the ensemble, the part from E < 0 grows like exp[(4√2/3) u^{3/2} e^{-S₀/2}]. At the edge it overtakes the E > 0 part at u of about 2e^{S₀/3}, long before the plateau time e^{S₀}. Using the full tail, the average is infinite.
- About 3% of Airy-edge spectra have a level below zero.

So L log L needs a completion with no levels below zero. JT gravity's matrix integral needs some completion anyway. The report's random spectra can't show this: they are built with s ≥ 0 and evenly spaced bulk levels, so they contain no true edge.

**Wording fix:** "The exact answer grows like L log L, faster than L" → "If every level has E ≥ 0, the exact answer grows like L log L. The averaged JT matrix integral also has a small tail of levels below zero. Those make the growth exponential in L, so the plain matrix integral makes matters worse, not better." Also limit "The change only becomes large when log L is about e^{S₀}" to spectra with E ≥ 0. With the tail, it happens near L ~ S₀^{2/3} e^{S₀/3}.

**The table's first row is false.** The report's own integral has weight 1/ρ₀(s), which blows up like 1/s² at low energy, so its size isn't set by the ramp at ordinary energies. For a square-root edge and E ≥ 0:

| Range | μ_extra | Extra term compared with the leading L |
| --- | --- | --- |
| 1 ≪ L ≪ e^{S₀/3} | e^{-2S₀} u² | e^{-2S₀} L² |
| e^{S₀/3} ≪ L ≪ e^{S₀} | e^{-3S₀/2} u^{1/2} | e^{-3S₀/2} L^{1/2} |
| L ≫ e^{S₀} | e^{-S₀} | e^{-S₀} log(L e^{-S₀}) |

Checks: the report's integral has power 0.500 in the middle range. The leading connected correction has local powers 2.77, 2.48 and 2.25 as u doubles from 5 to 40, heading to 2. The report had e^{-2S₀}L throughout. The first row doesn't matter for the conclusion.

### (iv) The source

The source is quoted fairly on the main point. Its words are that long geodesics typically signal that non-perturbative effects "become important and could drastically alter the perturbative calculation", and that whether the accumulation "can be resolved by non-perturbative corrections remains to be seen". Two fixes:
- "Why the original hope fails" reads as though the source proposed level statistics. It didn't. The idea of using the pair density is the domino's. The source also asks about an accumulation of light-cone *divergences*, which it says are already smoothed in the two-point function. The growth in L is this report's reading of what is left. **Fix:** head it "Why the comparison with black holes fails", and add that sentence.
- "It never probes tiny energy gaps" is true for the leading weight only. In the exact answer the extra term comes from u up to L, which does probe gaps of order 1/L. **Fix:** "At leading order it doesn't probe tiny energy gaps."

Also mention the source's footnote in section 6.1: the authors believe the perturbative answer dominates unless the observer is "parametrically close (in e^{-S₀}) to the singularity". The result here is consistent with that.

The remark about derivatives (smooth for n ≠ 0 at fixed t₂) looks right, and it's properly hedged.

### (v) Numbers

`check_k10.py AB` and `C 60 1` reproduce the table, including 1.0003, 0.07886+0.15477i, 16.218, 16.221 and 0.9999. The batch average came out at 0.2703, against 0.2887. The normalisation ρ₀ = s sinh(2πs)/4π² is right for these wavefunctions, so the source's 2π² is off by a factor of 2.

The noise has a simple cause: a low level has weight ~1/s² with density ~s², so the variance is dominated by the lowest levels, however many spectra are used.

## 3. Prior-art search (27 December 2026)

We found no earlier example of this result.

- **INSPIRE:** 102 papers cite the source. All titles read, and abstracts searched for crunch, singularity, winding, two-point function, plateau and correlator.
- **TeX searched for crunch, winding and sine kernel:** 2607.14213, 2602.22153, 2612.37835, 2505.20390, 2602.13387, 2512.17993, 2606.17163, 2607.15007, 2609.16109, 2412.11012, 2512.02140, 2608.26253 and 2202.03130. Only the passages that came up were read.
- **arXiv (five queries), two web searches, Zenodo (three) and GitHub (three):** nothing closer. Zenodo's matching is loose, so only the top eight of each were looked at.

**The nearest neighbour is 2602.22153, which should be described, not just listed.** It has matter correlators in a closed AdS JT universe with a Milne crunch, on a fixed topology:
- It says averaging over the size B "eliminates light-cone singularities due to winding".
- Its last appendix argues that the image sum doesn't make correlators smeared in conformal time diverge. It cites our source when raising that worry, and leaves smearing in proper time open.
- It speculates that non-perturbative effects might cap the clock variable and so shield the singularity.

It doesn't work out the growth law or put in level statistics. It uses rescaled fields and conformal time, so it doesn't contradict K10.

2202.03130 says the sum over sizes can avoid the crunch in its own setting (de Sitter JT). It has no such two-point function.
