# B · Hostile review of the Ramond sewing-face manuscript

2 January 2027. Claude, separate referee agent. **Not blind**: I read the manuscript and the D391 to D411 notes. No specialist has checked this. Manuscript: [PAPER-DRAFT.md](../thesis-synthesis-20270101/PAPER-DRAFT.md). Here `L` is λ̃, `𝔯` is λ/α, and page numbers are the thesis's printed ones (PDF page = printed page + 13).

## Verdict: REPAIRABLE

The local mathematics survives. I rebuilt the sign, both one-forms, the geometry and every cutoff number with separate code, and found no wrong local formula. What needs repair is how the result is set against the thesis. The full thesis is now readable, and three facts that a reader needs are missing:

1. As printed, the thesis does leave this interface out.
2. Adding only the wall makes the thesis's printed total worse.
3. The closing table quietly replaces three other thesis rows, and was assembled with the target known.

It can be cited for the local wall one-form and its sign, once repaired. It can't be cited for a₁ = 1/8, or for the wall being the whole correction.

## What I confirmed, and how

| Claim | Result | Label |
|---|---|---|
| Geometry of §2 (T, b, u, both side maps, cubic point, πt\*′ = cot u) | agrees with the plumbing matrices of (2.69), (2.82), (2.84), (2.86), (2.88), (2.90) to 1e−43 (slope to 1e−13) | NUMERICAL |
| J and both expansions | exact closed form holds. The next term is −4/(3L³) in both cases | NUMERICAL, elementary |
| Wall : auxiliary = **+8** | derived from disc correlators, Gaussian contractions, the Jacobi identity and Stokes. No neck kernel used | exact algebra, given the inputs in the next section |
| ⟨U,QU⟩ = 2, ⟨W,c₀W⟩ = −1, v_U : v_W = −4(1−β²)²/(1+β²)² | as in the manuscript | exact algebra |
| Table in §4, rows (0,1), (0,1), (4,1) | from the whole ordered torus correlator, with explicit PCO circles of finite radius and the b contours done numerically | NUMERICAL, 1e−6 |
| 8 cot u dT and 12 cot u dT + **4** du | same. The relative sign of the 4 is right | NUMERICAL, 1e−6 |
| One-form of §5 for spins 2, 3, 4 at finite modulus | four held-out points, including an independent ξ zero-mode position | NUMERICAL, 4e−8 |
| (A.27) ghost signs both plus, common 1/√8 | 10 matter terms plus both ghost terms give 8, as (A.28) | exact algebra |
| ΔW polynomials, 272/3 − 4e/3 − 16e²/105 and 136 − 2e − 8e²/35 | first by exact integration, both by direct walls at e = −0.7, 0, 2 | NUMERICAL |
| Numbers at α = λ = 640 | 90.66806028, −140.00265668, 136.00209042, 210.00262760, −210.00353254 | NUMERICAL |
| Other ratios, 𝔯 = 1/4 and 4 | coefficients unchanged | NUMERICAL |
| S/(128π) per mark, and the (1.47) correction | derived without (2.39), see defect 5 | derived, given (1.48) and (1.9)–(1.10) |
| Ledger columns | both sum to 16π, and L cancels in both | arithmetic only |

Scripts, each exiting nonzero on failure: [b_disc_ratio.py](b_disc_ratio.py) (4 s), [b_torus_engine.py](b_torus_engine.py) (45 s), [b_cutoff.py](b_cutoff.py) (25 s), [b_sources.py](b_sources.py) (12 s, uses the first two). None imports an earlier project script. I also ran the eight scripts the manuscript lists (three in D404, four in D405, one in D406). None reported a failure.

**The short derivation of +8.** It is worth putting in the paper, because §3 is hard to follow.
- Let H_NS be the massless NS density with both changers on the closed string. Disc sewing gives H_NS = −8π csc²u dt du in raw units: ½ for the loop, 8 net states, and the disc vertex with two W legs.
- The self-contraction of U, with the same disc and the same operator order, gives −cot²u du.
- The spin sum vanishes, so the Ramond density with both changers on the closed string is +8π csc²u. With X₀ on the neck it tends to zero.
- Filling the gap must give the same answer as never having moved the changer. So the wall is ∫(H_V − H_p) over t > t\*. By parts its finite part is −∫8π cot u dt\* = −8J.
- The ratio is −8J to −J. The signs of ξ, of the contours and of the doubling all drop out.

**Inputs this rests on:** the P₃, P₄ and P₂ weights; that the R propagator carries X₀; and that the corner and q → 0 boundary terms are accounted for elsewhere.

## Source check against the page images

| Quoted | Finding |
|---|---|
| (1.41), (1.46), (2.34), (2.38), (2.39), (2.66)–(2.68), (2.86), (2.90), (2.92)–(2.93), (2.173), (A.18), (A.25)–(A.28) | quoted correctly. (2.86) is on p. 112, not p. 115 |
| a₁ = 17/128 − 3L/(64π) | correct, (2.68) on p. 101 |
| (2.49) against (2.155) | **real**. −2π − 2L on p. 95, −π − 2L on p. 140. The second is labelled δτ ζ² ϰ₂ ζ². Its own inputs, (2.143) and (2.153), give −2π − 2L, so (2.155) is the slip |
| Extra √2 in (1.47) | **real**. The combination rule printed just above it gives 2i/π |
| Axion and dilaton labels | p. 163 and p. 164 (before (A.25)) make τ₁ the axion and τ₂ the dilaton. The sentence after (A.28) calls the axion τ₂. With that labelling the sum would be zero, so it's a slip. The manuscript should say which it uses |
| (A.27) | the common factor 1/√8 isn't printed. The manuscript adds it correctly |

## Is the wall already in the thesis?

**As printed, no.** The text settles this, and the manuscript should say so:

- p. 116: "The PCO placement is identical for the vertex and propagator region corresponding to the C(OO) diagrams".
- p. 115: for the other spin structures one can "once again" replace the vertex by the one with two R legs "and carry out the same sewing procedure". Nothing is said about the change in picture number.
- (2.92) uses V⁽⁰⁾, with both changers on the closed string, for **every** spin structure.
- (2.94)–(2.98) fill gaps only at u = 1/L and π − 1/L. Figure 2.5 marks no gap at q₂ = 1.
- The final list, (2.116)–(2.117), has no such term.

**Could a cleverer choice in the vertex region absorb it?** Yes, but it can't remove it. Suppose the annulus vertex moves one changer smoothly to the neck as q₂ → 1, for spin 2 only. Then its bulk integral is no longer zero. By Stokes it changes by the same wall. (2.93) is zero only because all spins use the same placement. So the wall sits either at the join or in the bulk, and the printed calculation has neither.

**What stays open.** Equation (2.173) is stated for the discs of §2.7. Using it for the self-sewn loop is the manuscript's step, supported by [3] (1.9) and by picture counting. Also, the whole ordered wall comes from the L₀ = 0 Ramond level: the ground primitive is exactly 8 cot x dT₀. Those are the states that the prescription removes from the propagator and treats as θ. I think the wall survives this. The join is fixed by the geometric master equation (thesis p. 70), before gauge fixing and for all states. That's an argument, **UNRESOLVED** as a proof. The manuscript mentions it only in passing in §6.

## Defects, ranked

### 1. Serious. The status against the thesis is out of date and too vague

The abstract, §1, the "specialist test" and §7 treat omission as undecidable, because the PDF couldn't be read. It can now.

**Abstract, replace the last sentence with:**
> As printed, the source calculation [2] keeps both picture changers on the closed puncture on both sides of this interface for every spin structure (p. 116, (2.92)), and its final sum (2.116)–(2.117) contains no such term. We show that the Ramond sewing rule stated elsewhere in [2], (2.173), then requires one. We do not show that this is the only correction, and we do not prove the complete microscopic coefficient.

**§1, replace from "In [2] p.115 the NS self-sewing" to "the original complete BV chain omitted it." with:**
> In [2] the self-sewn disc uses the local coordinates (2.86) and the plumbing map (2.90). Page 115 says the other spin structures follow by replacing the vertex with one carrying two Ramond legs and "carry[ing] out the same sewing procedure". Page 116 states that the PCO placement "is identical for the vertex and propagator region corresponding to the C(OO) diagrams", and (2.92) places both changers on the closed puncture for all four spin structures. Vertical segments are added only at $u=\widetilde\lambda^{-1},\pi-\widetilde\lambda^{-1}$, (2.94)–(2.98). On p. 149, for a different disc amplitude, the Ramond propagator "naturally comes paired with the PCO insertion" $\mathcal X_0$, (2.173). The two statements are incompatible for the Ramond self-sewing: its disc has room for only one changer besides $\mathcal X_0$. A different section inside the annulus vertex could move the resulting term from the interface into the bulk, but by Stokes' theorem it could not remove it, and (2.93) vanishes only because all spin structures use one placement. So the printed calculation contains the term in neither form.

**§6, replace "A precise specialist test" paragraph's first two sentences with:**
> **A precise specialist test:** does the Ramond propagator of the self-sewn C(OO) disc carry the $\mathcal X_0$ of (2.173)? If so, is there a reason why the interface at $q_2=1$ needs no compensating segment, for example in the treatment of the $L_0=0$ Ramond states, which carry the whole ordered term?

### 2. Serious. Two consequences that count against the story are left out

With the thesis's printed rows, S = 16π − 6L.
- **Adding only the wall** gives S = 8π + 10L, so a₁ = 9/128 + 5L/(64π). The constant moves away from 1/8 and the leftover L grows.
- **Using (2.155) instead of (2.49)** gives a₁ = 1/8 − 3L/(64π). The constant is then exactly the predicted one with no wall at all. The manuscript says only that this "would change the constant". The notes know the number (D392 REVIEW-CLOSURE, D404 LEDGER). It must be stated, with the reason it isn't an explanation: (2.155) contradicts its own inputs.

**§1, replace "This is an apparent transcription discrepancy … remaining cutoff dependence." with:**
> The inputs (2.143) and (2.153) give $-2\pi-2L$, so (2.155) appears to be the misprint. The choice matters: with (2.155) the printed ledger would read $a_1=1/8-3\widetilde\lambda/(64\pi)$, which has the predicted constant but the same leftover $\widetilde\lambda$. Conversely, adding only the Ramond wall found below to the printed ledger gives $a_1=9/128+5\widetilde\lambda/(64\pi)$. The wall alone therefore does not repair the printed result, and agreement of a constant is not evidence by itself.

### 3. Serious. The §6 table hides its changes and its history

Against the thesis, the transverse column changes more than the wall:

| Row | Thesis | Table | Change |
|---|---:|---:|---:|
| gauge volume | 2L + 2π | 2L | −2π |
| position | −10L − π | −20L + 4π | −10L + 5π |
| fermions | 16π | 20π | +4π |
| wall | none | 16L − 8π | +16L − 8π |

L cancels only because the position row is doubled. That rests on rejecting a factor of 2 in (2.56), which the manuscript never mentions.

**Is the table circular?** No row is a free number fitted to 1/8, as far as the notes show. But it isn't a test of 1/8 either. The notes say so themselves:
- D391 PURE-SINGLE-MARK: "I knew the answer had to be 15π, and the two late sign and chirality fixes both moved towards it. Each was fixed by a test that does not use 15π".
- D392 WHY-FAIL, on the 8π dilaton entry: "I knew that 8π was the theta value that would close the sum." A blind agent had the combined θ total.
- D404 LEDGER: "The prior calculations knew this number … There is no statistical independence claim."
- The first (A.27) wall, 24L − 12π, was later replaced by 24L − 8π, which closes the sum. My engine independently supports 24L − 8π.

I checked only the wall row and the transverse auxiliary row. I didn't re-derive the others.

**§6, replace "The broader candidate normalisation in the stated ordered MSV prescription gives [7d]:" with:**
> For orientation only, [7d] gives the following candidate ledger. Of its rows, this manuscript derives the Ramond wall and the transverse auxiliary loop. The others are imported and not argued here. Against the printed transverse ledger of [2], three further rows differ: the gauge volume ($2L$ for $2L+2\pi$), the position trace ($-20L+4\pi$ for $-10L-\pi$, which depends on rejecting a factor of 2 in (2.56)) and the fermions ($20\pi$ for $16\pi$). Cancellation of $L$ needs the changed position row as well as the wall. The value $1/8$ was known throughout, and some rows were corrected after a first attempt failed to reach it. The sum is a consistency check, not a prediction or an independent test.

**Better still:** move the table to a research note. The paper's result doesn't need it, and a theorem citing the paper would inherit it.

### 4. Moderate. The §5 cancellation is an identity, not evidence of completeness

The central entry is the endpoint sum minus the wall, exactly, by Stokes. The side entry cancels the endpoint sum because the combined R + NS primitive is O(q/α²) at small u, by Jacobi. So wall + central + side → 0 is forced, whatever the profile and whatever the overall sign of the chain. It tests the algebra and the orientations. It can't show that other interfaces are absent.

The ΔW formulae also need 𝔯 bounded as α → ∞, which isn't stated. The residual is −371/α² at all three ratios I tried (−371 is NUMERICAL), for both representatives.

**§5, after the first table, replace "not exactly zero at finite cutoff." with:**
> not exactly zero at finite cutoff; numerically it is about $-371/\alpha^2$ for $\mathfrak r=1/4,1,4$. The cancellation itself is an identity: the central entry is fixed by Stokes' theorem, and the side entry by the Jacobi identity, which removes the enhanced part of the combined Ramond and NS primitive as $u\to0$. It checks orientations, normalisation and algebra. It is not evidence that no further interface contributes. All $o(1)$ statements take $\alpha,\lambda\to\infty$ with $\mathfrak r$ bounded.

### 5. Moderate. The (1.47) correction is left as an assumption, but can be checked

The thesis's own inputs fix |A|. Take C_D = 4π³τ₂ (1.48), the pair constant 8 (2.38), and the relative correction 16C₁/(πτ₂) from (1.9)–(1.10). Then a₀ = 8/(4π³A²)·(π/16) = 1/(8π²A²). So **A = 2i/π gives a₀ = −1/32, and the printed 2√2 i/π gives −1/64**. The thesis prints −1/32 in (2.40). The same steps give S/(128π) directly. The manuscript's argument uses −1/256 from (2.39), which already assumes the right A.

**§6, replace "This step assumes the stated relative phases (the NS-only … ratio)." with:**
> Here $\delta\tau_1$ is the axion and $\delta\tau_2$ the dilaton, as in (A.20) and the text before (A.25); the sentence after (A.28) has the labels exchanged. The size is confirmed independently: with $C_D=4\pi^3\tau_2$ (1.48), the pair constant 8 of (2.38) and the relative normalisation $16C_1/(\pi\tau_2)$ implied by (1.9)–(1.10), $A=2i/\pi$ gives $a_0=-1/32$, as in (2.40), while the printed (1.47) would give $-1/64$. The NS-only sign and metric calibrations of §3 do not use this ratio.

### 6. Moderate. The sign argument isn't self-contained

§3 uses H_V, H_p, F_t and F_u without defining them, and sends the reader to [7a] for "the spin and contour conventions". The central claim of the paper can't be checked from the paper.

**§3, insert before "Two independent checks are available.":**
> The ratio can also be obtained without tracking the neck correlator. Write $H_V$ and $H_p$ for the Ramond two-form with both changers on the closed puncture, and with one on the neck, and $F_t\,dt+F_u\,du$ for the one-form of the vertical segment. In raw units the self-contraction of $U$ gives $-\cot^2u\,du$. Sewing the eight net massless NS states $ce^{-\phi}\psi^\mu$ with the same disc and operator order gives the density $-8\pi\csc^2u\,dt\,du$. The spin sum with both changers on the closed puncture vanishes, so $H_V=+8\pi\csc^2u$ for the Ramond sector at long neck, where $H_p\to0$. Since moving the changer throughout the propagator region must give the same amplitude as leaving it and filling the gap, the segment contributes $\int_{t>t_*}(H_V-H_p)$ up to its other boundaries, whose finite part after integration by parts is $-8\pi\int\cot u\,dt_*=-8J$. The auxiliary loop is $-J$ in the same units, so the ratio is $+8$.

**Symbols used twice:** s (sin x, and the interpolation), k (plumbing, and the η position), p (momentum, and the PCO position), v (nome, and a position in G), A (matter field, disc factor, and A_ν), C (constant, cosine, ghost field, and C_ν), W (weight, and wall). Add a symbol table or rename. State f(1/(2L)) = (4L² − 3)/(8L²) from (2.87) in §2, since §5 depends on it.

### 7. Minor. One number is off at the fourth decimal

The second-representative central value 74.0003972 comes from a coarse finite difference. Endpoint minus wall gives 74.0005372, and D406's finer run gives 74.0005077. The true residual is −0.0009049, the same as in the first representative.

**§5, replace from "direct wall, central-horizontal and side values are" to "approximately $1.4\times10^{-4}$." with:**
> the direct wall, central endpoint sum and side values are 136.0020904, 210.0026276 and −210.0035325, giving residual −0.0009049, as in the first representative. The central horizontal integral is then 74.0005372; direct two-dimensional differentiation gives 74.00051 on the finest grid used.

### 8. Minor. §7 is out of date

**Replace from "In the drafting pass and subsequent manuscript review, direct retrieval" to the end of the paragraph with:**
> On 2 January 2027 the full thesis PDF was obtained, and every equation quoted here was compared with its page. That review also re-derived the relative sign, both one-forms at finite modulus, the sewing geometry and the cutoff numbers with separate code ([B-HOSTILE](../precursor-review-20270102/B-HOSTILE.md)). Independent specialist review is still needed.

Also delete "the revised text has not been independently reread". In "The original blind relative sign was wrong", add that a second agent, given only the question, found +8 blind (D392 BLIND-WALL-SIGN). In §2, cite p. 112 for (2.86).

Kim [9] is described fairly. App. G.14 lists the self-sewn C-O-O region but constructs only the C-O disc glued to an annulus (p. 107), so it doesn't contain this wall. The same-boundary case in [8] places both changers on C, as the manuscript says.

## What I tried that didn't break it

- **Reversing the 4 du.** Generators fixed by {Q,B_u} = ∂_u and {Q,B_t} = ∂_t give +4, not −4.
- **Moving the ξ zero-mode spectator, the b line and the circle radii.** No change.
- **Different stub ratios and profiles.** The coefficients hold.
- **A flat-strip averaging circle.** It does change the second wall (10 cot²u + 4, from the D404 script), so −8π is a statement about symmetric disc germs. The manuscript says so, but the abstract should keep "in matched symmetric disk germs" attached to both finite parts.

## Not settled here

- Whether removing the L₀ = 0 Ramond states changes the interface term. A finite-stub BV chain with those states kept until the last step would decide it.
- Whether other interfaces of the same size exist, including corners and closed degenerations.
- The ledger's gauge, position, fermion and pair rows, and the second auxiliary row.
- The central cell as a directly computed two-form. I used the one-form and Stokes.
