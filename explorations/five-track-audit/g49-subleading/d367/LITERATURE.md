# D367 literature check

31 December 2026 · Claude, separate audit agent. No specialist has checked this.

**Verdict.** We found no earlier example of a half-order cancellation for the charge-one D⁴F⁴ coupling, and nothing that contradicts it. The leading version of the localisation step is **KNOWN**: Scheinpflug, Wang and Yin (SWY) use it in one line and a footnote, and Dorey, Hollowood and Khoze (DHK) prove a close relative by explicit integration. What D367 adds is the claim that the step survives string corrections. One December 2026 paper supplies protected functions which our own disk action reproduces, and which turn the *next* order into a test.

## Closest papers, opened

**1. [SWY, 2602.21281v1](https://arxiv.org/pdf/2602.21281v1).** *Contains most of the leading argument.*
* (4.18)–(4.19): the source J·w̄τw is absorbed by shifting D. That leaves a Fayet–Iliopoulos (FI) term and a Gaussian factor exp(2k C_{D²} J²). Footnote 8 says the FI term can be absorbed in E_R, E_C and "one can deform this term away by the usual logic of supersymmetric localization". So the *leading* flux dependence is exactly Gaussian for every k. Credit this.
* (C.8)–(C.11): an off-shell charge squaring to a gauge rotation, with auxiliaries K and L pairing the unmatched half of μ. This is the pair structure §4b assumes. It is there **at leading order**.
* §5: D⁴F⁴ is unprotected, because an independent D-term supervertex exists. No statement about corrections to one instanton. Below (2.12) it warns about off-shell picture changing.

**2. [DHK, hep-th/0011247](https://arxiv.org/pdf/hep-th/0011247).** *The leading model with FI term, vevs and the α′ quartic.*
* (2.56): for k=1 the partition function does not depend on ζ or g₀. (2.44)–(2.54) show an error function and a double pole at ξ=0. That is the undissolved branch appearing explicitly.
* §4 gives a Q-exact action, and says the usual arguments need care because the space is noncompact: the result is constant "with discontinuities when some of the quantities went to zero or infinity".
* (4.23): no discontinuity at ζ=0 with g₀ finite. For k>1 they "strongly believe" this. They do not prove it.
* Their "string corrections" are the quartic only. They do not include higher α′ vertices, annuli or changes to the charge. This is not the D367 claim.
* The companion [hep-th/0010015](https://arxiv.org/pdf/hep-th/0010015), (4.7), applies it to Green–Gutperle and says α′ is essential at ζ=0.

**3. [Green–Gutperle, hep-th/0002011](https://arxiv.org/pdf/hep-th/0002011).**
* (2.22) proposes one function, h=log(τ₂|η|⁴), for all of D⁴F⁴. It is an ansatz supported by the leading integral (5.15)–(5.17).
* (4.28): with sources, the preserved charge acts on the relative gaugino as σ·F ξ̄+g₀²Wξ̄. This is D367's U'λ=D−F before D is introduced, so that is **KNOWN** at leading order too.

**4. [Lin, Shao, Wang and Yin, 1503.02077](https://arxiv.org/pdf/1503.02077).** §3 fixes F⁴, RF², D²RF² and R². It protects our n=0 and n=1 rows. It does not reach D⁴F⁴.

**5. [Compagnin, Kim, Schachner and Schreyer, 2612.27028](https://arxiv.org/pdf/2612.27028).** *Not about photons at D⁴F⁴, but useful.* (1.2) and (3.69)–(3.71) give h₀, h₁=D₀h₀, h₂=D₁h₁. At charge one their coefficients of q are −2, 4πτ₂ and 4πτ₂−8π²τ₂². They multiply R², charged G₃²-type and G₃⁴ terms. Below (3.71) they say their agreement is a check of protected structure, not evidence for D⁴F⁴.

*Our observation, unchecked.* The dissolved-instanton action 2πτ₂(1−b²)/(1+b²) gives exp[4πτ₂b²/(1+b²)] relative to b=0. Its b⁰, b² and b⁴ coefficients are 1, 4πτ₂ and 8π²τ₂²−4πτ₂. Multiplied by n!/(−2)ⁿ these are exactly h₀, h₁, h₂ divided by −2 (`check_attack.py`, part 4). A constant flux and a constant two-form are the same background, so this may not be an accident. We have not derived the map between the operators. See ATTACK §4 for why it matters.

**6. [Compagnin–Schachner, 2612.31208](https://arxiv.org/pdf/2612.31208).** After (5.10) the four-photon term is left with its modular completion "undetermined". §6.4 finds that the disk term vanishes on a self-dual field with constant gradient. That tests the (∂F⁺)²(∂F⁻)² tensor, not its coefficient. No corrections in g.

**7. [Maccaferri–Vošmera, 2103.04921](https://arxiv.org/pdf/2103.04921).** Worldsheet localisation of the D(−1)–D3 quartic, plus FI terms from a constant B. "Localisation" here means contributions from the boundary of worldsheet moduli space. It is classical and quartic. No measure, no all-orders claim.

**8. [Wimmer, hep-th/0502158](https://arxiv.org/pdf/hep-th/0502158).** *The nearest thing to a warning.* In the Seiberg–Witten limit the dissolved solution tends smoothly to the small instanton as B becomes self-dual, but the spectrum does not: "the number of states significantly increases" and transverse zero modes appear. So f→0 is nonuniform state by state. This does not contradict a smooth integrated index. It does undercut any smoothness argument made from the dissolved spectrum.

**9. [Losev–Lysov, 2312.13999](https://arxiv.org/pdf/2312.13999).** Localisation for supersymmetry closing only on shell, phrased as a BV integral over a chosen Lagrangian submanifold. Zero-dimensional theories "of quadratic type". Read in part (abstract, contents, scope statements). It is the right tool for the off-shell gap in §4b and D367 should cite it. It has no strings and warns about noncompact spaces.

**10. [Agmon et al., 2205.00609](https://arxiv.org/pdf/2205.00609).** The pure D-instanton analogue. The authors *expect* higher empty diagrams to vanish because supersymmetry prevents renormalisation of the action. No D3-brane.

## Looked at and set aside

* [Sethi, 2612.45589](https://arxiv.org/abs/2612.45589): infinitely many D0–D4 bound states inside the continuum. The FI parameters are set to zero, and no flux response is given. It is a caution against reading P(e) as a simple density.
* [2612.25308](https://arxiv.org/abs/2612.25308) is a scalar S-matrix bootstrap. Not relevant.
* [Bianchi, Morales and Wen, 1508.00554](https://arxiv.org/abs/1508.00554): instantons in N=4 Yang–Mills on the Coulomb branch. They say SL(2,Z) with perturbative results "completely fixes" the U(1) forms. SWY §5 disputes that logic for D⁴F⁴.
* [Basu, 0808.2060](https://arxiv.org/abs/0808.2060): D^{2k}R² only (abstract and headings read).
* [Alexandrov–Kaushik, 2509.03293](https://arxiv.org/abs/2509.03293): matrix-model evidence that topologies of negative Euler number vanish in 2d strings. A different theory, but the same kind of statement.

## Our own repo

* [D310 6D-WARD](../d310/6D-WARD.md) §1 says generic active F leaves no common *linear* charge. Not a contradiction: U'=U+MV uses the broken shift, which that section leaves open. Its remark on off-shell algebra is still unanswered.
* [D356 RESIDUAL](../d356/RESIDUAL.md) §3 already has U+MV and the top formula for the *separated* annulus, conditionally. D367 extends its use to the whole integral. Its warnings (no uniform inverse at h=0, nondecaying source) carry over.
* [D347](../d347/README.md) has δ³ for light modes and the full annulus, and the countermodel (see ATTACK §3).
* [D309](../d309/README.md) §3 already names the FI identity as sufficient, and shows Q-exactness alone is not.
* [D364](../d364/ORBIT-SOFT.md), [D361](../d361/MODULAR.md) and [SYMMETRY](../SYMMETRY.md) show that duality, positivity and linear supersymmetry allow a half-order. D367 must therefore win on dynamics.

## Searches

31 December 2026. Thirty web searches: SWY and later citations; D⁴F⁴ nonrenormalisation; D(−1)–D3 with constant flux or FI; noncommutative U(1) instanton partition function; Moore–Nekrasov–Shatashvili; half-integer and fractional powers of g_s; next-to-leading D-instanton amplitudes; D0–D4 in a B field; localisation in open-closed string field theory; hypermultiplet D-instantons and Ooguri–Vafa; Maccaferri–Vošmera; wall crossing at zero FI; ADHM extra states; Paban–Sethi–Stern; duality of abelian derivative corrections; stringy and D(−1)/D7 instantons; Nekrasov with α′; Basu; dissolved instantons and Born–Infeld; BV localisation; Billò et al. flux couplings; 2d-string D-instantons; D0–D4 threshold response; six-point supervertices; December 2026 listings. Four arXiv API queries by date and subject, and direct downloads of the papers above.

**Limits.** We had no citation database, so "papers citing SWY" rests on text search. We found two, 2612.27028 and 2612.31208, and no other December listing on this coupling. Papers posted in the last few days may be missed.
