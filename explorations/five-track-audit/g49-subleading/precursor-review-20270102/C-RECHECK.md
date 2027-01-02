# Recheck of the new parts of the M5 mixed-cut manuscript

A fresh AI referee, not a specialist. The brief listed the points to attack, so this is not blind. The referee did not read the other reports in this folder. It read the revised manuscript, arXiv:2612.31208 (pp. 22-24, 34), arXiv:1503.02077 (section 3.2), hep-th/9611065, hep-th/9701166 and arXiv:2004.02735 (77)-(80).

**Verdict: PASS WITHIN STATED SCOPE, after the wording changes below.** No number or formula is wrong. I tried to break the section 5 argument and could not. But its counting is stated on the wrong quantity (R1), its assumption can be discharged for the leading action (R2), one inference in section 7 needs a better reason (R3), and a few sentences misplace a condition.

Scripts, both exit 0 here and nonzero on failure:

- [c_recheck_offshell.py](c_recheck_offshell.py): one-loop bubbles integrated with off-shell numerators.
- [c_recheck_rest.py](c_recheck_rest.py): everything else.

All seven `c_` and `c_blind_` scripts named in section 9, and the D413, D414 and D416 scripts, also exit 0.

## 1. Does the cut fix the s^2 coefficient?

**Yes, under the minimal hypothesis below (PROVED given that hypothesis; the off-shell examples are exact symbolic checks).**

*Minimal hypothesis.* (a) One-loop numerators are polynomial in loop momentum, external momentum and KK masses. The only other scale is the overall tension, so there are no negative powers of m. (b) No loop sits on a massless external tensor leg. (c) The subtraction is local in six dimensions.

**Division step.** The manuscript says on-shell-equal numerators differ by `A D1 + B D2`. This needs A and B polynomial in s as well as in l, and that is true. Let `D1 = l^2+m^2`, `D2 = (l+P)^2+m^2`, and use `a=(p1-p2).l`, `u.l`, `v.l`, `l^2` as variables. Then `2P.l = D2-D1+s` and `l^2 = D1-m^2` are polynomial eliminations. The remaining relation is `4(p1.l)(p2.l) = s((u.l)(v.l)-l^2)` for u.v=2. It is monic in `a^2`, so division leaves `N0+a N1` with no 1/s. That remainder vanishes on an irreducible quadric only if it is zero.

**Degree count.** The manuscript strips `eps:K` first. That is not safe. `eps:K` contains `p1.p2=-s/2`, while the p1 and p2 inside H1 and H2 can contract with l instead. The DBI F^4 vertex does exactly this. Such a numerator divided by `eps:K` is not polynomial. Count the total dimension instead:

- The numerator has total dimension six, so A and B have at most four.
- A tadpole supplies at least `m^2 log m^2`, so cut-free terms have at most two powers of s in total.
- The target `(eps:K)s^2` has three powers.

The conclusion is unchanged. The script checks it with A containing `(p1.l)(p2.l)`, `(p1.l)^2`, `s^2` and similar terms.

**A second argument (PROVED under the same hypothesis).** By dimension, the `s^2 log m^2` coefficient is minus the coefficient of the ultraviolet `log Lambda^2` at m=0. At m=0 tadpoles vanish and that logarithm is the discontinuity. So only the massless cut matters, provided the numerators are regular as m goes to 0 and no loop sits on a massless leg. This also explains the weights 5+12+13: they are the beta=1 values in the sector table.

**Explicit off-shell tests (exact):**

| Loop, integrated off shell | s^2 log weight | s^3/m^2 weight |
|---|---:|---:|
| scalar `(eps.l.l)(K.l.l)` | 1 | 1 |
| its isotropic on-shell equivalent, `q_perp^4 -> 8(s/4-m^2)^2/15` | 1 | 1 |
| five scalars | 5 | 5 |
| two massive Dirac fields, full gamma trace | 12 | 20 |
| massive vector, `T_uu=F_ua F_u^a+m^2 A_u A_u` | 13 | 45 |
| sum | 30 | 70 |
| DBI F^4 vertex with external F1,F2 against `T_vv`, m=0 | 12 (vector) | |

The scalar and its isotropic form do differ at lower orders: `2m^4-2m^2s/3` against `16m^4/15-8m^2s/15`. That is what the argument allows.

**Cases attacked:**

- *Normal momentum* `k_g=-P+2e_6`. The h-H-H-X-X seagull brings `(k_perp.X)^2`, and `k_perp^2=s`. It gives `(eps:K) s m^2 log m^2`, one power short. The term without H vanishes because eps is traceless, and so does the spin-connection term `eps_mn Gamma^m Gamma^n Gamma^I k_I`. So the tangent stress tensor is the full h-loop-loop vertex.
- *h on an external tensor line.* The intermediate line carries p1 or p2 and is on shell. The self-energy tadpole does not depend on s, so the result is the tree term times `m^4 log m^2`. The manuscript does not mention this case.
- *h-H-H-X and h-H-X-B vertices.* They need a cubic vertex at the other end to make a bubble.
- *Cubic vertices, including H-psi-psi.* The action does contain H theta d-theta, but its on-shell three-point amplitude vanishes. In upper spinor indices, `H_1^{AB}=lambda_1(a^A lambda_1b)^B`, and the only invariants contract with `eps_ABCD` or `p_AB`. `eps(1a,1b,2,3)` and `1a p 1b` are antisymmetric in a,b, so they vanish after symmetrising. `1 p_2 2=0` and `1 p_2 3=-1(p_1+p_3)3=0`. H-X-X gives a symmetric tensor contracted with an antisymmetric one. So polynomial field redefinitions remove these vertices. PROVED.
- *Proca 1/m^2.* The vertices contain only field strengths. `<FF>`, `m<FA>` and `m^2<AA>=m^2 eta+ll` are all polynomial, so unitary-gauge 1/m^2 terms never appear.
- *If 1/m^2 were allowed, the argument would fail.* The cut-free numerator `s^2(l^2+m^2)/m^2` shifts the `s^2 log m^2` coefficient. The hypothesis is therefore necessary.

**The assumption can be discharged for the leading action.** Aganagic, Park, Popescu and Schwarz, hep-th/9701166, section 2 (1)-(4), (26)-(28) and (33)-(35), give a complete supersymmetric M5 action with one preferred direction. Put that direction on the torus. Around a flat brane, B enters the interactions only through `Ht^{mu nu}=(1/2)eps d B`, and the expansion in Ht, dX and theta d-theta is polynomial. From the quadratic action, Perry and Schwarz, hep-th/9611065 (17), let C be the curl. Then `C^3=k^2 C` and

```math
(ik_5-C)\,C\,(ik_5+C)=-\,C\,(k^2+k_5^2).
```

So `<Ht Ht>` is a polynomial over `l^2+m^2` (PROVED, exact check). The action is not manifestly Lorentz invariant, but any resulting contact terms are polynomial. Two things remain assumed: the linear coupling of h to theta is polynomial (true for a local two-derivative background), and the leading local theory is the whole theory.

## 2. Sharp cutoff

- PROVED: `R d/dR G_R=2B`, and the alpha=1/2 transform is `(4 pi/xi^2)(sin z/z-cos z)` with z=R xi. Integrating from R=0 gives the stated formula. Direct quadrature agrees to better than 1e-9. `-log m^2` has transform `4 pi/xi^2` away from zero.
- The bound `4 pi/(R xi^3)` is summable in two dimensions.
- Small gap: G_R is logarithmically singular at m=0, and the text removes the zero mode only for F. The nonzero charge comes only from rows with b nonzero, which never contain m=0. One sentence fixes it (R6).
- PROVED: for b nonzero, `m^2 >= 4 pi^2 y/V`, so no charged row lies below the cutoff when `SV<16 pi^2 y`. The bound is attained at x=0. Just below it the charge part is zero, and above it the charge part is nonzero. The non-commuting limits are stated correctly.

## 3. Absolute comparison

I agree with every factor and the sign. KNOWN results, independently rederived.

- Euclidean action `(T3/2)(g-h-K4)dphi dphi`. The cross term of `(1/2)Tr log` is `-(1/2)I`, and the 1/2 is the symmetry factor. The classical cross term, from `(T3/4)F^2` with `g^{-1}->g^{-1}-h`, is `-(T3/2)h:K4`. The ratio per scalar is `s^2/(1920 pi^2 T3) sum(-log m^2)`. Times 30 gives `s^2/(64 pi^2 T3)`, positive.
- The sign of K4 is tied to the tree term: `sqrt(det)(g+F)^{-1}_sym = g^{mn}-F^{ma}F^n_a` at this order, traceless for opposite helicity.
- Kronecker's formula (checked numerically by a theta-split sum): `-log(y|eta|^4)` plus a constant. Linear part `pi y/3`, charge-k part `2 sigma_-1 e^{-2 pi k y}`. These give `pi^2 alpha'^2 s^2/24` and `pi sigma_-1 e^{-2 pi k y}(alpha' s_E/2)^2`.
- *Extra agreement.* At fixed V, the `-log y` term gives `-(pi/2)log y`, which is the logarithm in 1503.02077 (3.11). The additive constant is not comparable.
- *Does (3.25) apply?* Yes. It is stated for one massless NSNS state and two massless open strings, with the DBI amplitude as an overall factor, and the text after (3.27) includes gravitons with photons. The opposite-helicity pair is the one with a nonzero leading amplitude. 1503.02077 (3.9) gives the same number separately: `Gamma(1-2t)/Gamma(1-t)^2=1+zeta(2)t^2+...` with `t=alpha' s/2`.
- *Inputs.* The state sum uses neither result. The comparison does use T3, the DBI coefficient and `T5 V=T3`. So it checks the product of 30 and those normalisations, not 30 alone.
- *Provenance.* `c_normalisation.py` contains this comparison. No `c_blind_` script does. Either the blind report shows it by hand, or the phrase "one of them without sight of this manuscript" must go. I could not check, because I was told not to read that report.

## 4. Planck-length counting

`V_E/alpha'=(V/l_P^2)^{3/2}/(2 pi)`, `T5 V=T3` and `V_E/(12 pi alpha')` are correct (PROVED). The mismatch is indeed expected.

But "must therefore come from terms the minimal theory omits" does not follow from the one-loop remark alone, because higher loops of the minimal theory do contain the Planck length. The conclusion survives with this count. At order s^3 relative to the tree term, L loops of the minimal theory scale as `T3^{-L} s^3 V^{3-2L}`, which is `V_E^{3-2L}` at fixed y. The exponent is odd, so it is never zero. The known coefficient scales as `l_P^9 V^{-3/2}`, while the minimal theory gives only powers of `l_P^6`. At order s^2 the exponent is `2-2L`, which is zero at L=1, and that is why the leading comparison can work.

CONJECTURE, dimensional only: `l_P^9` is the eleven-dimensional gravitational coupling, so bulk supergravity is an obvious candidate. The manuscript's list omits it.

## 5. Sections 2, 3 and 4

- Duality remark: confirmed. With vectors lowered, both forms are self-dual. Read as covectors, both are anti-self-dual. K is `-8uu` either way.
- Rank one: confirmed with separately built 8x8 gamma matrices. Both bispinors have rank one, and their images span the image of chiral u-slash. The little-group statement follows, because `H^{AB}` proportional to `a^A a^B` is the component with both indices along a.
- Units in section 4: confirmed. `q_perp^2` averages give `30/beta^4`, `20/beta^2-8` and `30/beta^4-20/beta^2+3` at the same beta, before phase space. Times beta^4 the total is 30.

## 6. Required edits, in order of importance

**R1. Section 5, second paragraph.** Replace from "With $\epsilon:K$ stripped, the leading vertices" to "never $s^2$ or higher." with:

> The leading vertices give a numerator of total mass dimension six, so polynomial $A$ and $B$ have total dimension at most four. (We count the total, not the numerator with $\epsilon:K$ stripped: $\epsilon:K$ contains $p_1\cdot p_2=-s/2$, and the momenta inside $H_1,H_2$ may instead contract with $\ell$.) Cancelling a propagator leaves tadpoles. The seagulls with one $h$, two $H$ and two loop fields are also tadpoles, including those from the normal momentum of $h$, for which $k_\perp^2=s$. A tadpole supplies at least one factor $m^2\log m^2$, so these terms have at most two powers of $s$ in total. The term we want, $(\epsilon:K)s^2$, has three. Relative to $\epsilon:K$ they contribute $s\sum m^2\log m^2$ and $\sum m^4\log m^2$, which depend on $\tau$ but never reach $s^2$. If $h$ attaches to an external tensor line, the loop is a self-energy on a massless leg and is independent of $s$.

**R2. Section 5, "Assumption" paragraph.** Replace from "**Assumption.**" to "coefficient is that of" with:

> **What this assumes.** The loop numerators must be polynomial in momenta and Kaluza–Klein masses. An inverse mass would spoil the argument: $s^2(\ell^2+m^2)/m^2$ vanishes on the cut but shifts the coefficient of $s^2\log m^2$. For the chiral tensor we can use the M5 action of [Aganagic, Park, Popescu and Schwarz](https://arxiv.org/abs/hep-th/9701166), with its preferred direction along the torus. There the tensor enters the interactions only through the five-dimensional dual field strength $\widetilde H$. With the quadratic action of [Perry and Schwarz](https://arxiv.org/abs/hep-th/9611065), equation 17, its two-point function is a polynomial divided by $\ell^2+m^2$ ([c_recheck_rest.py](../precursor-review-20270102/c_recheck_rest.py)). Off-shell loops of scalars, massive fermions and a massive vector, integrated without using the cut, give weights 5, 12 and 13, which sum to 30 ([c_recheck_offshell.py](../precursor-review-20270102/c_recheck_offshell.py)). We still assume that the leading local theory is the whole theory. A completion can add charged cut-free terms, for example from wrapped M2 states. With that assumption the nonzero-charge part of the $s^2$ coefficient is that of

If the authors prefer to keep the old assumption, the paper still passes. Then only the counterexample sentence is needed.

**R3. Section 7.** Replace "A one-loop coefficient that contains no Planck length must be proportional to $V$ at this order. The finite IIB coefficient must therefore come from terms the minimal theory omits, such as higher-derivative M5 operators and wrapped M2 states." with:

> A one-loop ratio that contains no Planck length must be proportional to $V$ at this order. Higher loops of the minimal theory do not help: relative to the classical term, $L$ loops scale as $T_3^{-L}s^3V^{3-2L}$, and the power of $V_E$ is never zero. The known coefficient scales as $\ell_P^9V^{-3/2}$, while the minimal theory gives only powers of $\ell_P^6$. So no finite loop order of the minimal theory supplies the area-independent IIB coefficient. It must come from terms the minimal theory omits. Candidates are bulk eleven-dimensional supergravity, higher-derivative M5 operators and wrapped M2 states.

**R4. Section 8, bullets two to four.** The polynomial condition is attached to the wrong statement. The two regulators agree without it. Replace the three bullets with:

> - the projected leading supervertex/stress Ward kernel equivalence and its complete physical tensor-multiplet state sum in this cut;
> - for nonzero charge, and given the conditions stated in section 5, a full-to-scalar ratio of 30 for the logarithmic Taylor coefficient and 70 at the next order, where the coefficient is $V/(24\pi)$ times the preceding one;
> - equality of the sharp-cutoff and proper-time results at fixed positive area for nonzero charge;
> - agreement of the absolute one-loop coefficient with the known disc correction and the known charge-dependent coefficient (section 6), which is a check and not a new result;

**R5. Abstract.** Replace "At fixed torus area, the logarithmic Taylor coefficient has full-to-scalar ratio 30" with "At fixed torus area, and for loop numerators polynomial in the momenta and masses, the nonzero-charge logarithmic Taylor coefficient has full-to-scalar ratio 30". Later in the same sentence replace "nonzero shape Fourier coefficient" with "a shape Fourier coefficient". After "so only the factor 30 tests the multiplet." add "With the D3 tension restored, the coefficient reproduces the known disc correction and the known instanton-charge dependence."

**R6. Section 5, after "summable over the nonzero dual lattice."** Add: "The logarithmic singularity of $G_R$ at $m=0$ does not matter, because nonzero charge comes only from rows with $b\ne0$, which never contain $m=0$."

**R7. Section 6, last paragraph.** Replace "It checks the factor 30 and its normalisation." with "It checks the product of the factor 30, the DBI coupling and the tension, not each one separately." Confirm or delete "one of them without sight of this manuscript".

**R8. Section 8, open question (i).** If R2 is adopted it is largely answered. Replace with: "(i) Does a manifestly covariant treatment of the chiral tensor, coupled to the full supergravity background, give the same cut-free terms?"

**R9. Rendering.** I did not view the page on GitHub.

- Other public repositories report that GitHub refuses `\operatorname` and shows raw TeX. It occurs in sections 3 and 5 (three places). Replace `\operatorname{diag}` with `\mathrm{diag}`, and `\operatorname{atanh}` with `\mathrm{artanh}\,` in the displays and `\mathrm{artanh}(B)` inline.
- Inside single-dollar maths, Markdown can eat the backslash of `\,` and leave a comma. This affects `\int_0^1du\,u^2(1-u)^2/2` and `ds\,\beta^5/s` (section 2), `R\,\partial_RG_R` (section 5) and `\beta\,d\beta` (section 7). Use `\ ` or no space.

**R10. Section 9.** Add `python -B c_recheck_offshell.py` and `python -B c_recheck_rest.py` to the command list.

## 7. Abstract and section 8, sentence by sentence

Supported as written: the common one-dimensional kernel, the angle- and mass-independent numerator, `30/beta^4`, the sigma_-1 statement, regulator agreement, 70, the decompactification mismatch, "already known", and every item in the "not established" list. Needing a change: the ratio-30 sentence (R5), and the regulator bullet (R4). The word "independent" in the next-order bullet also goes with R4, because that number comes from the same bubble.

## 8. What is still unchecked

- R1, R2 and R3 are my wording. If adopted, their only check is the scripts and proofs above, so they need a fresh reader.
- I did not recheck the Gibbons-West equation numbers, the Wen-Zhang crossing convention or the D416 material.
- No specialist has reviewed any of this.
