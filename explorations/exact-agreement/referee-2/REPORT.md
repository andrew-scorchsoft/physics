# Referee 2: exact agreement without clocks, tilt limit, and tails

29 December 2026. A Claude agent acting as a hostile referee. Verdicts and proofs in sections 1 to 3 were worked out from the bare
claims. `clock-free/REPORT.md` was opened afterwards (section 4). No specialist has checked any of this, and nobody has checked my own proofs.

## Verdicts

| Claim | Verdict | Label | Worth |
|---|---|---|---|
| 1, relations | Correct **with repairs**. False if "first class" only means the brackets vanish on Sigma | Repaired: PROVED. As worded: FALSE | Short proof, useful lemma |
| 1, brackets | Correct, with independent (regular) constraints and clocks that belong to B | PROVED | Useful |
| 1, headline "cannot carry any signal" | Overclaim: analytic *equations* are protected, the *range* of B's records is not | FALSE as worded | |
| 2, smooth example | Correct | PROVED | Useful |
| 2, speed x tilt <= 1, sharp | Correct, if every clock within r of B also reads tau | PROVED | Close to known (tent pitching, Petrat-Tumulka) |
| 3, exact commutation, dynamics | Correct | PROVED | Close to known (Bogoliubov's switched S-matrix) |
| 3, tail bound | Correct **with repair**: C depends on sigma/delta | Repaired: PROVED | Useful |
| 4b, converse | The tilt limit is not fixed by the signal speed; any factor is possible | FALSE | Kills the strong light-cone reading |

## 1. Claim 1

**Repaired statement (PROVED).** Let the C_a and f be analytic. Suppose the brackets close with *smooth coefficients*:
{C_a, C_b} = sum_c U_ab^c C_c, so that [X_a, X_b] = sum_c U X_c on Sigma. This is automatic if the dC_a are independent on Sigma. Then the claim holds.

*Proof.* Call a constraint "near" if its support meets A. Let f depend only on B's records. For near a, X_a f = 0 identically.
Take any word X_a1 ... X_an f. Move near letters to the right with the closure relation. Each swap gives a shorter word with a smooth
coefficient, and a near letter that reaches f gives zero. So on Sigma every word is a smooth combination of words with no near letter.
Those involve no record of A, and their letters do not move A, so they take the same values at s and s'. If f = 0 along the orbit of s, all of them
vanish at s, hence at s', hence every word vanishes at s'. Along one flow line of one X_a each word is analytic in the flow time
and has all derivatives zero, so it stays zero. Repeat along the finite chain of flow lines to any orbit point. QED

This settles the technical worries. No manifold structure, constant rank, non-singular Sigma, complete flows or finite lattice is needed,
because every word is finite and continuation is only ever along one interval. Smooth closure is the one thing that is needed.

**Counterexample to the wording (PROVED, `r1_claim1.py` attack 1).** Records a, u, m, b with momenta; A = {a}.

    C_a = p_u + a p_m,     C_b = p_b (m^2 + p_b^2).

{C_a, C_b} = -2 a m p_b vanishes on Sigma = {p_b = 0, p_u + a p_m = 0}, which is smooth and preserved by both flows. Everything is
polynomial. No constraint meets both a and b. Start with every record zero. If a = 0, m never moves and b never moves, so "b = 0" holds
along the orbit. If a = 1, C_a moves m and then C_b moves b. The coefficient would have to be -2am/(m^2+p_b^2), which is singular.

**The range of a history does carry signals (PROVED, attack 2).** C_a = p_u + a(1+w^2)p_w, C_b = p_b + (1+w^2)p_w. These are polynomial,
commute exactly and are independent. From zero data with a = 0, B's clock b can only reach pi/2. With a = 1 it reaches
every value (40 in the run). So the *set* of B's readings depends on a record that no constraint joins to B. No analytic equation among B's
records notices, but an inequality does. Flows here are incomplete. I have not settled whether complete flows remove this for analytic constraints.

**Bracket part.** At fixed s, dF_B kills every tangent of Sigma supported off S(B), so dF_B = (covector on S(B)) + sum lambda_a dC_a. Brackets with
constraints vanish on Sigma, so {F_B, F_B'} is the bracket of two covectors on disjoint supports, zero. This needs the clocks named in F_B to be in
B, and them to fix the quantity. "All readings" means all readings reached by continuation along the orbit.

**Empty or trivial?** Not empty. Examples: commuting neighbour energies mixed by a state-dependent matrix (check 3: far changes broke the
relation by 2e-15 over 24 orbit points); lattice Gauss laws, which are truly non-abelian; 3D gravity as lattice BF theory. Constraints can always be
made commuting locally in *phase space*, but not in general with finite range in *space*, so "decouple everything" is not available.
The theorem is still short: it says finite range plus closure lets you reorder the flows. In the regular examples I know, there are no travelling modes.

**Real lattice gravity?** It applies to exact finite-range cases (3D flat or homogeneous-curvature models), where it is no surprise. Standard 4D
discretisations do not close, so it says nothing about them as they stand. It does not cover changing triangulations, graph-changing quantum
constraints, second-class systems with non-local Dirac brackets, or discrete-time theories without constraints.

## 2. Claim 2

- **Existence.** I built a second example with no bounded records: K_x = p_x + lam(1+w_x^2)pi_x - lam(1+w_{x-1}^2)pi_{x-1} + f_x(T_x) chi(c_x) chi(c_{x-1}) G_x,
  c_x = arctan w_x - lam(T_x - T_{x+1}), G_x a swap generator, f_x smooth pulses, chi a bump. All brackets vanish exactly
  on the whole phase space (`r2_claim2.py`). Its flows are incomplete.
- **Limit on such examples (PROVED).** If K_x = p_x + h_x(T,q) closes for *all* T with complete flows, no signal passes 2r even when only smooth:
  advance the clocks near B first, then the rest. So a smooth example must forbid large tilts somehow.
- **Tent bound.** Raise a plateau of radius r at height tau with slope just below delta. Advanced sites lie within tau/delta + r and read data
  within tau/delta + 2r. The rest is raised without acting on B, inside the convex set of allowed T. Correct. Without the plateau the
  statement is ill-defined, since "B at tau" would still depend on its neighbours' readings.
- **Sharpness.** Swap gates with one layer per clock unit: paths agree exactly for tilt 0.999 and disagree by 0.59 at 1.05. After 12 units the record
  comes from exactly 12 sites away. Product 1 is a supremum: pulses have width, so it is approached and not reached.

## 3. Claim 3

- **Commutation.** On a finite system K_x = V(-i d/dT_x)V^{-1}, so it is exact, for any tilt, and entire in T. Checked: curvature 4e-6 to 1e-10 against commutators of 0.7.
  With equal clocks sum hhat_x = H to 2e-12; the single hhat_x is *not* h_x, only an average of its evolved copies.
- **Tail (PROVED), n >= 1.** Chains of m overlapping terms cost (2J kappa)^m. Bounding every switch by 1 except the last gives

      tail(n) <= J exp(sigma^2 / 2 delta^2) sum_{m>=n} (m^m/m!) (2 kappa J delta)^m <= C (delta/delta*)^n,
      C = J exp(sigma^2 / 2 delta^2) / (1 - delta/delta*).

  delta* = 1/(2 e kappa J) is right, with kappa not counting the term itself. The bound is uniform in system size.
- **Repair.** C is not a constant. At delta = 0 the claim as worded would give zero tail; the actual first-step tail is 0.11 at sigma = 0.3 (J = 1).
  Since a smaller tilt satisfies a larger bound, use min over delta' in [delta, delta*). Large sigma costs only a prefactor, never the rate, but it is
  huge: about e^{sigma^2/(2 delta*^2)}. The practical choice is sigma <= delta*.
- **delta* is not the threshold.** It is a sufficient value. In a 7-spin chain tails still fell clearly at 5 delta* and only flattened near 10 delta*.
- **Infinite systems.** With tilt <= delta < delta* everywhere, the finite-volume limits converge in norm uniformly, and hhat_x is real-analytic in
  any finite set of clocks (making finitely many clocks complex adds a bounded local term). This step is a sketch. With clocks bounded above but large tilts,
  the limit exists by Lieb-Robinson, without a uniform rate. If clock readings grow without limit away from x, faster than 1/speed, the
  switched region can outrun the signal for ever and I know no reason for a limit to exist. "K_x commute" is then only formal.
- **Clocks far apart elsewhere.** If the tilt bound holds only out to distance R, the total reaching past R is at most C(delta/delta*)^R. Harmless.

## 4. `clock-free/REPORT.md`, line by line

Errors:
1. **Lemma 1 (line 29), "weak closure is enough": FALSE.** Vanishing brackets on Sigma do not give [X_a,X_b] = sum c X_c with usable c, and the span need not have constant
   dimension. See attack 1. Add "with smooth coefficients, or independent constraints". Theorem 1, the no-go in the short answer and the hypotheses list (line 144)
   inherit this. Line 43 ("does not use independence") is true only with smooth closure stated.
2. **"Cannot carry any signal" (line 142; also lines 7 to 12): overclaim, and against its own definition.** Section 1 says B sees the whole set pi_B(O). Attack 2 changes that set. Section 2 "Limits" admits this,
   the headline does not. Say "cannot change any analytic relation among B's records".
3. **Theorem 3's C (line 97)** hides exp(sigma^2/2 delta^2). The proof has it, in C_a with a = 1/delta and in "the factor left over".
4. **3d, first bullet (line 105), "commutator of order (delta/delta*)^n (PROVED)".** True only while tilts stay below delta*. The operators act on all clock readings, and
   at large tilt the cut-off constraints disagree at order one: 1.27 at 60 delta*, n = 2 (`r5_cutoff.py`). Also, the curvature
   contains d(tail)/dT, which the written proof does not bound. Label it a sketch until that line is added.

Smaller points:
5. Lemma 1 flows every constraint once. On an infinite lattice take finitely many, or use the word proof above.
6. Theorem 2 should say that all clocks within r of B read tau. The proof has the plateau, the statement does not.
7. Line 101, "constraints force H psi = 0": right, but empty unless zero is an eigenvalue of H (or a continuous-spectrum treatment is given).
8. Line 124, "we know no other kind" of exactly closed theory: lattice Gauss laws and lattice BF theory are other kinds, and the report cites the latter.
9. `nogo_check.py` is weak evidence. Its deliberately broken control gives 2e-5 at 200 flows, while the intact run reaches 1.2e-4 at 1,000 flows (reproduced). Do not lean on it.
10. Line 136, "Theorem 1 rules out any strictly local analytic one": it rules out only ones that carry signals.
11. "The four things cannot all hold" is a statement about continuous constraint flows, so say that in the short answer.

Holds up:
- Example 3a is right. I checked all brackets by hand; the damping factors make the flows complete, and closure has smooth coefficients. It is better than mine.
- Corollary, quantum version (either order of flows works), Theorem 2, sharpness 1/(delta+w), the clock-free link form, "depends only on differences".
- `smooth_chain.py`, `tails.py` and `nogo_check.py` reproduce the quoted numbers. I did not rerun `flips.py` or `spins.py`.
- Quotes: the "non-local" sentence in Bahr-Dittrich-He and section 1.5.3 of Petrat-Tumulka are as described. Other citations not checked.

Missing credit:
- **Tent pitching** for hyperbolic equations: raise one site at a time, front slope below 1/c, so that the local problem is well posed (for example Gopalakrishnan, Schoeberl and
  Wintersteiger, arXiv:1604.01081). It assumes the speed and derives the slope; Theorem 2 goes the other way.
- **Petrat and Tumulka** Theorem 8 with its domain-of-dependence section (7.1) is close to Theorem 2 and should be cited there, not only in the list.
- **Bogoliubov's S(g)** with a switching function: hhat_x is its functional derivative. From memory, source not opened.

## 5. Physical reading

**(a)** *If a lattice theory of gravity has continuous-time constraints that each touch finitely many neighbouring records, are analytic, and close exactly with smooth coefficients,
then a change in one region cannot alter any analytic relation among records that no single constraint joins to it, so it has no gravitational waves crossing many
sites.* It does not forbid: approximate closure, exponential tails, switches or finite moves, changing lattices, Dirac brackets with tails, the continuum
theory, or far data limiting how long a local history lasts.

**(b) The converse is FALSE (PROVED by example, `r4_converse.py`).** Take pulses spaced g apart applying E, O, O^-1, E^-1 in turn, where E and O are
rotations on even and odd bonds. Each site's advance has range one. Advances agree exactly for tilts below g (less the pulse width) and disagree at order one
at 3.5g. Yet no data ever moves more than 2 sites, for any duration and any g. So speed (beyond a fixed offset) is 0 and the tilt limit is as small as we like. Add one swap layer per clock unit and the
speed is about 1 while the limit is still g. So speed x tilt can be any number from 0 to 1.
The same net evolution in the first case also has the family h = 0, with unlimited tilt. So the tilt limit belongs to the chosen family of
local advances, not to the dynamics.

*What is true (PROVED, conditional).* Agreement implies a cone: speed <= 1/delta. In the other direction, switch each term h_y on only until T_y, as in Claim 3 with a sharp or compactly supported
switch of width sigma. Suppose every such switched evolution moves data at most r0 + v't in time t. A signal from x reaches distance d no earlier than (d-r0)/v' and finds terms there on only until
delta d + sigma. It therefore stops by d = (r0 + v' sigma)/(1 - v' delta). So exact, finite-range agreement exists for every tilt below 1/v'.
Here v' is the speed of the *switched* evolutions, and it can exceed the true speed v by any factor, because switching spoils cancellations. If v' = v, cone and tilt match exactly.

*Open.* Take the best tilt over all families, of any finite range, that share the same equal-clock evolution. Is it 1/v up to a fixed factor? CONJECTURE for one-dimensional quantum chains, where
strictly local evolutions can be cut in two with a wall about as wide as their reach. This is the question to pursue: it would make the cone
a property of agreement itself.

**(c) More than Lieb-Robinson plus Tomonaga-Schwinger?** Slightly. Claim 3 is those two combined, and in field theory this is Bogoliubov's construction. Claim 2's direction is different: it takes agreement
and finite range as input, with no bound on the energies h_x, and gets a strict speed limit. Lieb-Robinson needs bounded terms and gives only tails. But the proof is domain of dependence plus path independence, a familiar pair.
Calling the light cone "the condition for agreement" is not justified: agreement up to tilt delta is sufficient for a cone, and the actual cone may be much narrower.
Claim 1 with Claim 3 is the more distinctive pair: exact locality and exact agreement kill signals, and exponential tails restore them.

**Bar.** Not met. This is a useful step for lattice and simplicial canonical gravity once items 1 to 4 are fixed and a full literature search is done. I made two web searches, not a full one.

## 6. Scripts

| Script | What it does |
|---|---|
| `r1_claim1.py` | two attacks on Claim 1, one honest check with state-dependent structure functions |
| `r2_claim2.py` | path spread against tilt, reach, symbolic brackets of the second smooth example |
| `r3_claim3.py` | curvature, equal-clock limit, tails against the bound from 0 to 10 delta* |
| `r4_converse.py` | zero or unit speed with arbitrarily small tilt limit |
| `r5_cutoff.py` | cut-off constraints at small and large tilt |

Outputs are in the matching `.txt` files. The word proof, the repaired bounds and the section 5 results have not been checked by anyone else.
