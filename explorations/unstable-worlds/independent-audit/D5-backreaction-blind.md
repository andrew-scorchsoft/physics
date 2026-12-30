# Does back-reaction of the unit flux step spoil epsilon ~ delta^2 ?

Setting: arXiv:2610.08939, M5 on S_1, n1 -> n1-1, near p1, p2. N := |n2| ~ 1/delta. kappa^2 = l_5^3, wall tension sigma = (3/kappa^2)(k_- - k_+) when flat.
epsilon_true is defined by H_wall^2 = 2 k_+ k_- epsilon_true.

## Answer

    epsilon_true = epsilon_probe + C/N + O(1/N^2),   C = +0.163259 (p1),  +0.170937 (p2)   (SU(3)-smeared wall)

The O(delta) term does not cancel. It is positive and is of order 1/delta times the tuned value.
The number is reliable only for the smeared wall; for a localised M5 all KK levels enter at the same order (section 5).
The tuning can be restored by choosing different integers, because the flat-wall line is n1 = nu* N + b instead of n1 = nu* N (section 6).

## 1. Theory and checks against the paper  [derived; checks symbolic/numerical]

Fields: u_i = ln alpha_i^2 (3) plus **one scalar the paper's potential omits**: C_3 = (z/4) psi~, since d psi~ = 4(j1j2+j1j3+j2j3).
(The other invariant 3-form, psi = d j_i, is a Stueckelberg mode of the vectors and is not needed.) The paper's harmonic G puts z at its minimum in a vacuum, but z moves across the wall.
G_int = g1 j2j3 + g2 j1j3 + g3 j1j2, g = (16 pi n1 + z, 16 pi n2 + z, z). With P = a1a2a3, a_i = alpha_i^2, l_P = 1, reference volume pi^3/2, L = R/2 - G_ij dphi dphi/2 - V:

    V = P^{-2/3}(-R6/2 + |G|^2/4),  G_uu = 1/2 delta_ij + 1/3,  G_zz = 1/(8P),  kappa^2 sigma = 8 pi a1 P^{-4/3}

The SU(3) average of the delta-current of an M5 on S_1 is exactly proportional to j2^j3 (every invariant 2-form must integrate over it as over S_1), so only g1 jumps, by one unit, and z is continuous.
Checks: G_uu equals the paper's kinetic matrix; V_n1/(4 sigma k) equals the paper's rho_{S1} and is 1 at both published points; R/L = 1.837 at p2 (paper: 68/37 = 1.838);
l4^4 rho = 3332 eps/N^2 at p2 (paper's "~5000 delta^2/n2^2" with eps = 1.58 delta^2).

## 2. Second-order formula  [PROVED within the smeared 5D theory, by the derivation here; no independent referee]

Subtract the Hamiltonian constraints 6A'^2 = phi'^2/2 - V + 6H^2 on the two sides, with [A'] = -sigma/3, [phi'] = G^{-1} d sigma (bars = mean of the two sides):

    4 sigma(phi_w) Abar' = V_n(phi_w) - V_nn/2 - phibar'.d sigma

First order is the probe condition 4 sigma k = V_n. At second order Abar' = k + H^2/2k + sigma/6, and phi_w - phi_+, phibar' come from linear response
(outside e^{-Delta r}, inside e^{(Delta-4) r}, Delta_i = 2 + nu_i, nu_i = sqrt(4 + m_i^2 L^2)). With orthonormal mass modes, s_i = d_i sigma, t_i = d_i V_n/(Delta_i k):

    4 sigma k C = sum_i [ (s_i - t_i)^2/nu_i + t_i^2/2 ] - V_nn/2 - (2/3) sigma^2

Here "charge couples to the mean field" is the -V_nn/2, "tension responds to moduli" is (s-t)^2.

## 3. Would-be cancellation, tested

* Off shell, identically: **V_nn = |d sigma|^2 - (4/3) sigma^2** (symbolic, holds once z is included). This is the flat-space no-force property of parallel M5s. It removes part of the O(delta) term and leaves

      4 sigma k C = sum_i (t_i - s_i) [ (t_i - s_i)/nu_i + (t_i + s_i)/2 ]

* So C = 0 if t_i = s_i, i.e. d_i V_n = Delta_i k d_i sigma for every mode. That is exactly what a (fake) superpotential linear in n with sigma = Delta W gives
  (V = |dW|^2/2 - 2W^2/3, W = -3k: d_iV_n = (w_i+4k)s_i, w_i = (Delta_i-4)k). Then epsilon = 0 to this order. PROVED (algebra).
* Control: D3 in AdS5xS5 (breathing mode, Delta = 8): t = s, C = 0 exactly.
* Flag: the condition fails. t/sigma vs s/sigma: p1 (0.724 v 0.426), (0.280 v -0.021), (1.445 v 1.445), (0.984 v 1.031); p2 (-0.834 v -0.557), (-1.170 v -0.923), (0.653 v 0.820), (1.150 v 1.225).
  Extremality rho=1 fixes one number only; it does not give a superpotential relation mode by mode.
* m^2L^2 at p1: 1.95, 8.27, 25.3, 55.4; at p2: 2.11, 18.4, 27.9, 50.6. All positive, so the singlet response is well defined.

## 4. Independent evaluation: full nonlinear walls  [NUMERICAL]

Two boundary-value problems which do not use the formula (scripts/wall.py): (F) find the n1/n2 at which an exactly flat static wall exists and evaluate the probe epsilon there (expect -C/N);
(D) at epsilon_probe = 0 solve the O(5) bubble with regular centre and read H = 1/a_wall.

| | N=200 | 400 | 800 | extrapolated | formula |
|---|---|---|---|---|---|
| p1 (F) -N eps_probe | 0.163616 | 0.163437 | 0.163348 | 0.1632587 | 0.1632587 |
| p1 (D) N eps_true | 0.163074 | 0.163168 | 0.163214 | 0.16326 | |
| p2 (F) | 0.171406 | 0.171171 | 0.171054 | 0.1709368 | 0.1709368 |
| p2 (D) | 0.170564 | 0.170752 | 0.170845* | 0.17094 | |

*solver hit its node limit without meeting tolerance; the value is on trend.
p1 at N=100 gives no solution: the vacuum branch folds at n1/n2 = 0.78695, so the inner vacuum exists only for n2 > 112.

Other prescriptions, not equal to H: 1 - sigma(phi_+)/(3 Delta k) with exact vacua gives +3.05/N (p1), +2.89/N (p2), because it leaves out scalar-gradient energy and the response of sigma.
Freezing z at its instantaneous minimum (the paper's three scalars) gives 0.182, 0.185: wrong by about 10%.

## 5. What smearing misses

The localised M5 sources all KK harmonics. Each is first order in 1/N with mass ~ 1/R ~ 1/L, so each feeds the *same* order 1/N in epsilon. There is no parametric suppression, as R/L ~ 1.8.
Hence: scaling C/N robust; the sign and value of the full C are **not** established. Expected (not computed) structure: the singlet sum plus analogous sums over non-singlets;
the leading UV divergence cancels by the flat-space no-force identity. We know of no mechanism making the full C vanish; C_full = 0 would be an accident. CONJECTURE.
If any KK mode coupled to the wall is below BF, nu_i is imaginary and there is no stationary wall response, so C is undefined.
Other corrections are smaller (power counting, not computed): bulk R^4 ~ (l_P/R)^6 ~ N^-2; M5 worldvolume loops ~ N^-2; bulk loops ~ N^-3. The N^-2 ones do change the O(1) coefficient of delta^2 after retuning.

## 6. Consequences

As written (fluxes tuned with epsilon_probe): epsilon_true ~ C delta, so rho_Lambda l4^4 ~ delta^3, not delta^4, and R/l4 ~ (rho l4^4)^{-1/3}, i.e. rho_Lambda ~ l4^-1 R^-3: the relation rho ~ R^-4 is lost.
If the full C were negative, those vacua would have no expanding bubble at all.

Benchmark near p2 (N = 1.08e31 from L = 37 um; needs eps = 3.0e-62): with smeared C, eps_true = 1.6e-32, rho l4^4 = 4.6e-91, i.e. 5e29 times too large.
Keeping such untuned fluxes and demanding the observed rho would need N ~ 9e40, L ~ 300 km, R ~ 550 km.

**Retuning works.** epsilon_true = a (b + nu* N - n1)/N + D/N^2 + ..., b = C/a = 0.0908 (p1, a=1.80), 0.1083 (p2, a=1.58; n1/|n2|) in the smeared theory. One needs 0 < N(nu* N + b - n1) + D/a = O(1): *inhomogeneous* approximation.

Lemma (PROVED): for irrational nu, any real b and any c>0 there are infinitely many (N,n1) with c < N(nu N + b - n1) < 3(c+1).
Proof: let q_k be convergent denominators. The points nu N mod 1, N in a block of q_k+q_{k+1} consecutive integers starting at q_{k+1}, have gaps at most ||q_k nu|| < 1/q_{k+1} (three-gap theorem).
So some N in [q_{k+1}, 3q_{k+1}) has nu N + b - n1 in the interval (c/q_{k+1}, (c+1)/q_{k+1}]. Multiply by N; let k grow.
The other sign follows by nu,b -> -nu,-b, so the sign of C and D does not matter.

Thus, given a regular 1/N expansion with any finite C, D, infinitely many flux pairs have 0 < eps_true ~ delta^2. rho ~ delta^4 ~ R^-4 and L, R of tens of um survive (R ~ (eps N^2)^{1/4}: L = 15, 27, 48 um for eps N^2 = 0.1, 1, 10).
The integers are different, and generically have eps_probe = -C/N < 0 in the smeared case: the right vacua are those the probe test calls *stable*.
Identifying them at N ~ 1e31 needs the full C to about 31 digits and D to O(1): existence only, not a computable example.

Explicit test (full nonlinear bubbles, scripts/retune.py):

| | n1, abs(n2) | eps_probe | eps_true | N^2 eps_true |
|---|---|---|---|---|
| p1 paper-style | 191, 240 | +9.9e-5 | 7.8e-4 | 45 |
| p1 shifted | 211, 265 | -6.0e-4 | 1.36e-5 | 0.95 |
| p2 paper-style | 206, 231 | +1.2e-4 | 8.6e-4 | 46 |
| p2 shifted | 207, 232 | -6.1e-4 | 1.2e-4 | 6.7 |

## 7. Status
Paper's own caveat (KNOWN): its footnotes say probe and 5D sigma_crit agree "to a precision delta" and that back-reaction might affect the estimates. This calculation shows that it does, in the smeared theory.
Not done: non-singlet KK sum; cut-off-brane boundary conditions; literature search; independent referee.
Scripts: scripts/model.py, pert.py, wall.py, checks.py, retune.py, with *_output.txt. The wall output was from a run with N=100..800 (about 3 min); the script now runs N=200..800, slightly over the one-minute guide.
