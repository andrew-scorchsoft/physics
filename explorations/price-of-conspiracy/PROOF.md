# Proofs

Written by AI on 26 December 2026. **No specialist has read any of it.** See README.md for how it was checked and what was already known. **Theorems A and B are KNOWN, and so are the game in section 6 and the fact that its classical value falls exponentially** (Bankston, [2212.09933](https://arxiv.org/abs/2212.09933)). We found no earlier example of Theorems C and D, of the explicit bounds in section 6, or of E. Logs are base 2 and entropies are in bits, unless we write ln.

## 0. Setting

Two parties get settings x, y with distribution μ(x,y) and give outcomes a, b with probabilities p(ab|xy). All sets are finite.

- **Local model.** A hidden variable λ, independent of the settings, with p_L(ab|xy) = Σ_λ r(λ) P(a|x,λ) Q(b|y,λ). Call the set of these correlations LOC.
- **Conspiratorial model.** The same, except that λ may depend on the settings: p(ab|xy) = Σ_λ q(λ|xy) P(a|x,λ) Q(b|y,λ). The joint distribution of λ and the settings is unrestricted, which is formally the same as letting the settings influence λ. Hall and Branciard call that "retrocausal". Stricter kinds of conspiracy cost at least as much and sometimes more. For CHSH at the quantum maximum they find 0.046 bits when unrestricted, 0.080 for ordinary common causes, and 2 bits if λ fixes the settings outright, which is what they call superdeterministic. **So every lower bound here applies to all of them, and every upper bound only to the unrestricted kind.**
- **Conspiracy cost.** C_μ(p) = the least mutual information I(λ;XY) of any conspiratorial model that gives p exactly at every setting with μ(xy) > 0. Settings that never occur don't count.
- **Bell evidence.** E_μ(p) = min over p_L in LOC of Σ μ(xy) D(p(·|xy) ‖ p_L(·|xy)). Van Dam, Gill and Grunwald call this the statistical strength of the test. It's the average evidence per run, in bits, against the best local model.

## 1. Theorem A: the conspiracy costs exactly what the evidence is worth (KNOWN)

This is Theorem 1 in Appendix B of Grudka and others, "Quantifying Contextuality" ([1209.3745](https://arxiv.org/abs/1209.3745), PRL 2014), in other words. They prove it for contextuality at any fixed distribution of settings, and Bell tests are a special case. They don't mention conspiracies about settings. We found the proof below before we found theirs.

**Theorem A.** *C_μ(p) = E_μ(p), for every p and μ.*

**Proof.** *Cost is at least evidence.* Take a conspiratorial model. Let q(λ) = Σ μ(xy) q(λ|xy), so that I(λ;XY) = Σ μ(xy) D(q(·|xy) ‖ q). For fixed (x,y), feed λ through the channel that outputs (a,b) with probability P(a|x,λ)Q(b|y,λ). It turns q(·|xy) into p(·|xy), and turns q into some p_L(·|xy). That p_L is local, because q doesn't depend on (x,y). Relative entropy can't grow under a channel, so I ≥ Σ μ D(p‖p_L) ≥ E_μ(p).

*Cost is at most evidence.* Take a local p_L with finite Σ μ D(p‖p_L). Write it with deterministic responses, a = f_λ(x) and b = g_λ(y), and weights r(λ). Define

    q(λ|xy) = r(λ) p(ab|xy) / p_L(ab|xy),   with a = f_λ(x), b = g_λ(y).

Group the λ by the outcome they give at (x,y). Each group has total weight p_L(ab|xy) under r, so it has total weight p(ab|xy) under q. So q is a probability distribution and reproduces p. Also D(q(·|xy) ‖ r) = D(p(·|xy) ‖ p_L(·|xy)), because the ratio depends only on the group. Mutual information is the smallest average relative entropy to any fixed reference, so I ≤ Σ μ D(q(·|xy) ‖ r) = Σ μ D(p ‖ p_L). LOC is compact and D is lower semicontinuous, so a best p_L exists. ∎

**Remarks.**
1. Nothing used two parties. Swap LOC for any set of correlations made by mixing a fixed list of allowed responses, such as many-party local models or noncontextual ones, and the same proof works.
2. The second half says how a cheapest conspiracy works. Take the local model that fits best, then lean on the hidden values that happen to give the right answers.

## 2. Theorem B: no conspiracy costs more than the entanglement (KNOWN)

Horodecki and Murta prove more than this ([1407.6999](https://arxiv.org/abs/1407.6999), Theorem 2), for many copies and with preparation allowed first.

**Theorem B.** *If p comes from local measurements on a state ρ, then C_μ(p) ≤ E_R(ρ), the relative entropy of entanglement. For a pure state that is the entanglement entropy S.*


**Proof.** Let σ be a separable state. The same measurements on σ give a local p_L. For each (x,y), D(p‖p_L) ≤ D(ρ‖σ), because measuring is a channel. Average over μ, minimise over σ, and use Theorem A. For pure states E_R = S (Vedral and Plenio, 1998). ∎

A cruder bound needs no quantum theory. Let λ be the pair of outcomes, chosen after the settings. Then the cost is at most the entropy of the outcomes.

## 3. Theorem D: a game quantum players nearly always win and classical players nearly never do

Let D ≥ 1, d = 2^D, T = F_2^D, and χ_c(t) = (-1)^{c·t} for c, t in T. Let H = {χ_c} inside the cube {±1}^d of sign functions on T.

**The game G(D; m, q, η).** The referee picks

- u, uniform in {±1}^d
- c_1, ..., c_m, independent and uniform in T
- g_1, ..., g_m, independent standard Gaussians
- f(t), independent signs, each equal to -1 with probability η.

Put G(t) = m^{-1/2} Σ_i g_i χ_{c_i}(t) and z(t) = f(t) sgn G(t). Alice is told the coset x = uH. Bob is told y = uzH. Alice answers with one element u_A of x and Bob with one element v_B of y, so each has d possible answers. Let L be the set of sums c_J = Σ_{i in J} c_i over subsets J of {1..m} with at most q elements. **They win if u_A v_B = z χ_c for some c in L.**

**Theorem D.** *With m = ⌈2^{√D}⌉, q = ⌈D^{1/4}⌉ and η = D^{-1/4}, as D grows:*

1. *players who share a d-dimensional maximally entangled state can win with probability 1 - O(D^{-1/8})*
2. *no classical players, with any shared randomness, win with probability above d^{-1 + O(D^{-1/4} log D)}.*

### 3.1 The quantum strategy

They share Σ_t |t⟩|t⟩/√d. Alice measures in the orthonormal basis {uχ_a/√d} and answers uχ_a. Bob uses {uzχ_b/√d} and answers uzχ_b. The bases depend only on the cosets. These vectors are real, so

    Pr(a,b) = (1/d) (⟨uχ_a, uzχ_b⟩/d)² = (1/d) ẑ(a+b)²,   ẑ(c) = d^{-1} Σ_t z(t)χ_c(t).

The answers multiply to zχ_{a+b}, so Pr(win) = Σ_{c in L} ẑ(c)². In L²(T) with normalised counting measure, that is 1 - dist(z, span{χ_c : c in L})².

Let s_q be the Hermite expansion of sgn cut off at degree q. Then h(t) = s_q(G(t)) is in that span, since each product of at most q of the χ_{c_i} is a χ_{c_J} with |J| ≤ q (repeats cancel in pairs). For each t, given the c_i, G(t) is exactly a standard Gaussian. So by Minkowski's inequality, in L² over T and the referee's choices,

    ‖z - h‖ ≤ ‖(f-1) sgn G‖ + ‖sgn G - s_q(G)‖ = 2√η + √(τ_q),

where τ_q = Σ_{k>q} (squared Hermite coefficients of sgn) = Σ_{2j+1>q} (2/π) binom(2j,j) / (4^j (2j+1)) = O(q^{-1/2}). So Pr(win) ≥ 1 - (2√η + √τ_q)² = 1 - O(D^{-1/8}). ∎(1)

### 3.2 A formula for classical players

By convexity, take deterministic players. Let A = {u : Alice picks u when told uH} and define B the same way. Each contains exactly one element per coset, so both have density α = 1/d in the cube. The choice of u is independent of z.

For fixed z and J, write u_A = uχ_a and v_B = uzχ_b. They win through J when a + b = c_J. Replacing u by uχ_e shifts a and b by the same e, so whether a + b = c_J depends only on the coset, and each value of a is equally likely. So

    Pr(win through J) = d · Pr(a = 0 and b = c_J) = d · Pr(u in A and u z χ_{c_J} in B).

Expand 1_A and 1_B in the characters w_S(u) = Π_{t in S} u(t), for S inside T:

    Pr(win through J) = d Σ_S Â(S) B̂(S) λ_J(S),   λ_J(S) = E Π_{t in S} z(t) χ_{c_J}(t).

Given the c_i, the factor Π_S χ_{c_J}(t) is a fixed sign. So, for η ≤ 1/2,

    |λ_J(S)| ≤ (1-2η)^{|S|} · E_c | E_g Π_{t in S} sgn G(t) |.      (*)

### 3.3 Lemma: signs of almost independent Gaussians

**Lemma.** *Let G_1..G_ℓ be jointly Gaussian, with mean 0, variance 1 and covariances at most ε in size, where 8e·ε·ℓ ≤ 1. Then |E Π sgn G_t| ≤ (50 ε ℓ)^{ℓ/2}.*

**Proof.** Let I + K be the covariance. Its off-diagonal part has operator norm at most εℓ ≤ 1/(8e) < 1/8. Relative to independent Gaussians x, the density is det(I+K)^{-1/2} exp(½ xᵀMx) with M = I - (I+K)^{-1} = K - K(I+K)^{-1}K. Since ‖K e_t‖ ≤ ε√ℓ, the second term has entries at most (8/7)ε²ℓ ≤ ε/7. So |M_ts| ≤ 2ε off the diagonal and |M_tt| ≤ ε/7.

Fix the sizes |x_t| and average over the signs σ_t. We need E_σ [Π σ_t · exp(Σ_{t<s} M_ts |x_t||x_s| σ_t σ_s)]. Expand the exponential. A term with k factors survives only if every index t appears an odd number of times, so 2k ≥ ℓ. Hence with κ = ⌈ℓ/2⌉ and Y = Σ_{t<s} 2ε|x_t||x_s| ≤ εℓ|x|², the average is at most Σ_{k≥κ} Y^k/k! ≤ (Y^κ/κ!) e^Y. The diagonal of M adds a factor of at most exp(ε|x|²/14). The total exponent is at most (εℓ + ε)|x|² ≤ |x|²/4. Now

    E[ |x|^{2κ} e^{|x|²/4} ] = 2^{ℓ/2} 2^κ E|x|^{2κ} = 2^{ℓ/2} 2^κ Π_{j<κ} (ℓ + 2j) ≤ 2^{ℓ/2} (4ℓ)^κ.

With κ! ≥ (κ/e)^κ ≥ (ℓ/2e)^κ and det(I+K)^{-1/2} ≤ (8/7)^{ℓ/2}, the total is at most (16/7)^{ℓ/2} (8eεℓ)^κ ≤ ((16/7)·8e·εℓ)^{ℓ/2} ≤ (50εℓ)^{ℓ/2}. The step from κ to ℓ/2 used 8eεℓ ≤ 1. ∎

**Use.** Given the c_i, the covariance of G(t) and G(s) for t ≠ s is m^{-1} Σ_i χ_{c_i}(t+s), an average of m independent fair signs. By Hoeffding, it exceeds ε with probability at most 2e^{-mε²/2}. Over all pairs in S, with ℓ = |S|, (*) gives

    |λ_J(S)| ≤ (1-2η)^ℓ [ ℓ² e^{-mε²/2} + (50εℓ)^{ℓ/2} ]   whenever 8eεℓ ≤ 1.      (**)

### 3.4 Adding up

Split the sum over S by size, with ℓ_1 = δ ln d, δ = D^{-1/4}, and ℓ_2 = (ln d)/(2η).

- **|S| ≤ ℓ_1.** (Use the whole-number part of ℓ_1.) Use |λ| ≤ 1, Cauchy-Schwarz and the level-k inequality (O'Donnell, *Analysis of Boolean Functions*, section 9.5): for a set of density α and k ≤ 2 ln(1/α), Σ_{|S|≤k} Â(S)² ≤ α² (2e ln(1/α)/k)^k. That bound grows with k in this range. The contribution is at most d · d^{-2} (2e/δ)^{δ ln d}.
- **ℓ_1 < |S| ≤ ℓ_2.** Σ_S |Â B̂| ≤ (αα)^{1/2} = 1/d by Parseval. The contribution is at most the largest |λ_J(S)| in this range.
- **|S| > ℓ_2.** |λ| ≤ (1-2η)^{ℓ_2} ≤ e^{-ln d} = 1/d, so the contribution is at most 1/d.

Take ε = m^{-1/4}. Then mε²/2 = √m/2 ≥ 2^{√D/2}/2, which is far larger than D. Also ℓ_2 ≤ D^{5/4}, so 8eεℓ_2 → 0 and (50εℓ)^{ℓ/2} ≤ (50 D^{5/4} 2^{-√D/4})^{ℓ_1/2} = 2^{-Ω(D^{1/2} · D^{3/4})} = 2^{-Ω(D^{5/4})}, far below 1/d. So for each J

    Pr(win through J) ≤ d^{-1} (2e/δ)^{δ ln d} + 2/d = d^{-1 + O(D^{-1/4} log D)}.

There are at most (1+m)^q = 2^{O(D^{3/4})} = d^{O(D^{-1/4})} choices of J. Add them up. ∎(2)

## 4. Theorem C: entanglement entropy is the exact price per copy

**Theorem C.** *Let ψ be a pure state of two parties with entanglement entropy S. Let P(ρ) be the supremum of C_μ(p) = E_μ(p) over all finite sets of settings, all μ, and all local measurements on ρ. Then P(ψ^{⊗N})/N → S.*

**Proof.** *Upper bound.* Theorem B gives P(ψ^{⊗N}) ≤ NS for every N.

*Lower bound.* Assume S > 0 and fix a small δ > 0. Put D_N = ⌊N(S - 2δ)⌋. Before looking at the settings, each party measures the type of its N-copy Schmidt basis label. Both always get the same type, and the state left is maximally entangled with dimension equal to the size of the type class. With probability tending to 1 that size is at least 2^{N(S-δ)} (Bennett, Bernstein, Popescu and Schumacher, 1996). Each then cuts the type class into blocks of 2^{D_N} basis labels and measures which block it's in. The leftover has probability at most 2^{-δN}. Otherwise they share a maximally entangled state of dimension 2^{D_N}, and no message was sent. They play the game of Theorem D at D = D_N, answering anything if something failed. So they win with probability w → 1.

The players' real settings are only (x,y). The referee's other choices, z and the c_i, depend on (x,y) but not on the answers or on λ once (x,y) is known, so including them changes neither side of Theorem A. In other words, let V(x,y,a,b) be the chance of a win given those four, and pass them through a channel that says "win" with that chance. Now apply data processing to that answer. Any local p_L wins with probability at most ω = 2^{-D_N(1-o(1))}, so

    E_μ(p) ≥ w log(w/ω) + (1-w) log((1-w)/(1-ω)) ≥ w log(1/ω) - 1 = (1-o(1)) D_N.

So the lower limit of P(ψ^{⊗N})/N is at least S - 2δ, for every δ > 0. ∎

The referee's Gaussians are only a way to choose z. The pair (x,y) takes finitely many values, so the settings are finite.

**What it needs.** The two settings in this game are strongly correlated with each other. Van Dam, Gill and Grunwald preferred tests with independent settings, and for those we only have the upper bound. Horodecki and Murta's Definition 1 allows any distribution of settings, and local operations with classical communication first. The theorem gives the value of their quantity for pure states: S.

**Corollary (no discount).** *For every pure entangled ψ and every δ > 0 there are a number of copies N, a finite set of settings with a distribution μ, and measurements by each party on its own N halves, such that any model with local outcomes that matches quantum mechanics there needs I(λ;XY) > (1-δ)NS bits. No measurement on pure states ever needs more than NS.*

This is about average information, and about joint measurements on very many copies. No experiment so far comes near it. A single CHSH pair at the quantum maximum needs only 0.0463 bits.

**How large is "very many"?** With the parameters in Theorem D the bounds say nothing until D is above about 12,400. Better parameters help: `scripts/verify.py` finds a proved 0.22 bits per unit at D = 1,000, 0.51 at 10,000 and 0.80 at a million. This is a statement of principle, not a design for an experiment.

## 5. Theorem E: turning a real experiment's p-value into bits

Let s be the full list of settings in an experiment and o the full list of outcomes. Take a **local rule** K(o|λ,s): λ is whatever hidden information exists that doesn't come from the settings of earlier runs through the rule itself, each outcome depends only on λ and what could have reached it, and any memory of earlier runs is part of the rule. The null hypothesis is that λ is independent of s, and that s follows a distribution the test allows. Suppose the test is valid, so Pr(p-value ≤ α) ≤ α under every such null.

**Theorem E.** *Suppose outcomes really do come from a local rule K, but λ and s have joint distribution q(λ,s), and the settings alone follow a distribution q(s) that the test allows. Let i = log [q(λ,s) / q(λ)q(s)] be the information λ actually carries about the settings used. Its average is I(λ;s). Then*

1. *for an α fixed in advance, Pr(p-value ≤ α and i < log(1/α) - k) ≤ 2^{-k}*
2. *for a p-value p read off afterwards, with n = ⌊log(1/p)⌋ ≥ 1, i ≥ n - 2 log n - 0.72 - k, except with probability at most 2^{-k}.*

**Proof.** Draw λ and s independently from q(λ)q(s) and use the same K. Then the null holds, so R = {p-value ≤ α} has probability at most α. Changing measure, q(R and i < t) ≤ 2^t α. Put t = log(1/α) - k. For part 2, use part 1 at each α = 2^{-n} with allowance 2^{-k}(6/π²)/n², and add up. Here log(π²/6) = 0.718. ∎

**Reading it.** *If outcomes are local*, then a published p-value of 10^{-31} means that either something with chance at most 2^{-k} happened, or the hidden variables held more than about 88 - k bits about the settings used. Ordinary quantum mechanics is the third option, and needs no bits at all.

## 6. Theorem F: a one-run test with Clifford operations only

**Credit.** We found this game before we found that Leon Bankston had published it in 2022, in "Hidden Variables for Pauli Measurements" ([2212.09933](https://arxiv.org/abs/2212.09933)). The Pauli Agreement Game there is C(n,1), and the game Z_{n/2} is C(n,n/2) with the overlap required to be exactly M. That paper proves the quantum value is 1 and the classical value of Z_{n/2} is below ε^n for some ε in (0,1), using the general parallel repetition theorem. It says that step is what limits the result, and asks: "Is there a better way to bound" it? What we add is an explicit bound at every size, from the fourth moment.

A **stabiliser basis** of N qubits is the joint eigenbasis of a maximal commuting set L of Pauli products. L has 2^N elements up to sign, counting the identity, and is a Lagrangian subspace of F_2^{2N}. It has 2^N joint eigenstates φ, each giving a sign s(P) = ⟨φ|P|φ⟩ = ±1 to every P in L. Put d = 2^N.

### 6.1 One state from every basis: the average is almost featureless

**Lemma F1.** *Pick one state φ_L from every stabiliser basis L of N qubits, in any way. Let ρ be the plain average of the φ_L, M = ρ - I/d and μ = tr M². Then*

    μ³ (d+1)(d+2)(d+4) ≤ 14 μ + 1/(d+1)²,   so   μ ≤ √15 · d^{-3/2}.

**Proof.** M is Hermitian and traceless. For P ≠ I, tr(PM) = tr(Pρ) = Pr(P in L) · E[s_L(P) | P in L], and Pr(P in L) = (d-1)/(d²-1) = 1/(d+1). So |tr(PM)| ≤ 1/(d+1). (†)

Since M is traceless, μ = tr(Mρ) = E_L ⟨φ_L|M|φ_L⟩. By Jensen's inequality, and then by adding the other d-1 states of each basis,

    μ⁴ ≤ E_L ⟨φ_L|M|φ_L⟩⁴ ≤ d · E_φ ⟨φ|M|φ⟩⁴,

with φ uniform over all stabiliser states. The fourth moment is known exactly (Zhu, Kueng, Grassl and Gross, 1609.08172). Let Π be the projector onto the symmetric part of four copies, and Q = d^{-2} Σ_P P^{⊗4}, a projector that commutes with Π. Then

    E φ^{⊗4} = b Π + c ΠQ,   b = 24/[d(d+1)(d+2)(d+4)],   c = 6/[(d+1)(d+2)(d+4)].

*Check:* ⟨φ^{⊗4}|Q|φ^{⊗4}⟩ = 1/d, tr ΠQ = (d+1)(d+2)/6 and tr Π = d(d+1)(d+2)(d+3)/24 fix b and c.

*First term.* tr(ΠM^{⊗4}) = (3μ² + 6 tr M⁴)/24 ≤ 9μ²/24, since permutations with a fixed point give tr M = 0.

*Second term.* tr(ΠQM^{⊗4}) = (1/24) d^{-2} Σ_P [m_P⁴ + 6 m_P² t_2 + 3 t_2² + 8 m_P t_3 + 6 t_4], where m_P = tr(PM) and t_c = tr((PM)^c). Use Σ_P m_P² = dμ and Σ_P tr(M²PM²P) = d(tr M²)² = dμ².

- m_P⁴: by (†), Σ m_P⁴ ≤ dμ/(d+1)².
- 6 m_P² t_2: |t_2| ≤ μ, so the sum is at most 6dμ².
- 3 t_2²: t_2 = d^{-1} Σ_R ± m_R², where the sign says whether P and R commute. Summing over P, Σ_P t_2² = Σ_R m_R⁴ ≤ dμ/(d+1)².
- 6 t_4: |t_4| ≤ ‖PMPM‖₂² = tr(M²PM²P), so the sum is at most 6dμ².
- 8 m_P t_3: |t_3| ≤ ‖PMPM‖₂ ‖PM‖₂, so by Cauchy-Schwarz the sum is at most 8 √μ (dμ)^{1/2} (dμ²)^{1/2} = 8dμ².

Together, tr(ΠQM^{⊗4}) ≤ (1/24)[20μ²/d + 4μ/(d(d+1)²)]. Hence

    E_φ ⟨φ|M|φ⟩⁴ ≤ [9μ² + 5μ² + μ/(d+1)²] / [d(d+1)(d+2)(d+4)],

and multiplying by d and dividing by μ gives the cubic inequality. If μ ≥ 1/(d+1)² the right side is at most 15μ, so μ² ≤ 15 d^{-3}. If μ < 1/(d+1)² the claim is immediate. ∎

**Corollary F2 (consistency).** *Fix a sign rule: for each L, a state of that basis, so a sign s_L(P) for each P in L. For P ≠ I let ψ(P) = E[s_L(P) | P in L]. Then ε = the average of ψ(P)² over P ≠ I is μ d(d+1)/(d-1), so ε ≤ ε_N, where ε_N is the smaller of 1 and √15 d^{-1/2}(d+1)/(d-1).* (From μ = d^{-1} Σ_{P≠I} (ψ(P)/(d+1))².)

In words: ask a "classical" player for the value of a Pauli product twice, each time hidden in a random set of N commuting ones. The two answers agree hardly more often than a coin toss. That is contextuality, and it's exponentially strong even though Clifford circuits are easy to simulate.

### 6.2 The game

**The game C(n,m).** The referee picks a random set M of m independent commuting Pauli products on n qubits (with all their products, 2^m in total). The referee extends M to maximal commuting sets x and y, independently and uniformly, and sends x to Alice and y to Bob. Each answers with a joint eigenstate of their set. **They win if they give the same sign to every element of M.** Neither is told M.

**Theorem F.**
1. *Players sharing n Bell pairs always win. Each needs only a Clifford circuit and a standard readout.*
2. *Classical players, with any shared randomness, win with probability at most ω(n,m) = 2^{-m} + (1 - 2^{-m}) ε_{n-m+1}. For n = 3m this is at most 5 · 2^{-m}.*

**Proof.** *1.* For the Bell state, P ⊗ Pᵀ has value +1. Bob measures the transposes. For each P in M they get the same sign.

*2.* Take deterministic players, with sign rules s^A and s^B. Given M, x and y are independent, so

    Pr(win) = E_M 2^{-m} Σ_{P in M} ψ_A(P|M) ψ_B(P|M),   ψ_A(P|M) = E[s^A_x(P) | x contains M].

P = I gives 2^{-m}. The rest is (1 - 2^{-m}) times the average of ψ_A ψ_B over a random M and a random P ≠ I in M. Choose that pair differently: first a random commuting set M' of m-1 independent products, then a subgroup C ≅ Pauli group on N = n-m+1 qubits that commutes with M' and completes it, then a random P ≠ I in C, and M = ⟨M', P⟩. The Clifford group acts transitively on pairs (M,P), so the distribution is the same. Given M' and C, a random x containing M' is the same as a random maximal commuting set x ∩ C in C, and s_x restricted to C is a sign rule on N qubits for each x. So for each M' and C, Corollary F2 bounds the average of ψ_A² and of ψ_B² by ε_N. Cauchy-Schwarz finishes it.

For n = 3m, N = 2m+1 and ε_N ≤ √15 · 2^{-m-1/2} · (d+1)/(d-1) ≤ 2.74 · (9/7) · 2^{-m} < 4 · 2^{-m} (m ≥ 1). ∎

**So a single run with n pairs gives about n/3 - 2 bits of evidence**, or as many bits of conspiracy. The best split at 60 pairs is m = 20, with ω < 3.6 × 10^{-6}. (Solving the cubic in Lemma F1 instead of using √15 gives 3.48 × 10^{-6}, which is what `scripts/clifford.py` prints.) The bound says nothing when n - m ≤ 3. Sixty pairs used one at a time in ideal CHSH tests give 2.8 bits on average, and in 30 ideal magic square games at most 5.1. So the gain is a constant factor, about 7 over CHSH and 4 over the magic square, not a new kind of growth.

**The catch: the settings are correlated.** Both questions contain M, so the two setting generators must share randomness in advance. Two independent generators can't run this test, though they can run CHSH or the magic square.

**Corollary F4 (Bankston's question).** *For even n, let Z be the game where (x,y) is uniform over pairs of maximal commuting sets that share exactly n/2 independent products, and the players must agree on all the shared ones. Its classical value is below 8 · 2^{-n/4}. Also, for any sign rule on n qubits, if m_w is the chance of the rarer sign for w, the average of m_w(1-m_w) is at least (1 - ε_n)/4.*

**Proof.** In C(n,n/2), given M, x and y are independent random Lagrangians of a space with N' = n/2 qubits. They meet only in 0 with probability Π_{i≤N'} 1/(1+2^{-i}) > 0.4194. Given that, (x,y) has the distribution of Z and the winning rule is the same. So the value of Z is at most ω(n,n/2)/0.4194. Putting in ε_{n/2+1} ≤ √15 · 2^{-(n/2+1)/2}(d+1)/(d-1) gives at most 7.6 · 2^{-n/4} for n ≥ 8, and the claim is empty for n ≤ 12. The second part is Corollary F2, since ψ² = 1 - 4m_w(1-m_w). ∎

### 6.3 A stronger version: half a bit per pair

The reviewer who read the finished paper cold pointed out that section 6.2 wastes most of Lemma F1. That reviewer combined Corollary F2 on all n qubits with the second eigenvalue of a random walk, found by computer. The proof below is ours, and gives the eigenvalue exactly.

**Lemma H1.** *Fix P ≠ I on n ≥ 2 qubits. Draw a uniform maximal commuting set x containing P, then a uniform M of rank m with P in M and M in x, then a uniform maximal y containing M. If f and g are functions of such sets with mean zero, then |E f(x)g(y)| ≤ ν ‖f‖ ‖g‖, where*

    ν = ν(n,m) = 2(2^{n-1} - 2^{n-m}) / [(2^{n-1} - 1)(2^{n-m} + 1)] ≤ 2/(2^{n-m} + 1).

**Proof.** Divide out P. Now x and y are uniform maximal commuting sets on n-1 qubits, and M' is a random subgroup of x of rank m-1. Given M', x and y are independent with the same distribution, so E f(x)g(y) = E[ E(f|M') E(g|M') ], and it's enough to show Var E(f|M') ≤ ν Var f.

*One step.* Take N qubits and let p be a random element of x other than I. The operator T that sends f to the function x → E[ E(f|p) | x ] is self-adjoint and has no negative eigenvalues. Its image is spanned by the indicators F_r(x) = 1[r in x]. If r is in x, then p = r with chance a = 1/(2^N - 1), and otherwise y contains r with chance b = 1/(2^{N-1}+1). If r isn't in x, then p commutes with r with chance c = (2^{N-1}-1)/(2^N-1), and then y contains r with chance b. So T F_r = cb + θ_N F_r with

    θ_N = a + b(1 - a - c) = 2^N / [(2^N - 1)(2^{N-1} + 1)].

So every eigenvalue of T other than the one for constants is θ_N or 0, and Var E(f|p) ≤ θ_N Var f. In other words E Var(f|p) ≥ (1-θ_N) Var f.

*Many steps.* Reveal M' one random independent element at a time. Once p is known, what's left is the same problem on N-1 qubits. So E Var(f|M') ≥ Var f · Π (1-θ_N), with N running from n-1 down to n-m+1. Since

    1 - θ_N = [(2^N+1)/(2^N-1)] · [(2^{N-1}-1)/(2^{N-1}+1)],

the product telescopes to [(2^{n-1}+1)/(2^{n-1}-1)] · [(2^{n-m}-1)/(2^{n-m}+1)] = 1 - ν. ∎

`scripts/spectral.py` builds the operator for n = 2 and 3 and every m. Its second eigenvalue agrees with ν to six figures.

**Theorem H.** *In the game C(n,m), n ≥ 2, classical players win with probability at most*

    ω(n,m) = 2^{-m} + (1 - 2^{-m}) [ν + (1-ν) ε_n].

*For n = 2m this is at most 7 · 2^{-n/2}.*

**Proof.** Take deterministic players. The signs agree on all of M with probability E 2^{-m} Σ_{P in M} s^A_x(P) s^B_y(P). P = I gives 2^{-m}. The rest is 1 - 2^{-m} times the average over a uniform P ≠ I and then (x,M,y) as in Lemma H1. For fixed P, s^A_x(P) has mean ψ_A(P) and variance 1 - ψ_A(P)², and the same for Bob. So by Lemma H1 the average for that P is at most

    |ψ_A ψ_B| + ν √(1-ψ_A²) √(1-ψ_B²) ≤ ν + (1-ν)|ψ_A ψ_B|,

since √(1-a²)√(1-b²) ≤ 1 - |ab|. Average over P, and use Cauchy-Schwarz and Corollary F2 with N = n. For n = 2m, ω ≤ 2^{-m} [1 + 2 + √15 (1 + 2/(4^m - 1))], which is at most 7 · 2^{-m} for m ≥ 3. For m ≤ 2 the claim is empty. ∎

**Corollary H2 (Bankston's question).** *The half-overlap game of Corollary F4 has classical value below 6 · 2^{-n/2}.*

**Proof.** The win chance is E 2^{-n/2} Σ_{P in x∩y} s^A_x(P) s^B_y(P). For fixed P, (x,y) is a uniform edge of Bankston's graph G_P, whose spectral ratio is 2^{-n/2} (Proposition 2 there). Argue as in Theorem H with ν = 2^{-n/2}. The value is at most 2^{-n/2}(1 + 1 + √15(1 + 2/(2^n - 1))), which is below 6 · 2^{-n/2} for n ≥ 6. For n ≤ 4 the claim is empty. ∎

So a perfect run on n pairs is worth about n/2 - 2.8 bits. At 60 pairs, ω < 6.3 × 10^{-9}, or 27 bits. The numbers are in `results/spectral.txt`, and replace those after Theorem F. A fresh referee checked this section and found no broken step ([report](../../papers/foundations/foundations-01/reviews/theorem-3.md)).

### 6.4 Noise

Suppose at most t of the n pairs are hit by unknown Pauli errors, and everything else works. An error E changes the signs of the elements of M that anticommute with it, so the mismatch between the players, as a map from M to ±1, is one of at most K_t = Σ_{i≤t} C(n,i) 3^i known patterns. Let the referee accept any of them.

**Corollary F3.** *With this rule classical players win with probability at most K_t ω(n,m), for either version of ω.*

**Proof.** For one pattern e, a homomorphism from M to ±1 that depends only on M and the error, Pr(mismatch = e) = E_M 2^{-m} Σ_P e(P) ψ_A(P|M) ψ_B(P|M). The term P = I is unchanged and the rest is bounded by the average of |ψ_A ψ_B|, so by the same Cauchy-Schwarz step it's at most ω(n,m). For Theorem H, fix the error E instead. The sign e(P) then depends only on P, so it can't change the bound for that P. Add up the patterns. ∎

This covers bad pairs, not faults inside the measuring circuits.

## 7. Many parties

**Theorem G.** *For N copies of the k-party GHZ state (|0...0⟩ + |1...1⟩)/√2, with k ≥ 2, measured jointly by each party, the most Bell evidence per copy against fully local models tends to exactly 1 bit, whatever k is.*

**Proof.** *Upper bound.* The mixture of |0...0⟩ and |1...1⟩ is fully separable and has relative entropy distance 1 per copy. Use data processing as in Theorem B.

*Lower bound.* Parties 3 to k measure all their qubits in the X basis, with no choice of setting, and get strings k_j in T = F_2^N. Alice and Bob are left with 2^{-N/2} Σ_t χ_κ(t)|t⟩|t⟩, where κ = Σ_j k_j. They play the game of Theorem D with D = N, each measuring as before. The extra factor χ_κ shifts the sum of the labels, so the answers multiply to z χ_{c+κ}, with the same probabilities as before. The referee knows κ from the answers and scores u_A v_B χ_κ instead. Quantum players win as often as in Theorem D. In a local model with deterministic responses, parties 3 to k have no input, so κ is a constant given λ, and replacing Bob's rule v_B by v_B χ_κ gives a legal strategy for the original game. So the classical value is the same. Finish as in Theorem C. ∎

## 8. Theorem I: independent settings can't get past half

So far the two settings could be correlated with each other. Van Dam, Gill and Grunwald thought the right test has **independent** settings, μ(x,y) = μ_A(x) μ_B(y). Then there's a hard ceiling at half the entanglement.

**Theorem I.** *Let ρ be any state of two parties, with any finite sets of local measurements, and let μ be a product distribution. Let χ_x be the Holevo quantity of the states that Alice's measurement x prepares on Bob's side. Then*

    E_μ(p) ≤ ½ E_x χ_x,   and   E_μ(p) ≤ ½ min(S(A), S(B)).

*For a pure state this is half the entanglement entropy. By Theorem A the same number of bits is enough for a conspiracy.*

**Proof.** Write I_xy for the mutual information between the outcomes a and b at settings x, y.

*First local model.* Alice and Bob draw their outcomes independently from the right marginals. The cost at (x,y) is D(p ‖ p_A p_B) = I_xy.

*Second local model.* Fix one of Bob's settings, y0. The hidden variable c is the outcome of y0 on Bob's half, drawn with its quantum probability p(c). Alice answers with p(a|x,c). Bob is given a state τ_c, chosen below, and measures the real setting y on it. This is local, since y0 doesn't depend on x or y.

Let β_a be Bob's state when Alice gets a at setting x, with average ρ_B. Let 𝒩 be the channel that measures y0 and records the outcome, and let ℛ be the recovery map for the pair (ρ_B, 𝒩). Setting y0 can be any measurement, not just a projective one. Put τ_c = ℛ(|c⟩⟨c|). (If p(c) = 0 then c never occurs, and τ_c doesn't matter.) In the model, Bob's state given a is Σ_c p(c|a) τ_c = ℛ𝒩(β_a), and Alice's marginal is right. So the cost at (x,y) is

    Σ_a p(a) D( y on β_a ‖ y on ℛ𝒩(β_a) ) ≤ Σ_a p(a) D_M(β_a ‖ ℛ𝒩(β_a)),

where D_M is the largest relative entropy any measurement can show. Sutter, Berta and Tomamichel ([1604.03023](https://arxiv.org/abs/1604.03023), Corollary 4.2) prove that D_M(β ‖ ℛ𝒩(β)) ≤ D(β‖ρ_B) - D(𝒩β‖𝒩ρ_B), for a map ℛ that depends only on ρ_B and 𝒩. Averaged over a, the right side is χ_x - I_{x,y0}. So the cost at (x,y) is at most χ_x - I_{x,y0}, **whatever y is**.

*Together.* Average over x, and then over y0 drawn from μ_B. Because μ is a product, the average of I_{x,y0} is the same number Ī as the average of I_xy. So some y0 gives a model with cost at most χ̄ - Ī, where χ̄ = E_x χ_x. The first model costs Ī. The smaller of the two is at most χ̄/2.

Lastly, χ_x ≤ S(B). Swapping the two parties' roles in the whole argument gives E_μ ≤ ½ E_y χ'_y ≤ ½ S(A), where χ'_y is the Holevo quantity on Alice's side. ∎

**A direct proof for maximally entangled states and projective measurements.** Here no recovery theorem is needed. We can split Alice's measurements into rank-one pieces, because forgetting detail can't raise the evidence, and the bound here is log d either way. Dephase Bob's half in the basis y0. When Alice gets a, Bob really holds a pure state β_a, and in the model he holds its dephased version Δ(β_a). Then D(y on β_a ‖ y on Δβ_a) ≤ D(β_a ‖ Δβ_a) = S(Δβ_a), whose average is H(b0|a) = log d - I_{x,y0}. `scripts/half_cap.py` checks this on random bases.

**What it means.** A test with independent settings is stuck between two failures. If the outcomes are weakly correlated on average, guessing independently does well. If they're strongly correlated on average, then every pair of settings nearly measures the same thing, so one measurement made in advance nearly answers all of them. This settles T11-105: entanglement entropy is **not** the exact price when the settings are independent. The price is at most half of it.

## 9. Theorem J: magic squares over larger number systems

This game has independent settings and perfect quantum play, and the classical chance falls exponentially.

**The game Q(q), q = 2^k.** Let K = F_q. Alice gets u and Bob gets w, independent and uniform among the q+1 points of the projective line over K, written as fixed vectors u = (u1,u2) and w = (w1,w2). Alice answers α in K², Bob β in K². **They win if**

    α·w + β·u = √(u1 u2 w1 w2).

(Every element of K has exactly one square root. The choice of fixed vectors doesn't matter: replacing u by su scales the right side by s, and sα in place of α makes up for it.) For q = 2 this is the Mermin-Peres magic square.

**Theorem J.**
1. *Players who share n = 2k Bell pairs always win.*
2. *Classical players win with probability at most 2^{1/3} N^{-1/3} + 2/N, with N = q+1. That's about 1.26 · 2^{-n/6}.*

**Proof.** *1.* Label a basis of 2k qubits by t in K². Let X^a|t⟩ = |t+a⟩ and Z^b|t⟩ = (-1)^{Tr(b·t)}|t⟩ for a, b in K². For u, w in K² put

    T(u,w) = X^a Z^b,   a = (u1w1, u1w2),   b = (u2w2, u2w1).

Here a·b = 0, so T is real, symmetric and squares to 1. Also T(cu,w) = T(u,cw) for c in K. From Z^b X^{a'} = (-1)^{Tr(b·a')} X^{a'} Z^b, two such operators multiply to (-1)^{Tr(b·a')} times the operator of the sum.

- *Fixed u.* b·a' = u1u2(w1w2' + w2w1'). So A_u(w) = (-1)^{Tr(u1u2w1w2)} T(u,w) satisfies A_u(w)A_u(w') = A_u(w+w'). These q² operators commute. Alice measures them together and gets α with A_u(w) = (-1)^{Tr(α·w)} for all w in K².
- *Fixed w.* b·a' = u2u1'w1w2 + u2u1'w1w2 = 0. So T(u,w)T(u',w) = T(u+u',w). Bob measures them together and gets β with T(u,w) = (-1)^{Tr(β·u)} for all u in K².

T is real and symmetric, so T⊗T has the value +1 on Bell pairs. For the actual questions u and w, both players measure T(u,cw) = T(cu,w) for every c in K. Equal values mean Tr(u1u2w1w2c²) + Tr(cα·w) = Tr(cβ·u) for all c. Since Tr(z²) = Tr(z), the first term is Tr(c√(u1u2w1w2)), and the rule follows.

*2.* Take deterministic players, and call (u,w) *good* if they win on it.

*No 3×3 block is all good.* Take three distinct points u_i and three distinct points w_j. There are nonzero λ_i with Σλ_i u_i = 0, and nonzero μ_j with Σμ_j w_j = 0. Multiply the winning equation at (i,j) by λ_iμ_j and add up. The left side vanishes. The right side is the product of Σ_i λ_i√(u_{i1}u_{i2}) and the same thing for w. Put v_i = λ_i u_i. The square of the first factor is v_{11}v_{12} + v_{21}v_{22} + (v_{11}+v_{21})(v_{12}+v_{22}) = v_{11}v_{22} + v_{12}v_{21} = det(v_1,v_2), which isn't zero, because u_1 and u_2 are different points. So the right side isn't zero, a contradiction.

*Counting (Kővári, Sós and Turán).* Let d_w be the number of u that are good with w. Each triple of u's is good with at most two w's, so Σ_w C(d_w,3) ≤ 2 C(N,3). Let d be the average. If d > 2, convexity gives (d-2)³ ≤ d(d-1)(d-2) ≤ 2(N-1)(N-2) < 2N², so d ≤ 2 + (2N²)^{1/3}. The chance of winning is d/N. ∎

**Small cases.** Using Σ C(d_w,3) ≤ 2C(N,3) in whole numbers, the classical value is at most 8/9 for two pairs and 20/25 for four. Both are exact, since searches reach them. For six pairs the value is **exactly 46/81**, by exhaustive computer search: referee 3's `referee-3/exact8.cpp`, and a second program with a different search order, `scripts/six_pairs.cpp` (which rules out 47, while `field_square.py` finds a strategy with 46). That's 0.136 bits per pair. For eight pairs it's between 136/289 and 138/289, so at least 0.133 bits per pair. The 138 is the largest number of entries in a 17 by 17 table with no full 3 by 3 block. We took it from [OEIS A001198](https://oeis.org/A001198), where it rests on one 2026 computer proof, and didn't recompute it. `scripts/field_square.py` checks the quantum signs from the Pauli products and the 3×3 claim for q up to 16.

**Theorem K (this game has its own ceiling).** *If q = r², so that n is a multiple of 4, classical players win Q(q) with probability at least (r+1)/(q+1), which is more than 2^{-n/4}.*

**Proof** (found by referee 3, then checked line by line by the main agent). Let L be the field with q² elements, seen as K². Its norm to K is a quadratic form e u1² + b u1u2 + d u2² with b ≠ 0. Each projective point has exactly one vector of norm 1, so take u and w in the group U of the q+1 elements of norm 1. Taking square roots, √b √(u1u2) = 1 + ℓ(u) with ℓ linear over K. So

    b√(u1u2w1w2) = 1 + ℓ(u) + ℓ(w) + ℓ(u)ℓ(w).

Multiply the winning rule by b. Alice's side is any K-linear function of w that depends on u, and Bob's is any K-linear function of u that depends on w. So the last three terms can be absorbed, and the rule becomes A_u(w) + B_w(u) = 1.

Fix c in L. Let A_u(w) = Tr_{L/K}(c u^{-r} w) and B_w(u) = Tr_{L/K}(c^r w^r u). Put y = u^{-r}w, which is in U. Since u^{q+1} = 1, we have y^r = u^{-q}w^r = u w^r. So the left side is Tr_{L/K}(cy + (cy)^r), which is the trace of cy from L down to the field with r elements. For fixed u, y runs once over U as w does. For a random c in L, each y wins with chance 1/r, so the average number of winning y is (q+1)/r > r. So some c wins at least r+1 questions in every row. ∎

**From chances to bits.** For Q(q) the evidence is exactly log(1/ω), where ω is the classical value. It's at least that because quantum players always win. For the other direction, start from a best classical strategy. Shared random shifts α_u → α_u + Mu and β_w → β_w + Mᵀw, with M a 2×2 matrix over K, keep the rule. They spread the answers evenly over the q³ winning pairs, and the quantum answers are even too. Shared random changes of basis for u and for w keep the rule up to a common factor and terms linear in u or in w, which the players can absorb. They make every pair of questions equally hard. So the mixed strategy has p_L ≥ ωp everywhere. (Pointed out by referee 3 and the cold reader. The main agent checked it.)

**Corollary (independent settings, many copies).** *Let P_ind(ρ) be the best evidence over product distributions. For a pure state with entanglement entropy S, P_ind(ψ^{⊗N})/N ends up between S/6 and S/2: its lower limit is at least S/6 and its upper limit at most S/2.*

**Proof.** The upper bound is Theorem I. For the lower one, concentrate the entanglement as in Theorem C, which uses no communication and no settings, and play Q(2^k) with 2k = D_N or D_N - 1. ∎

The true constant is open. For even k, Theorem K holds this game's evidence to at most n/4 bits, a quarter of the entanglement, whatever classical bound is found. For odd k that's open. In Q(q) the outcomes share exactly n/2 bits, as a game at the ceiling S/2 would need, but that isn't enough. For even k, getting past S/4 needs a different game. The numbers suggest that the game's true exponent is nearer 1/4 than 1/6 (CONJECTURE).

**How sections 8 and 9 were checked.** Referee 3 rederived both theorems and the corollary with its own code and found no fatal error ([REFEREE-3](REFEREE-3.md)). It removed a needless step from Theorem I's proof, and the text above includes its fixes. No specialist has checked them.
