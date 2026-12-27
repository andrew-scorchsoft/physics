# Referee report on SHALLOW.md

27 December 2026. AI-assisted, no specialist review. One referee, working from [SHALLOW.md](SHALLOW.md), [SPIN.md](../counts/SPIN.md), [CIRCUIT.md](../counts/CIRCUIT.md) and the statements of Lemmas 3 and 5 and the main theorem of [JOINT.md](JOINT.md), which I take as given. I did not edit SHALLOW.md.

I tried first to break the claims, then to check them line by line. I found **no error that invalidates any stated result**. I found one internal inconsistency (the ancilla extension and the proof of Theorem B use different block counts), one citation that does not support the sentence it is attached to, several compressed steps in Proposition T, and a gap in the heuristic behind Conjecture 6. I could not build a counterexample. I prove one small lemma that rules out a whole family of attempts: Clifford-only strategies of any depth, with any ancillas and no feedback.

## Verdicts

| # | Statement | Verdict | How checked |
|---|---|---|---|
| 1 | Strip theorem on a line, $d=o(\sqrt n)$ | Correct, given JOINT | Read line by line |
| 1a | "Same proof with $\lvert0\rangle$ ancillas" is FALSE | Correct | Read |
| 2 | Theorem A | Correct. Constants re-derived. Vacuous unless $\lvert I_i'\rvert\gtrsim8\times10^3$ | Line by line, plus numerics on every step |
| 3 | Theorem B, lattice | Correct. The cap $M\le\ln^3n$ is unnecessary | Line by line |
| 4 | Theorem B, any layout, depth $\ge\frac1{20}\log_2n-O(\log\log n)$ | Correct | Line by line |
| 5 | $o(\sqrt M)$ clean ancillas | Correct once the cap in 3 is dropped. The normalisation by $\operatorname{tr}E_b$ needs one more sentence | Line by line |
| 6 | Unlimited ancillas, no feedback | Still CONJECTURE. The heuristic given for it is weaker than stated. See section 9 | Counterexample attempts, Lemma S |
| 7 | $O(\log M)$ ebits per cut give CHSH $\ge2.05$ | Correct. Numbers re-derived | Line by line |
| 8 | Robustness $\mathrm{CHSH}\le2+6\epsilon+o(1)$ | Correct, given JOINT | Line by line |
| 9 | Constant quantum depth with feedback suffices | Correct as KNOWN components plus SPIN and CIRCUIT. Sources opened. The composition is described but not written out | Sources opened |
| 10 | Any Bob: $\limsup K\le C(1+c_0^4)e^{-8c_0^4}$ | Correct, given T1 to T4 and Lemma 5 | Line by line, tail integral numerically |
| T | Proposition T | No error found. T2 to T4 are compressed. Each gap I found can be filled with the paper's own estimates | Line by line for T1, T5, T6, T7. Spot checks for T2 to T4 |

"Correct" means that I followed the argument and found no gap I could not fill. It is not a specialist check.

## 1. Theorem A

I re-derived every step.

- **Step 1.** $N_f(I)=\mathrm{int}\sqcup e$ holds. $W_{I^c}$ is supported on $N_f(I^c)$, which misses $\mathrm{int}$, so $\varepsilon_\xi$ depends only on $W_I$. In (1), $W^\dagger P_iW$ equals $W_{I_i}^\dagger P_iW_{I_i}$, which is supported on $N_f(I_i)$. Disjoint supports in a product state give the product. Correct.
- **Step 2.** $\rho_e\ge|\chi\rangle\langle\chi|$ gives top eigenvalue at least $1-\varepsilon$, and the rest sum to at most $\varepsilon$. Then $1-\varepsilon\le\langle\hat\chi|\rho_e|\hat\chi\rangle\le x+\varepsilon$, and $\kappa=\langle\theta|\chi\rangle$. So $|\kappa|^2\ge(1-\varepsilon)(1-2\varepsilon)\ge1-3\varepsilon$, with no restriction on $\varepsilon$. $\rho_e$ depends only on $b_{e^*}$ because $W_I^\dagger O_eW_I$ is supported on $N_fN_b(e)$. Correct. A degenerate top eigenvalue is harmless: any fixed rule for choosing $\theta$ from $\rho_e$ works.
- **Step 3.** The proof that $Z\cap e^*=\emptyset$ is right. I also checked it by brute force on 5000 random two-layer layouts on 8 wires: no exception. The factorisation of $C$ is an identity. I checked it symbolically: $E_1\,(WW'W^\dagger W'^\dagger)\,E_2=YWY'W'W^\dagger Y^\dagger W'^\dagger Y'^\dagger=C$. $[T,C]=0$ holds because $h(\hat n\cdot J)$ commutes with rotations about $\hat n$. The Haar-twirl argument for (3) is right. $E_1$ and $E_2$ act on $e^*\subset Z^c$ and depend only on $b_{e^*}$, so they pass through the partial trace over $Z$. That settles referee target 3.
- **(4).** $\mathbb EX^2=1$ and $\mathbb EX^4=3-2/k\le3$. The inequality $\min(|x|,x^2)\ge x^2-x^4/4$ holds on both ranges, because $x^2-x^4/4\le1$. The cubic term is at most $t^3\,3^{3/4}/48=0.0475\,t^3$. So $|\tau(he^{i\gamma J})|\ge0.077\,t$. Correct.
- **Step 4.** I re-derived $(KK'-K'K)b=(K-\kappa)r'-(K'-\kappa')r$, the bound $4.5\delta+\frac12(\eta^2+\eta'^2)$, $\|(C^\dagger-1)b\|\le2(\sqrt{3\varepsilon}+\sqrt{3\varepsilon'})+3\delta$, the cost $12\delta+3\delta\sqrt{6\delta}\le22.4\delta$ (valid since $\delta\le2$), and the final $6\delta$. The phase of $\kappa\kappa'$ does not matter, because only the modulus enters: $|\kappa\kappa'|\,|\langle T(C-1)\rangle|\le\dots$. The total is $32.9\delta$. Correct.
- **The $\eta$ bound.** $[K^\dagger,T]=[W^\dagger,T]Y^\dagger$, and $|[W^\dagger,T]|^2$ is supported on $Z$, so it commutes with $Y$. Scalar functions with Lipschitz constant $L$ are $L$-Lipschitz in Hilbert–Schmidt norm (diagonalise both operators and use $|f(a)-f(b)|\le L|a-b|$ on each matrix element). A rotation by $|\xi|$ moves $\hat n$ by $2\sin(|\xi|/2)\le|\xi|$. Correct.
- **Step 5.** In the branch $|q|\ge\frac12$, $0.025t\le33\,\mathbb E_Z\delta$ gives $7.58\times10^{-4}t$. In the other branch, $2\sqrt{6x}+3x$ at $x=0.009$ equals $0.492<\frac12$, so $x>0.009$. Then $(1-\varepsilon)(1-\varepsilon')\le1-\delta/2$, and independence of the $\delta_i$ gives $c_1=3.75\times10^{-4}$. Correct.
- **Commutator angle.** $\sin(\gamma/4)=\sin(|\xi|/2)\sin(|\xi'|/2)\sin\angle$ matched my numerics to $10^{-15}$.

**A caveat to state in the paper.** The hypotheses force big clusters. Since $\gamma\le1.1|\xi||\xi'|\le0.011\,t_i=0.011\,\gamma\sqrt{|I_i'|}$, the theorem is vacuous unless $|I_i'|\ge(1/0.011)^2\approx8.3\times10^3$. This is harmless asymptotically. But it means no small-system computation, including SHALLOW's own nine-qubit check, can test the statement of Theorem A. Such computations test only the steps. Say so in "Numerical checks".

## 2. Choice of blocks and Theorem B

- **Lattice.** With side $\ell_0\ge20Dd$ and margin $5d$, five cone steps stay inside the cube, and $(1-1/(2D))^D\ge\frac12$. Correct.
- **Any layout.** Five-step sets have size at most $\ell^5$. Conflicts per input are at most $\ell^{10}$. Greedy packing gives $M\ge n/(k(\ell^{10}+1))$. Correct.
- **Union bound.** There are $n^{O(1)}$ grid pairs, and $\chi_b$ is $\frac n2$-Lipschitz, so $c_1\sum t_i\ge C\ln n$ suffices. Correct.
- **Arbitrary layout.** $\sum t_i\ge c\rho\sqrt n/(\sqrt k\,2^{10d})$, with $k\ge C(R_0^2/\rho)^2$ fixed. This needs $2^{10d}\ln n/\sqrt n\to0$, giving $d\ge\frac1{20}\log_2n-\frac1{10}\log_2\ln n-C$. Correct. Note that in Proposition T, $R_0=2A/c_0$ and $\rho=2\lambda/A$, so $k$ is a huge constant of order $A^{2C_*+6}$. The constant $C$ in the depth bound is correspondingly large.
- **Inconsistency (fix needed).** In the lattice proof, blocks are merged so that $M\le\ln^3n$. Nothing needs that cap. $t_i\le1$ needs $M\ge R_0^4$, which is a lower bound. $|\xi|^2\le0.01t_i$ needs block size at least $C(R_0^2/\rho)^2$. So merge only up to block size $\max\big((20Dd)^D,\,C(R_0^2/\rho)^2\big)$, keeping $M\asymp n/\max(d^D,C)$. With the cap, $\sum t_i\le C\ln^{3/2}n$, and the ancilla extension would allow only $a_0=o(\ln^{3/2}n)$ ancillas, not the $o(\sqrt M)$ with $M\sim n/d^D$ that SHALLOW states. Without the cap both statements hold.

## 3. Proposition T

**T1.** $N_c$ is self-adjoint because $G$ is radial, and $\int w=1$. The twirled operator $\int w(\eta)\,e^{i\eta J}\Pi_me^{-i\eta J}d\eta$ commutes with $J_a$, because $w$ is rotation invariant. Within each spin-$j$ irrep it is diagonal in $m$. So the kernel $m\mapsto m'$ depends on $j$ as well as $m$, but never on $b$. The latent variable must therefore be $(j,m)$, a refinement of Alice's sharp count. The text says "as in JOINT step 1" and leaves this implicit. The cost $\lambda^2/(16c_0^2)$ follows from JOINT's shift bound. Correct.

**T2 (referee target 2).** I checked the weight count. Write the $p$-th iterate as $\Phi(\eta)A_\eta$, with $\Phi$ polynomial in $J$. Then $D_a$ acts as $\Phi\mapsto[J_a,\Phi]+\Phi\,(J-\mathcal JJ)_a+i\partial_a\Phi$. The three kinds of term change the norm weight by $0$, by at most $+\frac14$ ($J$ degree up one and $|\eta|$ power up at least one), and by $+\frac14$ (from $\tau_0^{-1}$, or from lowering an $\eta$ power). Since $\tau$ of a degree-$2m$ monomial is $O(n^m)$, (6) follows. The $p=1$ form $C\sqrt n(\lambda^2+\lambda^{-2})$ is right. The argument is correct but stated in one paragraph. A written proof should spell out the induction.

**Label window and (7).** The operator facts used are all valid. $N_c$ commutes with $\hat\jmath$. $|J-c|^2\ge(|c|-\sqrt{J^2})^2$ holds sector by sector, so the weight of $|c|>A\sqrt n$ is at most $\Pr(J^2>A^2n/4)+C\lambda^{-2}/A^2$. For (7), the identity $(\hat\jmath+\frac12-u\cdot J)(\hat\jmath+\frac12+u\cdot J)=J_1^2+J_2^2+\frac14$ is right. Powers of $D_1^2+D_2^2$ are handled by expanding into words and using Cauchy–Schwarz. Minor slip: the weight of the part where $u\cdot J<\sqrt n/(2A)$ is $O(n^{-p/2})$ by Markov with (6), not $O(n^{-p})$. This is harmless.

**T3 (gap, fillable).** JOINT's Lemma 3 is stated for $X,X'$ on one space. Here $X=J_a$ lives on qubits and $X'=X_a$ on Fock space. One must set $X:=SJ_aS^\dagger$ on the range of $S$ (anything off it) and control the leakage of $e^{i\tau X_a}S\psi$ outside the range ($\nu>2j$). That leakage is tiny by (7), because the kicks displace by $O(\sqrt A/c_0)$ while $2j\gtrsim\sqrt n/A$. The error term $\|\hat\jmath^{-1/2}(\hat\nu+1)^{3/2}\psi\|$ also needs $j\gtrsim\sqrt n/A$ on the retained labels. This follows from the label window and (6), but should be said. Neither point is in doubt. Neither is written.

**T4 and Lemma N.** I re-derived Lemma N. The kernel is $\propto r^{\hat\nu}$, with $r=0$ for the Husimi function and $r=-1$ for the Wigner function. $\|\mathcal K_0\|_1/\operatorname{tr}\mathcal K_0=(1-r)/(1-|r|)=1/(2v')$ for $v'<\frac12$. Correct. The tail statement ("the same proof with $|\mathcal K|$ ... controls tails") is one sentence. I checked that the second moment of the positive reading is at most $C\sqrt n(\lambda^{-2}+A^2/c_0^2+c_0^2)$, so the mass outside $B_c$ is $O(\lambda^{0.1})$ up to factors free of $C_*$. Write this out.

**T5.** Positivity is correct. Restricting a 3D Gaussian to the plane gives inverse covariance $P\Sigma^{-1}P$. Cauchy interlacing gives $\det\le1/(v_\parallel v_\perp)$, so the 2D covariance has determinant at least $A^2n/4\ge j^2/4$. In two dimensions that is exactly $\Sigma+\frac{ij}2\Omega\ge0$. So it is a Gaussian state's Wigner function, and its pairing with $W$ is nonnegative. Also checked: $v_\parallel v_\perp=A^2n/4$; $\xi\cdot\Sigma_b\xi\le2\kappa_1$ on $\mathcal S_b$ in both cases; $v_{\max}=A^4\sqrt n/(c_0^2\kappa_1)$.

**T6 (referee target 1).** Item 2 is correct. In units of $n^{-1/4}$ the region is the $3\lambda$-neighbourhood of a tube of length at most $2R_1'$ and radius $\rho/R_1'$, with $R_1'\le2A/c_0$. Its volume is at most $C(\rho^{2}/R_1'+R_1'\lambda^2+\lambda\rho+\lambda^3)\le C(c_0)(\rho^{3/2}+A\lambda^2)\le C(c_0)\lambda^{3/2}$ when $R_1'^2\ge\rho$, and $C(\rho^{3/2}+\lambda^3)$ otherwise. The factor is at most $\lambda(4+18A^4/c_0^2)$. With $|B_c|^{1/2}=\Lambda^{3/2}\propto\lambda^{-1.575}n^{3/8}$ the powers of $n$ cancel, leaving $C(A,c_0)\lambda^{0.175}$.

Everything turns on whether the polynomial in $A$ is independent of $C_*$. It is. Its sources are $A^4$ from $v_{\max}$, one power of $A$ from the tube length, and $c_0$. None involves $\lambda$. So $\lambda=A^{-C_*}$ with $C_*>(\text{degree})/0.175$, roughly $C_*\ge40$, works. The same holds for the tail estimate ($\lambda^{0.1}$, the reason for the exponent $1.05$) and for $v_{\max}/\Lambda^2=CA^4\lambda^{1.1}$. The margin is thin but positive. It is not a flaw.

Item 1: $(\Lambda/s)^{3/2}e^{-A^2/4}$ with $\Lambda/s=A^{1.05C_*}/c_0$ still tends to 0. Item 3: $|\xi^*-\xi|\le2\tau_0+CR^2<3\tau_0$ for large $n$, and $|\xi^*|\le2R$. That is why the tube property is used at radius $2R$. Correct. The Duhamel and Cauchy–Schwarz bound gives $C(\Lambda R)^{3/2}R\,C(\lambda,A)$, with $\Lambda R=\lambda^{-1.05}A/c_0$ independent of $n$. It needs (6) and (7) for $A_{u\xi}N_c$, which SHALLOW asserts in one line. Correct.

**T7 and the limits (target 4).** The model is local. $c$ and $T$ do not depend on either question. Bob's rule uses only his own effects. Uniformity over circuits enters only through the tube property, whose exceptional weight $n^{-10}$ is uniform by Theorem A. The order $n\to\infty$, then $A\to\infty$, is used consistently. Every $C(\lambda,A,c_0)$ multiplies a negative power of $n$. Correct.

**Verdict on T.** I found no error. The status "PROVED" is defensible only with the gloss that T2 to T4 are written at sketch level. I would label it "written argument, compressed in T2–T4; one referee found no error", and expand those steps before any paper.

## 4. Corollary for any Bob

Lemma N gives negative mass at most $\frac12\mathbb E(\hat\jmath/2s^2-1)_+$. I computed the limit tail $\mathbb E(x/2c_0^2-1)_+$ for the density $\propto x^2e^{-2x^2}$. It equals $0.21\,e^{-8c_0^4}$ at $c_0=1$, $0.14\,e^{-8c_0^4}$ at $1.2$ and $0.09\,e^{-8c_0^4}$ at $1.5$. So the bound $Ce^{-8c_0^4}$ holds, and in fact it improves by about $1/c_0^2$. Lemma 5 with $\gamma\approx Ce^{-8c_0^4}$ gives the factor $1+c_0^4$ through $\ln(1/\gamma)$, and $B$ is bounded since $z=1/c_0^2$. Correct.

## 5. The strip theorem and why ancillas break it

The product structure of $\operatorname{tr}_SE_b$ is right. With $O_g$ on group $g$, $UO_gU^\dagger$ is supported on group $g$ widened by $d$ on each side. Strips of width $2d$ separate these, and $\langle b|\cdot|b\rangle$ factorises. The coupling cost uses only the marginal of $X_S$, whose second moment is $|S|/4$. Correct.

The trap is real. With ancillas in $|0\rangle$ the effect contains $\langle0|U^\dagger|b\rangle\langle b|U|0\rangle$, a projection, not a trace. A depth-two chain of ancilla Bell pairs with Bell measurements across a strip produces effects that contain maximally entangled projectors between groups. So the product form fails.

## 6. The ancilla extension

The reduction to $A_\xi\otimes Z^z$ is right. Those operators are products of one-site unitaries. The $Z$ strings commute with everything on Alice's side and cancel from $C$. They commute with $h(J)$, so the $\eta$ bound is unchanged. Two points need writing.

1. $\chi_b$ is normalised by $\operatorname{tr}E_b$, which can be small. Discard the $b$ with $\operatorname{tr}E_b\le n^{-20}2^{-a_0}$. Their true weight is at most $2^{a_0}\cdot n^{-20}2^{-a_0}$. On the rest, $|\chi_b|\ge n^{-10}$ forces $|\operatorname{tr}(E_bA_\xi)|\ge n^{-30}2^{-a_0}$. This costs factors $2^{O(a_0)}n^{O(1)}$, which are absorbed if $a_0+\ln n\ll\sum t_i$.
2. Drop the cap $M\le\ln^3n$ (section 2). Otherwise the claim $a_0=o(\sqrt M)$ with $M\sim n/d^D$ is not what the proof gives.

## 7. Entanglement between blocks

- **Not enough.** If $F_b$ and $\sigma$ are PPT for the same block cut, then $(\operatorname{tr}_{\rm res}F_b(I\otimes\sigma))^{\Gamma}=\operatorname{tr}_{\rm res}(F_b^\Gamma(I\otimes\sigma^\Gamma))\ge0$. With $P\le(1+\epsilon)P'$ we get $\|P-P'\|_1\le2\epsilon$, and $8((1+\epsilon)\frac34-\frac12)=2+6\epsilon$. Correct, given JOINT.
- **Domination.** $|\langle\psi|v\rangle|^2\le r\sum\lambda_i|v_{ii}|^2$ by Cauchy–Schwarz. Correct.
- **Enough.** The flip probability is $2\cdot(2M\pi/q)/(2\pi)=2M/q$, and $\|A-A_q\|_2^2\le8M/q$. The CHSH change is $\frac14(9+3)\sqrt{8M/q}=0.15$ at $q=3200M$. SPIN's bound at $ts=0.01$ is $(9-e^{-2})(1-0.02\sqrt{2/\pi}/\pi)/4=2.2049$. So $2.05$ is right. CIRCUIT's $U=e^{-2i\phi}RPRPR$ has three selector-controlled reflections. Each costs $2\lceil\log_2q\rceil$ ebits per cut (out and back), plus one ebit to fan the selector out and back between the Hadamards. That gives $6\lceil\log_2q\rceil+3$. Correct. The Hadamard-test control qubit is needed only where the sign is applied, so it costs nothing extra.

## 8. The feedback claim (Result 9): sources opened

- **Zi, Yuan, Nie and Zhang, arXiv:2608.04627**, "Efficient Depth–Ancilla Tradeoffs for Hamming Weight Computation and Symmetric Boolean Functions". Opened 27 December 2026. Corollary 4.18: "For every fixed ε>0, HWC_n can be implemented in the dynamic 2D model with depth O_ε(1)", with $O(n^{1+\varepsilon}\,\mathrm{polylog}\,n)$ clean ancillas. The dynamic model allows mid-circuit measurement and classical feedforward. Table 1 has an all-to-all standard (unitary, no measurement) model at depth $O(\log n)$ with $o(n)$ ancillas (Cor. 3.2). Table 2 has the 2D standard model at $O(\sqrt n)$ with $O(\log^2n)$ ancillas (Thm 4.8, "optimal"). The $\Omega(\sqrt n)$ argument is the parity light-cone count inside the proof of Thm 4.8. I could not confirm that it sits in a section numbered 4.1. SHALLOW's reading, that it does not cover freely post-processed outputs, is right.
- **Buhrman, Folkertsma, Loff and Neumann, arXiv:2307.14840**, "State preparation by shallow circuits using feed forward", Quantum 8, 1552 (2024). Opened. LAQCC is $\mathrm{LAQCC}(\mathrm{QNC}^0,\mathrm{NC}^1,O(1))$: constant quantum depth on a grid, an NC¹ classical controller and a constant number of rounds. Section 3.3 places fan-out in LAQCC. Via Høyer–Špalek it places Hamming weight, Exact-$t$ and threshold gates there, and Remark 3.13 says any classical TC⁰ circuit is in LAQCC. SHALLOW's sentence is supported.
- **Rethinasamy, LaBorde and Wilde, arXiv:2404.07151**, "Logarithmic-Depth Quantum Circuits for Hamming Weight Projections". Opened (abstract). The $O(\log n)$ depth needs **qubit resets**, and the circuit is a coherent Hamming-weight *projection*, a measurement. CIRCUIT needs a coherent *reflection* $f(tJ_x)$, which leaves the state otherwise intact. So this source does not support "coherent Hamming weight, depth $O(\log n)$ with ancillas" as SHALLOW uses it. Cite Zi et al., Cor. 3.2 alone, or qualify.

Composition. CIRCUIT needs a constant number of selector-controlled reflections. Each consists of a fanned-out controlled basis change, a coherent Hamming weight, a comparison of an $O(\log n)$-bit register modulo $4L$, a sign, and uncomputation. All of these are in LAQCC. So Result 9 holds as "KNOWN components plus SPIN and CIRCUIT". Two things should be said explicitly. "Constant quantum depth" excludes the classical controller, which is NC¹, that is, logarithmic depth. The ancilla count is at least $n^{1+\varepsilon}$.

## 9. Counterexample attempts

The brief: find a 2D circuit of depth $o(n^{1/2})$ whose post-processed outputs violate CHSH at $s=c\,n^{1/4}$. I paid particular attention to measurement-based tricks that move Pauli-frame corrections into classical post-processing.

**(a) Within SHALLOW's class (no ancillas, no feedback), measurement-based tricks are unavailable, and post-processing is already covered.** MBQC needs a resource state, and all of Bob's $n$ qubits are halves of Bell pairs. Using some of them as "resource" is just another unitary on all $n$ wires followed by measurement, which Theorem A covers. All classical processing is covered too. Theorem A bounds $\chi_b$ for the *full* output string $b$, and T7's model reproduces $(a\cdot T,b)$ jointly, so every function of $b$ follows by data processing. A random circuit choice is part of $b$. **No counterexample is possible in this class if Theorem A and Proposition T hold, and I found no hole in either.**

**(b) With ancillas but no feedback, deferral works exactly where it is useless.** Non-adaptive MBQC on a constant-depth 2D cluster state can apply any Clifford circuit, however deep. The Pauli frame is a known parity of outcomes and becomes a relabelling of $b$. So the class of Conjecture 6 contains every stabilizer-basis measurement. This is the case I can settle.

**Lemma S (PROVED here, short; NUMERICAL check below).** Suppose that for each question Bob applies a Clifford circuit of any depth to his $n$ qubits and any number of $|0\rangle$ ancillas, measures every qubit in the computational basis, and processes the outcomes, with a random choice of circuit allowed and no feedback. Suppose Alice's questions are $x$ and $z$ only. Then there is an exact local model, for every noise $s\ge0$ and every processing of the counts.

*Proof.* For fixed circuit, Alice's conditional (transposed) state given $b$ is a possibly mixed stabilizer state. Its unsigned stabilizer group $G$ does not depend on $b$: it is the subgroup of $C^\dagger\langle Z_i\rangle C$ compatible with the ancilla projection, restricted to the system. Let $S_X=\{u:X(u)\in\pm G\}$ and $S_Z=\{v:Z(v)\in\pm G\}$. They are orthogonal over $\mathbb F_2$, since the elements commute. Given $b$, Alice's $X$-basis string is uniform on a coset of $S_X^\perp$ fixed by the signs $\sigma_b$ on $X(S_X)$. Her $Z$ string is uniform on a coset of $S_Z^\perp$ fixed by the signs on $Z(S_Z)$. Couple them conditionally independently given $b$. The pair $(x,z)$ is then uniform on $\{0,1\}^{2n}$ provided the signs on $H=X(S_X)Z(S_Z)$ are uniform under the law of $b$. They are. Alice's marginal is maximally mixed, so $\mathbb E_b\,\sigma_b(X(u))\sigma_b(Z(v))=\langle X(u)Z(v)\rangle=0$ for $(u,v)\ne0$, and all nontrivial characters of $H$ average to zero. A direct count then gives $\Pr(x,z)=2^{-h}/(|S_X^\perp||S_Z^\perp|)=4^{-n}$. So share $(x,z)$ uniformly. Alice outputs her count from $x$ or $z$ plus her own noise. Bob draws $b$ from $\Pr(b\mid x,z)=\Pr(b)\Pr(x|b)\Pr(z|b)/4^{-n}$ for his circuit. Both marginals are exact. $\square$

Lemma S is a Gottesman–Knill-type statement. I did no literature search for it, and expect it is KNOWN in some form. Its use here: **no deferred-frame strategy built from Clifford resources violates anything, even at $s=0$**. SPIN's test needs non-Clifford elements (CIRCUIT's $\phi=\pi/6$ phases and the sign functions). In MBQC without feedback, a non-Clifford rotation that follows a teleportation picks up a random, known sign of its angle: $R_z(\theta)X=XR_z(-\theta)$. Measurement angles in the $XY$ plane flip likewise. So the no-feedback ancilla class contains, beyond Lemma S:

1. a shallow non-Clifford layer $V$ applied directly to Bob's qubits, followed by any stabilizer-basis measurement;
2. circuits of unbounded *effective* depth whose non-Clifford rotations carry independent uniformly random known signs.

Neither is covered by Theorem A, because the effective circuit is deep and nonlocal. Neither is covered by Lemma S. These are the concrete obstacles to Conjecture 6.

**(c) Attempts within these families, all failed.**

- *Phase kickback through an uncorrected GHZ fan-out.* The GHZ by-products flip control values on a random known set $F$. The kicked phase becomes $e^{i\theta\sum_i\epsilon_iX_i/2}$, with $\epsilon_i=-1$ on $F$. This signed count has correlation $\frac1n\sum_i\epsilon_i=O(n^{-1/2})$ with $J_x$. It is useless at the $n^{1/4}$ scale.
- *Bell-basis (singlet) measurements.* A singlet outcome fixes all three components of a pair, so $|\chi|=1$ on both axes for that pair. But typical outcomes have about $n/4$ pairs in each Bell state, which leave $\pm1$ random contributions, and $|\chi_b(\xi)|\approx e^{-n|\xi|^2/8}$. The typical $b$ fails.
- *Divisible codes.* A coset of the Reed–Muller code $RM(1,m)$ fixes $J_x$ modulo $n/2$. But then $S_Z\subseteq RM(1,m)$, the $Z$-outcomes range over a coset of the extended Hamming code, and $J_z$ is spread at scale $\sqrt n$ with no modular structure. In general, for any stabilizer basis, $\mathbb E_b[\mathrm{Var}(J_x|b)+\mathrm{Var}(J_z|b)]\ge n/8$, since $X_i$ and $Z_i$ cannot both lie in $\pm G$. That alone does not exclude modular sharpness, but Lemma S does.
- *Real gates only.* The state and $J_x,J_z$ are real, so the global complex conjugate of Bob's measurement gives the same statistics. If all frame flips amounted to one global conjugation, they would be harmless. They are independent from gate to gate, so this does not help.

I found no counterexample. **Conjecture 6 stays a conjecture.** SHALLOW's heuristic for it says that no bond can know the far phase without feedback. That understates the difficulty, because no-feedback circuits with ancillas *do* perform arbitrarily long-range coherent $\mathbb F_2$-linear computation in constant depth. The right formulation is the frame obstruction above.

## 10. Numerical checks (mine, scratch code, not in the repository)

NUMERICAL. Single-threaded Python. Scripts are in [shallow-code/](shallow-code/).

- **Theorem A, steps 1–5, $n=10$.** Layout: layers $\{(2,3),(4,5),(6,7)\}$ then $\{(1,2),(3,4),(5,6),(7,8)\}$, $I'=\{0,1\}$, $I=\{0,\dots,5\}$, $e=\{5,6\}$, $e^*=\{3,\dots,8\}$, $Z=\{0,1,2\}$. Cases: Haar gates with $|\xi|=0.6$, and near-identity gates with $|\xi|=0.4$. Over all 1024 values of $b$: (2) held, $\rho_e$ depended only on $b_{e^*}$ to $10^{-10}$, $\|[T,C]\|\le7\times10^{-16}$, pointwise (5) had no violations, identity (3) held to $10^{-8}$, and $\mathbb E_Z\langle T\rangle=0$. The averaged inequality $|q||\tau(he^{i\gamma J})|\le33\,\mathbb E_Z\delta+\frac12\mathbb E_Z(\eta^2+\eta'^2)$ held with slack at least 7.4. $\mathbb E_Z\eta^2\le0.17<|\xi|^2$. $\gamma$ matched the formula to $10^{-15}$.
- **$Z\cap e^*=\emptyset$:** no exception in 5000 random layouts on 8 wires.
- **Adversarial search ($n=8$, same structure, 7 gates, 112 parameters, Powell).** Layers $\{(0,1),(2,3),(4,5),(6,7)\}$ then $\{(1,2),(3,4),(5,6)\}$, $I'=\{0,1\}$, $e=\{5,6\}$, $\xi=0.5\hat x$, $\xi'=0.5\hat z$. Three runs: two minimising $\min_{b_{Z^c}}\mathbb E_Z\delta/t$ (from wide and near-identity starts), one minimising the slack of the averaged (5). The lowest ratio found was $0.55$, and the lowest slack was $6.2$. The ratio stayed of order one against the proof's $7.5\times10^{-4}$, and the slack stayed far from zero. This is a local search at a tiny size, so it is weak evidence. It found nothing near a violation.
- **Lemma S.** 100 random Clifford circuits (60 gates, $n=2,3$, up to 2 ancillas). The conditional-independence coupling gave a uniform $(x,z)$ marginal to $3\times10^{-16}$. Control: replacing $S$ by $T$ gates gives deviation $0.047$. So the test is not vacuous.
- **Corollary tail:** quadrature, as in section 4.

These checks test the steps of Theorem A, not its statement, which is vacuous at these sizes (section 1).

## 11. Fixes requested

1. Drop the cap $M\le\ln^3n$ in the proof of Theorem B. State the block count as $M\asymp n/\max(d^D,C(R_0^2/\rho)^2)$. Then the ancilla extension's $a_0=o(\sqrt M)$ is what the proof gives.
2. In the ancilla extension, handle small $\operatorname{tr}E_b$ explicitly (section 6).
3. Note that Theorem A needs $|I_i'|\gtrsim8\times10^3$, so small-system numerics test only its steps.
4. T1: say that the latent is $(j,m)$ and the kernel depends on $j$.
5. T3: write out how Lemma 3 is applied across the isometry $S$ (leakage beyond $\nu=2j$ under kicks) and the lower bound on $j$ that the error term needs.
6. T2 and T4: expand the weight induction and the tail estimate. Change $O(n^{-p})$ to $O(n^{-p/2})$.
7. Replace or qualify the Rethinasamy–LaBorde–Wilde citation (resets; projection, not reflection). Use Zi et al., Cor. 3.2.
8. Result 9: say that the classical controller is NC¹ (log depth), the rounds are constant and the ancillas number $\ge n^{1+\varepsilon}$.
9. Conjecture 6: replace the heuristic with the frame obstruction of section 9(b). Add Lemma S (after a literature check) as the proved Clifford case.
10. Status of Proposition T: "written argument, compressed in T2–T4; one referee found no error", until expanded.

## What remains open

- **Conjecture 6 in its sharpest form.** With unlimited ancillas and no feedback, does "shallow non-Clifford layer, then any stabilizer-basis measurement" ever give a violation at $s=c\,n^{1/4}$? Lemma S settles the Clifford-only case. This is the next case, and it may be tractable: the conditional states are locally rotated stabilizer states.
- **Random-sign rotations.** Do circuits whose non-Clifford rotations carry independent random known signs, of any depth, keep the tube property? A positive answer would essentially prove Conjecture 6 for non-adaptive MBQC.
- **Expanded proofs of T2 to T4**, with all powers of $A$ tracked, so that an explicit $C_*$ can be named.
- **Literature check for Lemma S.** It is probably known as a stabilizer local-model statement for two product Pauli settings.
- **Explicit constants.** Theorem A's cluster size of at least about $8\times10^3$, and $k\sim A^{2C_*+6}$ in the all-to-all bound, make the depth bounds purely asymptotic. A version with workable constants would say whether the obstruction is visible on devices of realistic size.
