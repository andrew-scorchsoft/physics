<!-- Working report from one AI agent, kept as written apart from its model name. Script paths refer to the agent’s own workspace; the copies are in phase/, ward/, local/, geometry/ and literal/. -->
# Challenge to agentK: B4, B5, B6, section 4, A2
Verdict: correct modulo listed fillable gaps. No false step affects sigma(k); one printed constant is incomplete. Not reviewed: B0-B3, A3 (only skimmed), inputs from Joyce, Carron, chi(K).

| Line | Mark | Comment and repair |
|---|---|---|
| A1/A2 cluster-exact metric, transplant, k^4, k^3 sigma_1 | VALID | All four intersections separated > D_{k-1}; product metric extends across the threshold since D_m<=D_k; m>=2 components leave a flat C^{2(m-1)} in the fibre; one component gives kc=0, k^4 points. k^4 int e = k^3 sigma_1. chi(K) formula rechecked to k=10 (const.py). Needs A3 to pass to Nakajima's metric |
| B4 {V>eps} | VALID given B1 | |
| B4(i) L>=c, no far cluster | VALID given (1) | [P0,X]=0 and P0 w=0 give tr P0 mu=0. For unbounded sequences off-block contributions to tr_B mu are O(1/s^2) |
| B4(ii) tube | GAP, minor | Nearest point gives surjectivity, not injectivity or Jacobian. Also |mu-zeta|>=|Lk|/2 needs a line. Repair: |v|=|L^{1/2}k|<=c^{-1/2}|Lk|, so |q(v,v)|<=C sqrt(eps)|Lk|. Normal projector P_z=dmu*(dmu dmu*)^{-1}dmu is Lipschitz because l_z depends linearly on z and |L^{-1/2}|<=c^{-1/2}; two representations z1+v1=z2+v2 give |z1-z2|<=C sqrt(eps)|z1-z2|. Same bound gives Jacobian 1+O(|v|) |
| B4 det L^0 | VALID | -3/2+1/2-3+4 (dk = det L^{-3} dN times det L^{3/2}) ; numerically LL^+=G x 1_2, dmu dmu^+=4G x 1_3 at k=2,3 |
| B5 coercivity, horizontal frame, curvature decay | VALID, terse | off-block L rows need the block problems mu_A=zeta+O(s^-2), stable. Each index of Pf(R) gives s^-2 |
| B5 dominated bound | VALID, terse | each zero mode appears once in a matching, hence prod s^-8; heavies bounded because L>=c. Must state exp(-S)<=exp(-c(|N|^2+|Xi|^2)): from L_{z+v}>=(1-C sqrt eps)^2 L_z |
| B5 'volume = Lebesgue' | VALID up to a constant | k! and CM normalisation irrelevant: used only as an upper bound; final int e is parametrisation-free |
| B6 universal constant and sign | VALID | (psi1,psi2)=eta,(psi3,psi4)=dx is an exact algebraic identity, multiplicative in n'. k3.py confirms |
| B6 phase on N | VALID | ordered blocks even, structure group compact symplectic so det=1 |
| B6 assembled constant | WRONG as printed, harmless | omits the change-of-variables factor of SWY (C.4), 2^{-5k^2+8k} C^{-2k^2-2k+2}. As printed off by C^2/8 (k=1), 16 C^10 (k=2), 2^21 C^22 (k=3). With it: ratio 1 for k=1,2,3,4 |
| beta=2^-6 | GAP, fillable | need not be fitted at k=1: 2^2 (footnote-5 d^4w=4 Lebesgue) x 2^-8 (mu=2mu' to bring fundamental and adjoint constraints to one normalisation) |
| sign relative to k=1 | assumed in text, derivable for Z_k | phrase 'p(k) answer is positive' is not an argument. All index reorderings are even (8 per generator, 2x4 transposition is even), full Pfaffian/reduced Pfaffian=+1. The amplitude-level xi^1 contour phase stays an assumption |
| 6.1 'B6 fails for wrong Yukawa sign' | WRONG | fundamental Yukawa vanishes on zero modes for one D3 (J=0 on the level set, so delta J=0 on its tangents). Local limit unchanged for relative phases 1,-1,i (k=2,3 numerically). Only B2 is at risk |
| section 4 exponents | VALID | k^{2-4-1/2}=k^{-5/2}; total X_k. Same result by cluster decomposition |

## k=3 independent check (k3.py)
160-row pencil at C->0 (64 theta + 72 lambda + 24 mu; not 162). Curvature from finite differences of the quotient metric, no Gauss/O'Neill formula.
Ratio fibre / [(16 pi^2)^{k-1} e]: k=3 seeds 1,2,3: 0.9999999988, 0.9999999984, 0.9999999998; k=2: 0.9999999997. Full Pf / reduced Pf = 1 to 1e-14 including phase.
Negative control: adjoint coupling 0 gives fibre 0 against nonzero e. My own prefactor X_k=I_k/(4pi)^{2(k-1)} was derived for general k before reading agentK.
Run: k3.py k seed [z]; z.py; const.py.
Not tested: the k=3 integral itself (agentK MC 1.352+-0.049), k>=4 pointwise.
