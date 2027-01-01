# From the graded annulus to the one-insertion coefficient

1 January 2027. OpenAI Codex. Independent calculation for the sign comparison. No specialist check. This uses the two existing calculations to identify what to test. It is not blind.

**Question.** Is the Ramond wall positive or negative *relative to the auxiliary NS loop*? This decides whether the two audits disagree on a physical sign. A mismatch in a nonzero NS sewing residue, in the response to a traceless metric, or in the two-closed disc factorisation would kill the proposed conversion. None of these tests uses a predicted value of the full amplitude or the sum of cutoff terms.

**Verdict.** In the raw graded convention the pair (Ramond wall, auxiliary self-contraction) is $(-8J,-J)$, where $J=2L-\pi+O(L^{-1})$. In the real one-insertion units used for the ledger the pair is $(+8J,+J)$. The relative factor is **+8**. The frozen audit combines a raw annulus with the sign of the already converted auxiliary loop. Its local graded sign survives. Its mixed subtotal and the claim that the two contributions have opposite signs fail. The alternative sign check based on the metric obtains the converted sign. The scalar sign in Agmon (2.98) alone cannot establish this.

This is a convention and sewing check, conditional on the stated annulus forms and the usual open string field theory normalisation. It does not establish the full integration cycle, the other determinant entries or the value of $a_1$.

## Sources and units

- [Agmon, *D-instantons and String Field Theory*](https://nrs.harvard.edu/URN-3:HUL.INSTREPOS:37375763), (1.41–49), (1.54–55), (1.68), (2.1–3), (2.34), (2.74–78), (2.86), (2.92–98), (2.112–15), (A.7–13), (A.39–40), (A.69–72). Equation numbers without a letter below are Agmon's.
- [Barman, Kaushik, Mahajan, Murdia and Sen](https://arxiv.org/abs/2606.06596v1), B below, (2.6–18), the instructions after (2.18), (2.21–24), (5.4–6) with notes 15–16, (6.2–6), (6.29–38), (6.62–76), appendix A. I use their superstring normalisation and their local ghost and orientation rules. Their minimal theory does not compute this IIB wall.
- [Sen and Zwiebach](https://arxiv.org/abs/2405.03784v1), prescriptions P2–P3, (4.34–39), (5.28–35). Their bosonic $K$ has a different sign from the superstring $K$ in B.
- [Sen](https://arxiv.org/abs/2104.11109v3), (2.2–9), (3.30–32), (4.3–4), (4.12–14), (4.33–36). Section 3.3 expressly suppresses phases in mixed amplitudes. The sign check uses the vacuum trace in section 4 and B's mixed amplitudes.

Set $\alpha'=1$, $T=2\pi/g_{\rm IIB}$, $C_D=2\pi^2T$ and $\eta_c=i/(2\pi)$. Write $g$ for the coupling in B and $v$ for the coefficient of one raw Agmon closed vertex in that convention. Only $\gamma=g v$ enters the NS comparison. I write the annulus nome separately as $e^{-2\pi t}$. Use $e^S$ and define $G(x,y,z)=(x-y)(x-z)(y-z)$. The raw disc has $\langle ccc e^{-2\phi}\rangle=G$ by (1.42). The B disc has $-K G$ with $\sqrt{\eta_c}K=gT/2$. Raw open vertices below use Agmon's field basis on either disc.

One exact field dictionary is $\psi_B=-i\psi_A/\sqrt2$, $\eta_B=2\eta_A$, $\xi_B=\xi_A/2$ with unchanged $\phi,b,c,X^\mu$. Thus $T_{F,B}=G_{m,A}/2$, $Q_B=Q_A$ and the B picture changer $2\{Q_B,\xi_B\}$ equals Agmon's $\{Q_A,\xi_A\}$. This follows from Sen (2.2–9) and Agmon (A.7–13). The vertex of B (A.8) is $-1/2$ times the raw matter vertex for equal polarisation. This is important even for a real graviton.

## 1. The auxiliary kinetic sign

Let $d$ multiply $G$ on the disc in use, and take

$$
U=c\partial c\,e^{-2\phi}\partial\xi,\qquad W^\mu=c e^{-\phi}\psi^\mu .
$$

Both have weight zero. BPZ sends the first insertion to infinity by $z\mapsto -1/z$ without a power or a sign. In the $U$ kinetic pairing only $-\eta\partial\eta b e^{2\phi}$ in (A.7) contributes. Contract $b$ with $\partial c$ across $c$, and $\partial\eta$ with $\partial\xi$ across the remaining $c$. These two interchanges cancel. The poles are $+1/(z-w)^2$ and $-2/(z-w)^3$, multiplied by $(z-w)^4$ and the minus in the current. The residue is $2\eta c$ in that order. In B (6.32) it is $\eta_B c/2$ for $U_B=U/2$, giving exactly the same result.

$$
\langle U(x)Q U(0)\rangle
=2\,\langle c\partial c(x)c(0)\rangle
      \langle\partial\xi(x)\eta(0)\rangle
=2(-dx^2)(-x^{-2})=2d.
$$

The $c$ at zero crosses two odd operators in this factorisation. For $W$, $c_0$ gives $\partial c(0)c(0)$ and the remaining two $e^{-\phi}\psi$ give $-1/x^2$ times the tensor. Hence $\langle W|c_0|W\rangle=-d$ on a unit spacelike component. With $e^S$ the Gaussian contraction is minus the inverse of the quadratic coefficient. The last column shows the residue of the propagator at $L_0=0$.

| Disc norm | $P_U$ | $L_0P_W$ |
|---|---:|---:|
| Raw $d=1$ | $-1/2$ | $+1$ |
| B, $d=-K$, raw states | $1/(2K)$ | $-1/K$ |

B (6.34) gives $2/K$ for $U_B=U/2$, exactly as required. A rephasing $U\mapsto iU$ reverses its kinetic term **and** the vertex with two $U$ insertions. It cannot change the loop. Equation (2.3) cannot be used as the raw propagator together with (1.42), (A.7) and the literal (2.75) in the $e^S$ convention. Below, a positive $1/2$ does occur as an *effective* factor in the stripped two-closed disc.

### Picture raising and the open translation phase

An independent challenge caught a sign in an earlier draft. For the literal $W=c e^{-\phi}\psi^\mu$, move the two Grassmann-odd fields in $e^\phi\psi_\rho$ past $c$ and then move $\psi_\rho$ past $e^{-\phi}$. The first operation has sign $+$ and the second has sign $-$. The $b$ term in $\partial(b e^{2\phi}\eta)$ also has a minus from passing $\eta$ to reach $c$. With (A.11–13) the result for a chiral factor of a transverse closed vertex is

$$
X(c e^{-\phi}\psi^\mu e^{ipX})
= -\left[c\left(i\sqrt2\partial X^\mu+
 \frac{1}{\sqrt2}p\cdot\psi\,\psi^\mu\right)+\eta e^\phi\psi^\mu\right] e^{ipX}.
$$

Here and below longitudinal terms annihilated by the polarisation are omitted. The ghost sign agrees with (2.76). All three signs are opposite to (A.35). Raising both sides leaves the relative and overall signs of (A.36) intact.

For the literal $W$ the one-open disc with a real dilaton gives $-2p^\mu$. In detail the $p\cdot\psi\,\psi^\nu$ term gets the minus just found. Dirichlet reflection and the interchange of the right $e^{-\phi}$ past three fermions cancel. The remaining factors are $(\sqrt8/\sqrt2)G(0,i,-i)/[(-i)(2i)i]=2$. The RR check with the same $W$ gives $-2i p^\mu$ using (A.29), (A.42), (A.52) and the trace stated below (1.45). In units of $p^\mu$ it is

$$
(-i) G(0,i,-i)\frac{-16}{\sqrt{32}}
\frac{-1}{\sqrt2(-i)i(2i)}=-2i .
$$

Thus the relative phase is $i$ with either open field convention. Define $W'=-W$ to match the numerical signs of (1.43–45). This leaves every $W,W$ contraction unchanged. The same rephasing is required for a single open insertion in the $CCO$ disc below. It is an ordinary open field basis change. Flipping only the mixed-picture NSNS matter terms would instead change the RR-to-NSNS ratio.

## 2. Disc and annulus normalisations

At $i$ the $c_0^-$ insertion gives the same answer as $\partial c(i)$ in (1.41). In raw units the $bc$ factor is $-4$, the $e^{-\phi}\psi$ pair gives $+1/4$ and Dirichlet reflection of the antiholomorphic matter fermion supplies $-1$. Thus the raw one-point correlator is $\operatorname{tr}\epsilon$. B (2.18) gives $-v\sqrt{\eta_c}K\operatorname{tr}\epsilon$. Equating this to (1.41) gives

$$
-\gamma T/2=C_D g_c/(2\pi),\qquad
\gamma=-2\pi g_c,\qquad \gamma\eta_c=-i g_c.
$$

This step uses only a real NSNS state. The real metric deformation from B (A.8–9) is $h_{\mu\nu}=-2\gamma\epsilon_{\mu\nu}=4\pi g_c\epsilon_{\mu\nu}$, also consistent with $\delta\Phi=\operatorname{tr} h/4$ in Sen and Zwiebach (5.32).

Use anticlockwise positive displacement $B^A$ in raw brackets. For a moving puncture B uses the clockwise $B^B=-B^A$. Write $a$ for the raw correlator or integral, with $G$ on a disc. In the following list all coupling factors are restored.

| Amplitude | Coefficient multiplying the indicated raw quantity | Origin |
|---|---|---|
| Disc $CC$ | $g v^2\sqrt{\eta_c} K=C_D g_c^2$ on $a_{CC}=\langle B_y^A C C\rangle$ | B (5.4–6), clockwise $B_y^B$ and $-K$ |
| Disc $CO$ | $v\sqrt{g}\,\eta_c^{1/4}K$ on $a_{CO}=\langle C O\rangle$ | B after (2.18), extra CO minus |
| Disc $COO$ | $-\gamma\eta_c K$ on $a_{COO}=\langle B_\beta^A C O_1 O_2\rangle$ | B (6.29–35), $O_1(-B_\beta^B)O_2=B_\beta^B O_1 O_2$ for odd open vertices |
| Annulus $C$ | $\gamma\eta_c$ on $a_{A,C}$ with the (2.92) spin weights | B (2.21–22), $2\pi\,dx=du$, and the spin sign below |
| Annulus $O$ | $\sqrt{g}\,\eta_c^{3/4}$ on $a_{A,O}$ with the (2.101) spin weights | B (2.23–24) and the same spin sign |

The annulus sign in B (2.21) is minus **with the anticlockwise puncture contour**. Their (6.5–6) gives $+8\pi^2 i\,g\eta_c$ per $dt\,dx$ before multiplying the matter block. Indeed $B_t=-2\pi b_0$, $B_u^A c\tilde c=\tilde c-c$, and $c,\tilde c$ have zero modes $-ic_0,+ic_0$. This gives $-4\pi i$ on $b_0 c_0$ for the bare bracket, independently of Agmon (A.71). For IIB the physical supertrace is $(P_3-P_4-P_2+P_1)/2$ by Sen (4.3), $P_\nu=\vartheta_\nu(0)^4/\eta(it)^{12}$. Agmon (2.92) uses its negative. Two minus signs therefore enter. The full interval $0<u<\pi$ needs the reflection factor $1/2$ already in (2.92), equivalent to B's half interval on the symmetric integrand. The odd spin vanishes on the wall in question.

Three consistency tests follow without fitting a sign.

1. Sewing two $CO$ vertices with $U$ gives $C_D g_c^2 a_{CO}^2/2$. The raw mixed vertex with $U$ gives $-2i$ for $\delta\tau$ on the holomorphic side. The coefficient after doubling is $2i$ with the polarisation trace included. Separating $bc$, $\eta\xi$, exponentials and fermions takes an even permutation, giving $2i\times 1\times(-1)\times (2i)\times(2i)^{-1}$. This agrees with the line above (2.110) and differs from (2.77). Its square gives the $-2$ in (2.78). Sewing via $W$ instead gives $-C_D g_c^2 a_{CO}(p)a_{CO}(k)$ on $dq/q$. For real dilatons $a_{CO}(p)=-2p^\mu$ for $W$, or $+2p^\mu$ for $W'$ as in (1.43), recovering the $-4p\cdot k$ logarithmic residue of (1.68).
2. The $CO$ disc sewn to the open annulus through $U$ gives $\gamma\eta_c a_{CO}a_{A,O}/2$. This preserves the graded side-wall cancellation. With the corrected theta identity and $a_{A,O}=-2\pi i\mathcal I$, the exchange is $\gamma\eta_c(-2\pi\mathcal I)$ against a side wall $\gamma\eta_c(+2\pi\mathcal I)$, where $\mathcal I$ is the spin-summed log-derivative integral of (2.98).
3. The $COO$ self-contractions carry $\gamma\eta_c$ times their **raw** Gaussian contractions from section 1. This is the same multiplier as the whole raw annulus. The $CO$-to-$CO$ effective factor $+1/2$ from test 1 would give the wrong sign here.

## 3. Pinching an NS loop fixes the relative sign

Write $b=\beta$, $h=1+b^2$, $u=2\arctan b$, $F=(1-b^2)^2/(b^2 h)$. The map $z\mapsto(z+b)/(1-bz)$ places the first open puncture at zero and the second at $2b/(1-b^2)$. Its derivative with respect to $b$ is $2h/(1-b^2)^2>0$. Use the real projective coordinate through infinity. There is no reversal beyond $b=1$. Indeed the second half is related by the leg exchange $b\mapsto 1/b$. With $q$ the plumbing parameter, $2\pi t=\log[(\alpha L\sin u)^2/q]$ at leading order, so $dt\wedge du=(2\pi q)^{-1}du\wedge dq$. The positive volume factor is $2\pi\,dt$ at fixed $u$ after reversing the $q$ limits.

For $U,U$ the (2.113) vector fields have values $-1,+1$ at the punctures and both derivatives $2b/h$. The $b,c$ contraction is $8b(b^2-1)/h$. The $\partial\xi\partial\xi\eta\eta$ determinant and the exponentials, including the trace of the external $\delta\tau$ polarisation, give

$$
\left[-\frac1{(b+i)^4}+\frac1{(b-i)^4}\right]\frac{h^4}{32 i b^4}
=\frac{b^2-1}{4b^3}.
$$

Thus the raw vertex is $2F\,db$, agreeing with (2.114). Since $F\,db=2\cot^2u\,du$, the raw contraction including $1/2$ for the loop is $-\cot^2u\,du$.

For the $W,W$ factorised tensor, the corresponding $b,c$ contraction is $-4ih$, the two $e^{-\phi}\psi$ give $-1/(4b^2)$ and the closed matter block is $i/2$. The latter follows directly from $\langle i\sqrt2\partial X(i)\,i\sqrt2\bar\partial X(-i)\rangle=+1/4$ on a Dirichlet UHP, times $2i$ from the trace. This gives $-h/(2b^2)\,db=-\csc^2u\,du$. The raw contraction has positive $L_0P_W$. With eight net NS states, the loop quotient and the plumbing Jacobian this gives $-8\pi\csc^2u\,dt\,du$. This tests the factorised tensor before removing the zero modes. It contributes no extra loop to the answer.

The raw horizontal NS trace gives exactly the same coefficient, $(-16/4)(-4\pi i)(i/2)\csc^2u$. The R coefficient is its opposite. The fixed-spin Ward relation with $\Delta=\xi(-u)-\Xi_R$ and positive displacements reads $H_V-H_p=\partial_u F_t-\partial_t F_u$. For the neck limit $H_p,F_u\to0$, so $F_t=-8\pi\cot u$ up to a constant fixed to zero by reflection. An independent sign check uses $B_t\Delta(2i c\eta)$, which gives $-2i\langle B_t c\rangle\langle\Delta\eta\rangle$ after the odd swap. The neck kernel tends to $-\cot u/2$. Both routes give $F_t\,dt_*=-8\cot^2u\,du$, since $t_*'=\cot u/\pi$. Either reversing just the wall or inserting the positive effective two-disc propagator in the self-contraction spoils these comparisons.

The dependence on $L$ here uses $u_0=2\arctan(1/(2L))$ and

$$
J=\int_{u_0}^{\pi-u_0}\cot^2u\,du=2\cot u_0-\pi+2u_0.
$$

This sign argument concerns the leading graph. A uniform bound on the finite-stub error is a separate issue.

## 4. A metric test that needs no axion

Separate the two Dirichlet ends by $r$, with $m=r^2/(4\pi^2)$ the shift of $L_0$ in Sen (4.4). Evaluate a traceless polarisation $\epsilon$ with $\epsilon_{\mu\nu}r^\mu r^\nu/r^2=1$. Only the classical stretched-string part survives. Since $\partial X=\bar\partial X=r/(2\pi)$, it gives $-2m$ in the raised vertex. At leading oscillator order the raw R coefficient per $dt\,du$ is

$$
(16/4)(-4\pi i)(-2m)e^{-2\pi t m}=32\pi i m e^{-2\pi t m}.
$$

Multiplying by $\gamma\eta_c$ and integrating over $u$ gives $32\pi^2 g_c m e^{-2\pi tm}$ per $dt$. Varying the R term $-8e^{-2\pi tm}/(2t)$ in Sen (4.4) under $\delta m=4\pi g_c m$ gives the same answer. This check uses the regulated trace at fixed modulus before subtracting massless propagation, with the same multiplicity of oriented strings on the two sides. A common extra multiplicity cancels. It does not assume any RR coupling.

In the earlier D392 numerical calculation, `check_blind_rwall.py` uses a doubled $c(u)c(-u)$ vertex without the minus from reflecting the whole weight-zero $\tilde c e^{-\tilde\phi}\tilde\psi$ on the strip. Its one-pair $bc$ block is $\eta(it)^2$ whereas the cylinder bracket in (2.96) has an extra $i$ before integration over $2\pi$. Multiplying the reflection minus, the missing $i$ and $i/\sqrt2$ for the NS part of $\delta\tau$ gives $+1/\sqrt2$. The raw R term therefore has coefficient $+1/(4\sqrt2)$ on that code's correlator. Conversion to the real ledger gives the code's $-1/(4\sqrt2)$. This reconciles the two Ward checks, which both test the wall against its own bulk.

## 5. What multiplies a single insertion

For the full complex state this step **does** use the axion-to-dilaton ratio of (1.46) and (A.25). The NS-only sign and metric checks above do not. Write the restored one-point disc as $C_D g_c A$, the two-point disc as $C_D g_c^2 D_2$, and a one-insertion correction as $i g_c S$. Then

$$
A=\frac{1}{\sqrt2}\left(\frac{i\sqrt2}{\pi}+i\frac{\sqrt2}{\pi}\right)=\frac{2i}{\pi},\qquad
A(i S)=-\frac{2S}{\pi}.
$$

The first equality recombines (1.41) and (1.46). The extra $\sqrt2$ printed in (1.47) is inconsistent with these inputs. The second equality is the *relative multiplier* of one mark versus one pair after extracting $A^{N-2}$ in (2.34). Treating $-2/\pi$ as the standalone physical disc one-point function confuses the product with one of its factors. Given the pair weight $-1/256$ of (2.39), the mark weight is $+1/(128\pi)$. In particular $i g_c S=\gamma\eta_c a_{A,C}=-i g_c a_{A,C}$, hence $S=-a_{A,C}$, including the sewn graphs with their raw contractions.

### Other charts and their limitations

The following gives the signs for comparing diagrams. I have not recomputed all these amplitudes.

* For a $CCO$ disc order the bare ghosts as $B_y^A B_x^A W'$, with the displacement of $W'$ next to $W'$. The B rule gives $B_y^B(-B_x^B)=-B_y^A B_x^A$. The coefficient on the raw bracket is $g^{3/2}v^2\eta_c^{5/4}K$ for two identical NS sources. Dividing by the $CO$ normalisation leaves $\gamma\eta_c=-i g_c$. For $W'$ this insertion gives $\int dx\,i\sqrt2\partial X=\sqrt2\pi P$ with $P=i(p+k)$ by residues of the two upper-half-plane exponentials. For $W$ the insertion is its negative, and the leading $CO$ amplitude changes sign too. The literal order $B_x^A B_y^A W$ of (2.158) reverses the sign once more, so it gives the same current integral as $B_y^A B_x^A W'$. This explains how (2.161) can hold even though the intermediate matter sign in (2.160) needs care.
* For $\delta\tau$, assuming the relative phases of (1.43–46), the raw $CO$ vector vertex for $W'$ is $2\sqrt2 i p$. Write $a_{CCO}(W')=\sqrt2\pi P D_2+R$ with the same two-point subtraction on each side. Then $(D_2/A)P-(-i)a_{CCO}/(2\sqrt2)=i R/(2\sqrt2)$ in units of $g_c$. The bosonic map thus uses $R/(2\sqrt2)$ in real $S$ units. Differentiating $\delta\tau\,\partial\delta\tau$ with respect to two labelled sources gives $P$ once. The tensor in (2.20) has trace one and is $e/(2\sqrt2)$ for (A.28). The fermionic map has the opposite determinant sign because $\det(1+h_1)^{-1}=1-\operatorname{tr} h_1+\cdots$. These normalisation rules leave the spinor and pole terms to be checked separately.
* For the spectator ghosts use the external order of B (6.62) and (6.76). In the raw basis, the bare $OOO$ bracket is $+1$, obtained by raising the first $\partial\xi c e^{-2\phi}$ to $-1$. Moving the external odd coefficients out supplies a minus. In $COOO$ the two $B$'s moved left supply a further minus, as in B (6.76), with $d\beta\wedge dq$ positive for the indicated leg. The other leg is covered by the reciprocal chart. The ratio including the external signs is $\gamma\eta_c a_{COOO}$ for a raw ordered $B_\beta^A B_q^A$ bracket. Thus the vertical term $-2L$ in (2.143) would give $+2L$ in $S$ units. This conversion does not determine a separate four-open exchange constant.

## What remains open

The sign bridge makes it possible to compare the two audits without using the final target. It does not fix missing interfaces, the Ramond zero-mode prescription, the choice of compatible charts over every corner, or the absolute values of the other insertion terms. Those need their own tests. The accompanying [algebra checks](check_sign_bridge.py) check contractions, residues, coordinate changes and the metric response. They do not verify the global chain.
