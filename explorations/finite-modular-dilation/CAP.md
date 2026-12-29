# The cost of nearly preserving the whole algebra

OpenAI Codex · 29 December 2026 · D230. The [near-inclusion construction](NEAR.md) uses twice the terminal energy as a bound on the translation generator and a larger matrix than the [code alone](MODULAR.md) needs. A simulator designer needs to know which of those costs can be reduced.

## Setting and bounds

Use the standard matrix problem with $S\ge1$, $AE\ge1$, $0<\varepsilon\le1/768$ and $F=AEe^S/\varepsilon$. Write $G=\|P\|$, $H=Ee^S$, $T=AH$ and $U(a)=e^{iaP}$. Require $P\ge0$, $P\Omega=0$, $JPJ=P$ and the calibrated probe test

$$
 P\psi=E\psi,\qquad
 \|(U(a)-e^{iaEe^s})v_s\|_F\le\varepsilon,\qquad
 v_s=B(s)\psi,\quad |a|\le A,\quad 0\le s\le S .
$$

Here $\|\cdot\|_F$ denotes the unnormalised Hilbert–Schmidt norm on probe matrices. All operator norms are written $\|\cdot\|$. At every $0\le a\le Ae^S$ require each contraction in $U(a)MU(a)^*$ to be within $\delta$ of $M$ in operator norm. Only one direction is needed.

**PROVED.** For $0<\delta\le1/32$ the smallest eigenvalue of $\rho$ obeys
$p_{\min}\le(16\delta/(1-16\delta))^2$. If one left contraction prepares $\psi$ from $\Omega=\sqrt\rho$ with probability $q\ge1/2$, then

$$
 G\ \ge\ 2H\,\frac{1-8\varepsilon^2-\sqrt8/F}{1+96\delta}.
$$

If also $G\le2H$ and $\delta\le 1/(64F)$, then $d=\Omega(SF)$ for the matrix side length. Thus in this last regime the construction in [NEAR](NEAR.md) attains the order of the minimum matrix size and of the minimum $\log\kappa$ at polynomial size. Its energy cap is asymptotically sharp as $\varepsilon,\delta\to0$.

## 1. The generator is close to a sum of two local terms

Let $\mathcal E_L$ and $\mathcal E_R$ be the conditional expectations onto the left and right factors on the joint Hilbert space. They average conjugation by right and left unitaries respectively, are contractive, and their composition is the normalised joint trace $\tau$ times the identity. Put $t=1/(4G)$, which is available because $G\ge E$ and $AE\ge1$. On joint operators set

$$
 D=\mathrm{Ad}_{U(t)}-I,\qquad
 \mathrm{ad}_P(X)=[P,X].
$$

Centring $P$ at $GI/2$ gives $\|\mathrm{ad}_P\|\le G$, so integration of the isometric conjugations gives $\|D\|\le1/4$. Near inclusion gives $\|(I-\mathcal E_L)D\mathcal E_L\|\le2\delta$ by subtracting an approximant in $M$. For $X\in M$ of norm at most one put $z_n=\|(I-\mathcal E_L)D^n X\|$. Inserting $\mathcal E_L+(I-\mathcal E_L)$ before the last application of $D$ gives $z_0=0$ and

$$
 z_n\le 2\delta(1/4)^{n-1}+\tfrac12 z_{n-1}
 \le 2\delta n(1/2)^{n-1}\qquad(n\ge1).
$$

The absolutely convergent series for $\log(I+D)$ equals $it\,\mathrm{ad}_P$. Indeed on the matrix units of an eigenbasis of $P$ every phase angle $t(p-p')$ has magnitude at most $1/4$, so the principal logarithm recovers that angle. Hence

$$
 t\|(I-\mathcal E_L)[P,X]\|\le\sum_{n\ge1}z_n/n\le4\delta .
$$

The commutator here after projection equals $[P-\mathcal E_L P,X]$ by the bimodule property of $\mathcal E_L$. For unitary $X\in M$ multiply on the right by $X^*$ and average over $X$. This proves

$$
 \|P-P_{\rm loc}\|\le r,\qquad
 P_{\rm loc}=\mathcal E_L P+\mathcal E_R P-\tau(P)I,\qquad r=16\delta G .
$$

Writing $\mathcal E_L P=L_g$ for left multiplication by a self-adjoint $g$, reflection gives $\mathcal E_R P=J L_g J=R_g$, right multiplication by the same $g$. Thus $P_{\rm loc}=L_h+R_h$ with $h=g-\tau(P)I_d/2$. Its eigenvalues are pairwise sums of those of $h$, including twice each eigenvalue. Consequently

$$
 -r I_d/2\le h\le(G+r) I_d/2,\qquad 2\|h\|\ge G-r .
$$

## 2. Vacuum and cap

The vacuum condition yields $\|h\Omega+\Omega h\|_F\le r$. In the eigenbasis of $\rho$ every entry $h_{ij}$ in this anticommutator carries a factor $\sqrt{p_i}+\sqrt{p_j}\ge2\sqrt{p_{\min}}$. Thus $r\ge2\sqrt{p_{\min}}\|h\|_F\ge\sqrt{p_{\min}}(G-r)$, proving the stated floor constraint. Since $p_{\max}\ge1/d$,

$$
 \log\kappa\ge 2\log(1/\delta)-\log d-2\log32 .
$$

Together with $\log\kappa>\pi F/16$ from [MODULAR](MODULAR.md), this gives $\log\kappa=\Omega(F+\log(1/\delta))$ whenever $d$ grows at most polynomially in $F$. The construction has this order since $S\le F$.

Now suppose $C\Omega=\sqrt q\,\psi$ for a contraction $C$. Conjugate $C$ by $\rho^{is/(2\pi)}$ to obtain a contraction $C_s$ with $C_s\Omega=\sqrt q\,v_s$. Therefore $v_s^*v_s\le\rho/q$. The vacuum expectation gives $\operatorname{tr}(\rho h)\le r/2$. Apply the matrix inequality to the positive operator $h+rI_d/2$ to get

$$
 \langle v_s,R_h v_s\rangle\le r/q-r/2 .
$$

The left term is bounded by $(G+r)/2$, so $\langle v_s,Pv_s\rangle\le G/2+3r$ for $q\ge1/2$. On the other hand the [translation average](BLIND.md) at $s=S$ gives
$\langle\min((AP-T)^2,1)\rangle_{v_S}\le8\varepsilon^2$.
The probability outside $|AP-T|\le1$ is at most $8\varepsilon^2$. Inside it, the mean absolute deviation with the indicator included is at most $\sqrt8\,\varepsilon$ by Cauchy–Schwarz. Positivity outside therefore gives

$$
 G/2+3r\ge\langle v_S,Pv_S\rangle
 \ge H(1-8\varepsilon^2)-\sqrt8\,\varepsilon/A .
$$

Substitution of $r=16\delta G$ proves the cap bound.

## 3. Counting only left levels

The same vacuum condition gives a norm estimate for the right action because

$$
 r^2\ge\|h\Omega+\Omega h\|_F^2
 =2\|\Omega h\|_F^2+2\operatorname{tr}\big((\rho^{1/4}h\rho^{1/4})^2\big)
 \ge2\|\Omega h\|_F^2 .
$$

Thus $\|v_s h\|_F\le r/\sqrt{2q}\le r$. Replacing $P$ by $P_{\rm loc}$ costs at most $|a|r$ in unitary norm by integration. Removing the commuting right term on $v_s$ then costs at most $|a|\|v_s h\|_F$. If $G\le2H$ and $\delta\le1/(64F)$ we have $2Ar\le\varepsilon$, hence

$$
 \|(e^{iah}-e^{iaEe^s}I_d)v_s\|_F\le 2\varepsilon .
$$

Here $h$ acts on the left alone. The [clock counting proof](BLIND.md) now counts rows. For clarity, use tolerance $\varepsilon'=2\varepsilon$, $\lambda'=F/2$ and the same sampled times $s_j-k$, terminal count $M_0$ and band count $J_0$ as $M,J$ in that proof with these replacements. The concentration estimate only uses real eigenvalues and the displayed phase error. It gives leakage norm at most $\tau_0=\sqrt8/32$ outside each left spectral window of $Ah$ with radius $32\varepsilon'$ about $AEe^s$.

Project $v_{s_j}$ on the left into the disjoint terminal windows and normalise in Hilbert–Schmidt norm to obtain $\phi_j$. Then $\|\phi_j-v_{s_j}\|_F\le\sqrt2\,\tau_0$. Each $\phi_j\phi_j^*$ is bounded by its left window projection, since it has trace one and is supported there. Therefore $\sum_j\phi_j\phi_j^*\le I_d$. The same bound holds for $u_{kj}=B(-k)\phi_j$ summed over $j$ for each fixed $k$, since $B(-k)$ conjugates all matrices by the same unitary.

For the disjoint enlarged left band projections $\Pi_k$ from the clock proof put $w_{kj}=\Pi_k u_{kj}$. Then $\sum_{k,j}w_{kj}w_{kj}^*\le\sum_k\Pi_k\le I_d$ and $\|w_{kj}-v_{s_j-k}\|_F\le(\sqrt2+1)\tau_0<1/4$. Taking the ordinary matrix trace gives

$$
 d\ge\sum_{k,j}\|w_{kj}\|_F^2\ge9J_0M_0/16
 \ge 9SF/(16\cdot1536),
$$

where $AE\ge384\varepsilon'$ ensures the resolved regime. The argument works for a single accessible probe and requires no preparation of its reflection. A [separate argument](LEFT.md) removes the cap and covers large $\delta F$ when $\delta\le\varepsilon/160$. These bounds concern the specified finite test, with no prediction for observed data.
