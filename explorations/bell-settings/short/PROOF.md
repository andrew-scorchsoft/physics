# The information cost of near-maximal Bell evidence

D50 · 27 December 2026 · AI-assisted mathematical working note. No specialist review.

**Answer.** Both settings need superlinear Shannon entropy. Even an arbitrarily large fixed number of bits per pair on just one side prevents the evidence rate from tending to one.

## 1. Scope and finite statement

One run uses $n$ Bell pairs, equivalently $|\Phi_d\rangle=d^{-1/2}\sum_{j=1}^d|jj\rangle$, $d=2^n$. Alice and Bob each make an arbitrary finite local POVM on their own system, with no communication. They may measure all their halves together. The pair of questions $(X,Y)$ has any finite joint law $\mu$, independent of the state and the devices. We keep all trials. All logs are base two. For answer law $p$ let

$$
 E=\min_{q\text{ local}}\sum_{xy}\mu(x,y)D(p_{xy}\Vert q_{xy}).
$$

A local model shares randomness independent of the settings and uses only the local setting to respond. We use the same statistical strength as [D45](../BOUNDS.md). The two settings themselves may be strongly correlated. The theorem concerns measurements directly on the Bell pairs. It leaves open protocols that change the state through operations and communication before the questions arrive.

For either $X$ or $Y$ as starting side, use $m$ for its number of positive-probability settings and $H$ for its Shannon entropy. For every even integer $t\ge2$ we show

$$
 E\le 1+\frac{\log m}{t}+(t+1)(n-E).                 \tag{1}
$$

With $J=\lfloor-\log\mu_X(X)\rfloor$ on the starting side (swap sides if necessary), we also show

$$
 E\le 1+\frac{H+1}{t}+(t+1)(n-E)+H(J),\qquad
 H(J)\le \log(e(H+1)).                              \tag{2}
$$

Thus if $H\le Cn$, taking **any fixed even** $t>C$ gives
$\limsup E/n\le 1-(1-C/t)/(t+2)<1$. This works along any subsequence. Consequently $E=n-o(n)$ forces both marginal entropies divided by $n$ to tend to infinity. For $n-E=O(\log n)$ the lower bound is $H=\Omega(n^2/\log n)$ on **each** side. Indeed if $H<n^2$ then $H(J)=O(\log n)$, and taking $t$ even just below $n/[4(n-E+1)]$ gives $H+1\ge tn/2$ for large $n$.

The proof uses an auxiliary walk on settings **and outcomes**. It is a mathematical distribution built from single-edge probabilities. It makes no assumption about a joint law of incompatible quantum measurements. A spectral estimate finds a useful reweighting of the walk. We charge the full relative entropy of that reweighting, including any selection of rare paths.

## 2. Rank-one measurements and a score

Split each nonzero effect into rank-one effects, retaining the extra outcome. Coarse graining a local model is local, so data processing can only decrease $E$ when we forget the extra outcome. It suffices to prove the upper bound on $(t+2)E$ after refinement. Write a vertex $u=(x,a)$ for a question and answer on one side, $v=(y,b)$ for the other. Associate unit vectors $f_u$ and weights $r_x(a)>0$ so the effects are $d r_x(a)|f_u\rangle\langle f_u|$ on Alice's side, using the complex conjugate of this expression for Bob's effects. Then

$$
 \sum_a r_x(a)|f_{x,a}\rangle\langle f_{x,a}|=I/d,\qquad
 p_{xy}(a,b)=d r_x(a)r_y(b)|\langle f_u,f_v\rangle|^2.
$$

In particular $r_x$ and $r_y$ are the marginals. Write $s(u,v)=|\langle f_u,f_v\rangle|$, also for vertices on the same side. The product of marginals is local. Hence

$$
 E\le M:=\mathbb E_{\mu p}\log(d s^2)\le n.
$$

Consider any nonnegative finite score $F(x,y,a,b)$ with $\mathbb E_{\mu q} F\le1$ for every local $q$. There is such a score with $\mathbb E_{\mu p}\log F=E$. Take $F=p/q_*$ on the target support and zero elsewhere, for a minimising local $q_*$. Compactness and a full-support local competitor give existence and a finite minimum. The right derivative of the objective at $q_*$ towards any other local $q$ is $(1-\mathbb E_{\mu q} F)/\ln 2\ge0$.

## 3. A tilted path with a controlled information cost

Start at $U_0=(Z,C)$ on Alice's side, with law $\mu_X(z)r_z(c)$. Under the reference law $R$ alternate sides for $t$ steps. At vertex $u=(x,a)$ draw the next question $y$ from $\mu(y|x)$ and answer $b$ with probability $d r_y(b)s(u,v)^2$. Use the reverse conditional rule on the return steps. The edge law is always $\mu p$ in Alice–Bob order. Write $F_i$ for the score on step $i$ (from $U_i$ to $U_{i+1}$), restoring that order. Put $b_t=2+2/t$ and define

$$
 L=\mathbb E_R\left[s(U_0,U_t)\prod_{i=0}^{t-1} F_i^{1/(t b_t)}\right].
$$

Then
$$
 L\ge \left(\mathbb E_{\mu p}[s F^{1/(t b_t)}]\right)^t.       \tag{3}
$$

Use the two spaces of functions on vertices with respective measures $\mu_X(x)r_x(a)$ and $\mu_Y(y)r_y(b)$. Define the operator from Bob to Alice by

$$
 (K h)(u)=\sum_v \mu(y|x)d r_y(b)\langle f_u,f_v\rangle
                 s(u,v) F(u,v)^{1/(t b_t)} h(v).
$$

Its adjoint uses the opposite conditional and conjugate overlaps, by Bayes' rule. Inner products are linear in the second argument. For an orthonormal basis $e_j$ of the physical space put $h_j(u)=\sqrt d\langle f_u,e_j\rangle$ on Alice's vertices, and $g_j(v)$ similarly on Bob's. Both families are orthonormal by the frame identities. Then

$$
 d^{-1}\sum_j\langle h_j,K g_j\rangle
 =\mathbb E_{\mu p}[s F^{1/(t b_t)}].
$$

Indeed summing the end factors contributes $\langle f_v,f_u\rangle$ after division by $d$. By Cauchy–Schwarz the square of this average is at most $d^{-1}\sum_j\langle h_j,KK^* h_j\rangle$. Raise to $t/2$ and use Jensen on the averaged spectral measure of $KK^*$ to bound the result by

$$
 d^{-1}\sum_j\langle h_j,(KK^*)^{t/2} h_j\rangle.
$$

Expand over paths **starting on Alice's side**. Sum the end factors over $j$ before taking absolute values. Each transition in absolute value is exactly the reference transition times the score factor, and the end factors contribute $s(U_0,U_t)$. This proves (3).

For $L>0$ let $P$ be $R$ reweighted by the integrand defining $L$, divided by $L$. Write $D_0=D(P\Vert R)$ and $k=\mathbb E_P[-\log s(U_0,U_t)^2]$. No null overlaps occur at the endpoints under $P$. The definition gives

$$
 \frac1t\sum_i\mathbb E_P\log F_i
   = b_t\left(\log L+D_0+k/2\right).                     \tag{4}
$$

## 4. From a reweighted path to a legal local model

All information quantities below use $P$. All conditional divergences are averaged over their conditioning variables under $P$. At a fixed edge write $(X,A)=U_i$, $(Y,B)=U_{i+1}$ **in walk order**. Reverse the game and its input law on odd steps. Let $W=(Z,C)=U_0$.

The two players try to select the same initial question $Z$. Use $p_z=P(z|X)$ and $q_z=P(z|Y)$, each available locally. With shared independent unit exponentials $R_z$ choose the minima of $R_z/p_z$ and $R_z/q_z$, treating division by zero as infinity. For positive $p_z q_z$, the joint mass of agreeing at $z$ is

$$
 m_z=\left(\sum_w\max(p_w/p_z,q_w/q_z)\right)^{-1}
 \ge \frac{p_zq_z}{p_z+q_z}.
$$

This follows by integrating over $R_z$ as in [the independent special case](FLAT.md). Use a separate shared table of independent $c_z\sim r_z$. Each player uses the selected entry and answers privately from $P(A|X,z,c_z)$ or $P(B|Y,z,c_z)$. Fill in arbitrary answers on null conditionals. Even on disagreement both players return an answer.

The local law with the original question distribution therefore dominates the sum over $z,c$ of

$$
 \mu(x,y)m_z r_z(c)P(a|x,z,c)P(b|y,z,c).
$$

For $l_z=P(z|x,y)$ the expected log cost of replacing the common choice is bounded by

$$
 \sum_z l_z\log(l_z/m_z)\le D(l\Vert p)+D(l\Vert q)+1.
$$

Indeed the remaining term is at most $\sum_{l_z>0} l_z\log[(p_z+q_z)/l_z]\le1$. All terms with positive $l_z$ have positive $p_z,q_z$.

Using Jensen on the ratio of the displayed subprobability times $F_i$ to the target joint law of $(X,Y,Z,C,A,B)$ now gives

$$
 \mathbb E_P\log F_i\le 1+I(Z;X|Y)+I(Z;Y|X)+D(P_{XY}\Vert\mu)+G
 + I(A;Y|XW)+I(B;AX|YW),                              \tag{5}
$$

where $G=D(P_{C|ZXY}\Vert r_Z)$. The score expectation of the subprobability is at most one by locality and nonnegativity. The last two terms come from factoring the target answers in order $A,B$. In particular the private responses do **not** know both settings.

We claim the last four terms on the right of (5), starting at $D(P_{XY}\Vert\mu)$, sum to at most $2D_0+k$. First,

$$
 D(P_{XY}\Vert\mu)+G+I(A;Y|XW)+I(B;AXW|Y)\le D_0+n.    \tag{6}
$$

To see this, project $R$ to the edge and $W$, and replace only its final answer kernel by $r_Y$. Its factorisation after replacement is
$\mu(X,Y)R(Z|X)r_Z(C)R(A|XW)r_Y(B)$.
Indeed the reference setting walk ignores past answers and the next question only uses $X$. This covers $i=0$ with repeated variables interpreted as deterministic. The original last kernel is $d r_Y(B)s(U_i,U_{i+1})^2\le d r_Y(B)$, so the divergence from the projected $P$ to the replacement is at most $D_0+n$. The chain rule in the order $X,Y,Z,C,A,B$ gives (6), dropping nonnegative terms.

Second,

$$
 I(B;W|Y)\ge n-k-D_0.                                 \tag{7}
$$

Under $R$, $C$ has law $r_Z$ given $Z,Y$, and $U_t$ depends on the earlier path only through $(Y,B)$ once this vertex is fixed. Projecting to $Z,Y,C,B,U_t$ and applying the chain rule in that order therefore gives

$$
 D(P_{C|ZY}\Vert r_Z)+I(C;U_t|ZYB)\le D_0.
$$

On the other hand
$$
 D(P_{C|ZY}\Vert r_Z)+I(C;B,U_t|ZY)
 =D(P_{C|ZYBU_t}\Vert r_Z)\ge n-k.
$$

For the last inequality compare to the probability law $d r_Z(c)s((Z,c),U_t)^2$ in $c$, normalised by the frame identity even when the two settings are on the same side. Subtract to get $I(C;B|ZY)\ge n-k-D_0$, which implies (7). The same argument works when $U_t=(Y,B)$.

Subtract (7) from (6), using $I(B;AXW|Y)-I(B;W|Y)=I(B;AX|YW)$. This proves the claim.

Finally write $X_i$ for the question component of $U_i$. The chain rule against the reference setting walk gives $\sum_{i=0}^{t-1}I(Z;X_{i+1}|X_i)\le D_0$. Subtracting forward from reverse conditional informations telescopes to $H_P(Z)-I_P(Z;X_t)\le\log m$. Averaging (5) gives

$$
 \frac1t\sum_i\mathbb E_P\log F_i
 \le 1+\frac{\log m}{t}+b_t D_0+k.                    \tag{8}
$$

## 5. Cancellation and the Shannon bound

Compare (4) and (8). Since $b_t/2\ge1$, the cost of the changed path law cancels and the endpoint term can only help. With (3) this gives the score inequality

$$
 t b_t \log\mathbb E_{\mu p}[s F^{1/(t b_t)}]
 \le 1+\frac{\log m}{t}.                              \tag{9}
$$

If $L=0$, (3) makes (9) automatic with $\log 0=-\infty$. For the score of §2, Jensen bounds the left side below by $E-(t+1)(n-M)$. Since $M\ge E$, this proves (1).

To allow arbitrarily rare long questions, group the starting settings by $J$ in §1. In class $j$ there are at most $2^{j+1}$ settings. Write $E_j$ for the strength under the conditional input law. A local model can share a class drawn independently with the true class probabilities and use its best conditional local strategy (extended arbitrarily off that class). The mixture dominates the correct component times its weight. Thus $E\le H(J)+\sum_j P(J=j)E_j$. **Here and below class probabilities refer to the original settings.** Inserting (1) directly here would multiply the class cost by $t+2$ after rearrangement. Instead use the stronger intermediate bound

$$
 E_j\le 1+(j+1)/t+(t+1)(n-M_j)
$$

on the refined measurements, where $M_j$ is the conditional average of $\log(d s^2)$. Its average is $M\ge E$. Since $\mathbb E J\le H$, this proves (2). The entropy bound on $J$ follows by comparison with the geometric law of mean $H$ on the nonnegative integers, using $H\log(1+1/H)\le\log e$ for $H>0$. If $H=0$, $J$ is fixed.

Shared classical randomisation of measurements cannot increase the ceiling. The strength is convex in the answer law by joint convexity and mixing the local competitors. The same argument permits independent local ancillas, which already give POVMs on the input systems.

## 6. A bound on rare wins

Suppose a finite game has score $0\le V\le1$, best local success $\omega>0$ and quantum success $w$. Allow probabilistic acceptance. Apply (9) to $F=V/\omega$ on the refined measurements. Since $\mathbb E_{\mu p}[V/s^2]\le d\omega$ by the product local model (ignore zero overlaps), Jensen under the law tilted by $V$ gives $\mathbb E_{\mu p}[s V]\ge w^{3/2}/\sqrt{d\omega}$ for $w>0$. Also $V^{1/(t b_t)}\ge V$. It follows that

$$
 3(t+1)\log(1/w)\ \ge\
 \log(1/\omega)-1-\frac{\log m}{t}-(t+1)\log(d\omega).   \tag{10}
$$

In particular if $m\le 2^{Cn}$ on either side and $\omega\le 2^{-n+o(n)}$, then $w$ is exponentially small for fixed even $t>C$. This stronger conclusion needs a support bound. A small Shannon entropy allows rare blocks with very many settings.

## What remains open

How cheaply can one approach the ceiling with growing question budgets? The bound gives a necessary cost. It supplies no construction matching it. Can the sharp dependence on the evidence deficit be attained by a positive game, and does the obstruction extend to general pure input states with highly unequal Schmidt coefficients?
