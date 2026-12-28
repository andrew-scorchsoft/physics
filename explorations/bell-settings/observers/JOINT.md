# Blocks of a vanishing fraction of the pairs lose all evidence

D120 · 27 December 2026. AI-assisted, no specialist review. Status: PROVED below, with a complete written proof, checked by one independent referee. See [Status](#status). Constants are absolute and not evaluated.

## Setting

As in [SPIN.md](../counts/SPIN.md). There are $n$ Bell pairs. On question $a$ (a unit vector) Alice reports $Y_a=J_a+sZ$, where $J_a$ is the sharp count on all her qubits and $Z\sim N(0,1)$. Bob answers $b$ from a finite set. $K$ is the infimum over local models (one shared variable, independent of the questions) of the expected relative entropy in bits, for any question law.

**What Bob may do.** For each question $y$ he may pick a partition of his $n$ qubits into blocks of at most $k$ qubits, at random if he wishes, in which case the choice counts as part of $b$. Given the partition he uses any measurement $\{F_b\}$ whose effects are PPT across it. This means $F_b^{T_S}\ge0$ for every union $S$ of blocks. The class contains

- independent joint measurements on the blocks,
- adaptive LOCC between blocks, with any number of rounds,
- all separable measurements.

Ancillas are allowed within a block. Entanglement supplied between blocks is not.

## Results

**Theorem.** There are absolute constants $C,c>0$ such that for all $n\ge2$, $1\le k\le n$, $0<s\le n^{1/4}$, and all question lists and question laws,
$$
 K\ \le\ C\,\frac{\sqrt n}{s^2}\Big[e^{-c\,n/k}+n^{-1/6}\ln^2 n\Big].
$$
For $s>n^{1/4}$, $K$ is at most the same bound evaluated at $s=n^{1/4}$.

The second sentence holds because extra independent noise is local processing by Alice, so $K$ does not increase with $s$.

**Consequences.**

1. At $s=c_0n^{1/4}$ with $c_0$ fixed, $K\to0$ whenever $k=o(n)$, uniformly over Bob's measurements, the partitions and the questions.
2. At $s=c_0n^{1/4}$, if $K\ge\delta$ persists as $n\to\infty$, then for $n\ge n_1(\delta,c_0)$ the largest block has $k\ge c'n/\ln(C'/(\delta\min(c_0^2,1)))$. A persistent violation needs a joint measurement on a fixed fraction of the pairs. The fraction needed falls at most logarithmically in $1/\delta$.
3. If $k\le c''n/\ln n$ then $K\le C\,n^{1/3}\ln^2n/s^2$ for $s\le n^{1/4}$. So such blocks lose everything once $s/(n^{1/6}\ln n)\to\infty$, well below $n^{1/4}$.
4. Since $e^{-cn/k}\le C\sqrt{k/n}$, the conjectured form follows with an extra term: $K\le C(\sqrt k+n^{1/3}\ln^2n)/s^2$ for $s\le n^{1/4}$.

**The noise is essential.** The formula holds for every $s\le n^{1/4}$, but it says something about small blocks only when $s$ is large enough. The main argument needs $x\le1$ (defined under Reductions), which forces $s^2\ge n^{1/3}$, that is $s\ge n^{1/6}$. Below that scale the bound grows with $n$. Some condition of this kind cannot be avoided. [JOINT-NUMBERS.md](JOINT-NUMBERS.md), section 5, gives a one-way LOCC strategy with blocks of **two** qubits, for every odd $n$. Alice reports the parity of her count. Bob makes Bell measurements on $(n-1)/2$ pairs and measures the last qubit in a basis set by their results. CHSH is exactly $2\sqrt2$ at $s=0$ and stays above 2 for $s$ below about $0.344$, whatever $n$ is. So "blocks of size $o(n)$ lose all evidence" is false for a nearly perfect counter. This example does not show that $n^{1/6}$ or $n^{1/4}$ is the true scale for small blocks. The range from $0.344$ to about $n^{1/6}$ is open.

**Side bound (any Bob, any $s>0$).** $K\le\frac12\log_2\!\big(1+2\sqrt{3n}/s^2\big)+0.21$. See step 7.

The proof does not use the Wasserstein theorem that [BLOCKS.md](../counts/BLOCKS.md) relies on.

**What the theorem does not say.** It is about this one coarse counter on Alice's side. It does not say that the state or the devices become classical. It gives no circuit depth bound.

## Idea

Bob's effects stay positive if we reverse all the spins ($J\to-J$) in any set of blocks. So a simulator that computes Bob's conditional answers may reverse blocks of Alice's virtual state, and may choose which ones after a gentle look at the block directions. It picks signs so that the reversed block spins nearly cancel. In the reversed picture Alice's total $J$ becomes a difference $D=J^+-J^-$ of two nearly opposite large spins. Its components commute up to $J^++J^-$, which is now small. So all of them can be read at once, with small error. The reading is a three-vector $T$. Its law can be made the same for all of Bob's questions, so it can be shared in advance.

The signs are found among $2^M$ choices for $M\approx n/k$ blocks. That is why the leftover is exponentially small in $n/k$.

## Conventions

- $C,c$ denote positive absolute constants that may change from line to line. Numbered constants stay fixed.
- For subprobability laws $H^2(P,Q)=\int(\sqrt P-\sqrt Q)^2$, with no factor $\frac12$. It is jointly convex and does not increase under processing. It is at most the sum of the two masses. Its root satisfies the triangle inequality.
- Shifting $N(0,s^2)$ by $\delta$ gives $H^2=2(1-e^{-\delta^2/8s^2})\le\delta^2/(4s^2)$. So if $X,X'$ are coupled jointly with the same $b$, then $H^2(\mathcal L(X+sZ,b),\mathcal L(X'+sZ,b))\le\mathbb E\min\{2,(X-X')^2/(4s^2)\}$.
- $E_b$ is the transpose of $F_b$, acting on Alice's qubits. Then $\Pr(m,b)=2^{-n}\operatorname{tr}(\Pi^a_mE_b)$ with $\sum_bE_b=I$ and each $E_b$ PPT.
- Fix one $a$, one $y$ and one partition until step 6. All estimates are uniform in these.

**Reductions.** SPIN gives $K\le C\sqrt n/s^2$ for every Bob. This proves the theorem when $n\le n_0$ or $k\ge n/C$, with any fixed $n_0$ and $C$. So we take $n$ large and $n/k$ large. Put
$$
 \varepsilon=e^{-c\,n/k}+n^{-1/6}\ln n .
$$
Steps 1 to 6 assume $x:=(\sqrt n/s^2)\,\varepsilon\le1$ and $s^2\le\sqrt n$. So $n^{1/3}\le s^2\le n^{1/2}$. Step 7 removes the assumption $x\le1$.

## Step 0. Merging and spin sectors

Let $h=\max(k,\lceil n/(A\ln n)\rceil)$ with $A$ a large constant fixed in step 5. Merge blocks greedily until each group has at least $h$ qubits, and add any remainder to the last group. This gives groups $i=1,\dots,M$ of sizes $n_i\in[h,3h]$, so $n/(3h)\le M\le n/h$. Hence $M\le A\ln n$, and $M$ is at least any constant we need. The effects are still PPT across unions of groups.

Group $i$ has space $\bigoplus_jV_j\otimes\mathbb C^{\rm mult}$. Record the total spins $\vec\jmath=(j_1,\dots,j_M)$, which commute with everything Alice measures. Then trace out the multiplicity spaces. Both are local operations with local operators, so they preserve the PPT property. Given $\vec\jmath$ we have positive $E_b$ on $\bigotimes_iV_{j_i}$, PPT across the groups, with $\sum_bE_b=I$ after normalisation, and
$$
 \Pr(\cdot,b\mid\vec\jmath)=d^{-1}\operatorname{tr}(\,\cdot\,E_b),\qquad d=\prod_i(2j_i+1).
$$
The $j_i$ are independent, and $j_i$ has the law of the total spin of $n_i$ maximally mixed qubits. For that law with $\nu$ qubits:

- (J1) $\Pr(j=l)=\frac{(2l+1)^2}{\nu/2+l+1}\binom{\nu}{\nu/2-l}2^{-\nu}\le2(2l+1)^2\nu^{-3/2}$, because the central binomial term is at most $2^\nu/\sqrt\nu$.
- (J2) $\mathbb Ej(j+1)=3\nu/4$. Given $j$, the count along an axis is uniform on its $2j+1$ levels and has size at least $j/2$ with probability at least $1/3$. Hoeffding then gives $\Pr(j\ge t)\le6e^{-t^2/(2\nu)}$, so $\mathbb Ee^{j^2/(4\nu)}\le7$.

## Step 1. A gentle look at each direction

Let $0<\lambda\le1$, chosen in step 5. On $V_j$ and for a unit vector $u$ put
$$
 M_u=c_{j}\,e^{\lambda u\cdot J/2},\qquad c_j^2=(2j+1)/\operatorname{tr}e^{\lambda J_z}.
$$
With $du$ the uniform probability on the sphere, $\int M_u^2du=I$ by Schur's lemma. Also $\operatorname{tr}M_u^2=2j+1$.

Define a new joint law of $(\vec u,\vec m',b)$, with density $d^{-1}\operatorname{tr}\big(E_b\,M_{\vec u}\Pi^a_{\vec m'}M_{\vec u}\big)$, where $M_{\vec u}=\bigotimes_iM_{u_i}$ and $\Pi^a_{\vec m'}=\bigotimes_i\Pi^{a}_{m_i'}$. By covariance $\int M_u\Pi^a_{m'}M_udu$ commutes with $a\cdot J$, so it equals $\sum_mK(m'|m)\Pi^a_m$. Here $K$ is stochastic, and doubly stochastic by taking traces. So $(\vec m',b)$ arises from the true $(\vec m,b)$ by passing each $m_i$ through its own kernel $K$. This couples $X_0=\sum m_i$, the true sharp count, to $X_1=\sum m'_i$ with the same $b$.

**Cost.** Ignoring $b$, the $m_i$ are independent and uniform on levels, so $m_i'-m_i$ are independent. They have mean zero by symmetry. The question $a$ stays fixed. By rotation invariance the integral over $u$ at fixed $a$ may be replaced by an average over $a$ at fixed $u=\hat z$, since $\|[a\cdot J,M_u]\|_2$ depends only on the angle between $a$ and $u$. So for every single $a$,
$$
 \mathbb E(m'-m)^2=\frac{1}{3(2j+1)}\sum_{c}\|[J_c,M_z]\|_2^2
 =\frac{1}{3(2j+1)}\sum_m(M_{m+1}-M_m)^2(j-m)(j+m+1),
$$
where $M_m$ are the eigenvalues of $M_z$. Put $\nu=j-m$. The right side equals $\frac13(e^{\lambda/2}-1)^2\,\mathbb E[\nu(2j+1-\nu)]$ under the truncated geometric law $p_\nu\propto e^{-\lambda\nu}$, $0\le\nu\le2j$. Here $\nu(2j+1-\nu)\le2j\nu$, and $\mathbb E\nu\le1/(e^\lambda-1)$ since truncation lowers the mean. Thus
$$
 \mathbb E(m'-m)^2\le\tfrac{2j}{3}\tanh(\lambda/4)\le\lambda j/6 .
$$
Adding the noise, $H_1^2:=H^2(\mathcal L(X_0+sZ,b),\mathcal L(X_1+sZ,b))\le\lambda\,\mathbb E\sum_ij_i/(24s^2)\le C\lambda\sqrt{nM}/s^2$. The last step is Cauchy–Schwarz with (J2).

## Step 2. Reversing groups

Under the new law $\vec\jmath,\vec u$ are independent, with each $u_i$ uniform, because $\sum_bE_b=I$ and $\operatorname{tr}M_{\vec u}^2=d$. We call $(\vec\jmath,\vec u)$ the **labels** and now fix them. Let
$$
 \rho_v=\frac{e^{\lambda v\cdot J}}{\operatorname{tr}e^{\lambda v\cdot J}},\qquad \mu_i=\operatorname{tr}(\rho_{u_i}\,u_i\cdot J)\in[0,j_i].
$$
Let $\eta\in\{\pm1\}^M$ minimise $|\sum_i\eta_i\mu_iu_i|$, with ties broken by taking the lexicographically first. This tie-break always acts, since $\eta$ and $-\eta$ give the same length. The rule depends only on inner products, so it is unchanged if all $u_i$ are rotated together. Put
$$
 v_i=\eta_iu_i,\quad \vec\kappa=\sum_i\mu_iv_i,\quad\kappa=|\vec\kappa|,\quad V=\sum_i\mu_iu_i,\quad S=\{i:\eta_i=-1\}.
$$
Let $\Theta$ be time reversal on operators on $V_j$. It is transposition followed by a unitary conjugation, with $\Theta(J_c)=-J_c$. It is linear, trace preserving and reverses products. Let $\Theta_S$ act on the factors in $S$. Three facts:

- $\Theta_S(E_b)\ge0$, by the PPT property.
- $\operatorname{tr}XY=\operatorname{tr}\Theta_S(X)\Theta_S(Y)$.
- $\Theta_S(AXA)=\Theta_S(A)\Theta_S(X)\Theta_S(A)$ for a product operator $A$.

Also $\Theta_S(M_{\vec u})=M_{\vec v}$, and $\Theta_S$ maps the spectral projections of $\sum_ia\cdot J^i$ to those of $\sum_i\eta_ia\cdot J^i$. So, given the labels, $(X_1,b)$ has the law of the sharp observable $D_a$ in the positive operators $\omega_b$:
$$
 \Pr(X_1\in\cdot,\,b)=\operatorname{tr}\big(\omega_b\mathbf 1(D_a\in\cdot)\big),\quad
 D=J^+-J^-,\ \ J^+=\sum_{i\notin S}J^i,\ \ J^-=\sum_{i\in S}J^i,
$$
$$
 \omega_b=d^{-1}M_{\vec v}\Theta_S(E_b)M_{\vec v}\ge0,\qquad \omega:=\sum_b\omega_b=\bigotimes_i\rho_{v_i}.
$$
From here $J:=J^++J^-$ is the total spin in this *reversed* picture. The state $\omega_{\rm old}=\bigotimes_i\rho_{u_i}$ is the corresponding marginal in the *old* picture. Both pictures give the same law to the total spins $j_\pm$ of $J^\pm$, since $(J^\pm)^2$ is unchanged by $\Theta_S$. Write
$$
 N=j_++j_-+1,\qquad q=j_+-j_-.
$$
If $S$ is empty then $j_-=0$, and if $S$ contains every group then $j_+=0$.
$D_a$, $J$ and the spins $j_\pm$ are compatible: $j_\pm$ commute with $D$ and $J$. We may replace each $\omega_b$ by its pinching to the $j_\pm$ sectors without changing any quantity used below. So $N,q$ count as further labels.

**Moments.** Let $\delta=J-\vec\kappa$, and for a vector $\psi$ put $m_2(\psi)^2=\sum_c\|\delta_c\psi\|^2$ and $m_4(\psi)^2=\sum_{c,d}\|\delta_c\delta_d\psi\|^2$. Write $\mathbb E_\omega$ for the sum over eigenvectors of $\omega$ with their weights. Let $W=1+\lambda^{-1}\sum_ij_i$. Then
$$
 \mathbb E_\omega m_2^2\le3W,\qquad \mathbb E_\omega m_4^2\le59W^2. \tag{1}
$$
*Proof.* $\delta=\sum_iX^i$ with $X^i=J^i-\mu_iv_i$ centred and independent (tensor product state). Let $\nu=j-v\cdot J$, which is truncated geometric in $\rho_v$, so $\bar\nu:=\mathbb E\nu\le1/\lambda$ and $\mathbb E\nu^2\le2/\lambda^2$. Also $\mu=j-\bar\nu\ge0$. For one spin,
$$
 X\!\cdot\!X=j(j+1)-2\mu\,v\!\cdot\!J+\mu^2=\bar\nu^2+j+2\mu\nu ,
$$
with mean $j(j+1)-\mu^2\le j+2j\bar\nu\le3j/\lambda$. This gives the first bound. For the second, expand $\sum_{cd}\mathbb E\,\delta_d\delta_c\delta_c\delta_d$. Only terms with all indices equal or in two pairs survive. The three pairings give at most $3(\sum_i\mathbb E|X^i|^2)^2$ by Cauchy–Schwarz. For equal indices, $ABA=\frac12(A^2B+BA^2)-\frac12[A,[A,B]]$ and $\sum_d[J_d,[J_d,v\cdot J]]=2v\cdot J$ give
$$
 \sum_{cd}\mathbb E X_dX_cX_cX_d=\mathbb E(X\!\cdot\!X)^2+2\mu^2 .
$$
Since $\bar\nu^2\le j/\lambda$, this is at most $3(j^2/\lambda^2+j^2+8j^2/\lambda^2)+2j^2\le32j^2/\lambda^2$. Sum, using $\sum j_i^2\le(\sum j_i)^2$. $\square$

The same bounds hold in $\omega_{\rm old}$ for $\delta^V=J^{\rm old}-V$ and for $\delta'=D^{\rm old}-\vec\kappa$, where $J^{\rm old}=\sum_iJ^i$ and $D^{\rm old}=\sum_i\eta_iJ^i$ act on $\omega_{\rm old}$. The proof only used independence, centring and $\eta_i^2=1$.

## Step 3. Two spins as a charged rotor

**Lemma 1.** Fix $j_+,j_-$. There is a Hilbert space $\mathcal K_q$ carrying an SU(2) representation $\bigoplus_{l\ge|q|}V_l$ (each once, $l-q$ integer), with generators $J$, and commuting self-adjoint $n=(n_1,n_2,n_3)$ forming a vector operator with $n\cdot n=1$ and $J\cdot n=n\cdot J=q$. There is an equivariant isometry $\Upsilon:V_{j_+}\otimes V_{j_-}\to\mathcal K_q$ with $\Upsilon D_a=A_a\Upsilon$, where, with $P_l$ the projection on $V_l$ and $n_a=a\cdot n$,
$$
 A_a=N\sum_lP_ln_aP_l+\sum_l\sqrt{(N^2-l^2)_+}\,\big(P_{l-1}n_aP_l+P_ln_aP_{l-1}\big).
$$

*Proof.* Let $\mathcal K_q$ be the functions in $L^2(SU(2))$ of weight $\pm q$ under right rotations about $z$. Let $J$ generate left translations and let $n(g)=R_g\hat z$ act by multiplication. Peter–Weyl gives the decomposition. $J\cdot n$ is the right generator about $z$ up to sign, so the sign of the weight can be chosen to make it $q$. Since $\sum_c[J_c,n_c]=0$ the order does not matter.

On $V_{j_+}\otimes V_{j_-}$ the spins $l=|q|,\dots,N-1$ occur once each. By Wigner–Eckart a vector operator $T$ on a multiplicity-free space is fixed by scalars. Its diagonal part is $P_lTP_l=J(J\cdot T)/(l(l+1))$, zero at $l=0$. Its part between $l-1$ and $l$ is a number times a standard operator. Let $\alpha_l\ge0$ be defined by $\sum_cP_lT_cP_{l-1}T_cP_l=\alpha_lP_l$. Taking traces, $\sum_cP_{l}T_cP_{l+1}T_cP_{l}=\alpha_{l+1}\frac{2l+3}{2l+1}P_{l}$. So
$$
 \alpha_l+\tfrac{2l+3}{2l+1}\alpha_{l+1}=T\!\cdot\!T\,|_{l}-\frac{(J\cdot T)^2}{l(l+1)},\qquad\alpha_{|q|}=0,
$$
which fixes all $\alpha_l$ recursively. For $n$ the right side is $1-q^2/(l(l+1))$. For $D$ we have $J\cdot D=(J^+)^2-(J^-)^2=qN$ and $D\cdot D=2(J^+)^2+2(J^-)^2-J^2=N^2+q^2-1-l(l+1)$. Direct substitution, using $l^3+(l+1)^3=(2l+1)(l^2+l+1)$, shows the solutions are
$$
 \alpha_l^{n}=\frac{l^2-q^2}{l(2l+1)},\qquad\alpha_l^{D}=(N^2-l^2)\,\alpha_l^{n}.
$$
The diagonal parts satisfy $P_lDP_l=N\,P_lnP_l$. So the two operators agree up to the stated factors and phases between neighbouring $l$. These phases are absorbed, one $l$ at a time, in the choice of $\Upsilon$ on $V_l$. The coefficient between $N-1$ and $N$ vanishes, so the range of $\Upsilon$ is invariant under $A_a$. $\square$

(For a sector label with multiplicity, use $\Upsilon\otimes1$.)

**The joint reading.** Let $n$ also denote the outcome of measuring the commuting triple $n$ after $\Upsilon$. This is one measurement, with no reference to $a$. For $\kappa\le N/2$ put
$$
 c(t)=N-\sqrt{(N^2-t^2)_+},\qquad T_{\rm lin}=Nn-c(\kappa)\,n_\perp,\quad n_\perp=n-(\hat\kappa\cdot n)\hat\kappa .
$$
If $\kappa=0$ then $c(\kappa)=0$ and $\hat\kappa$ may be any unit vector. This is linear in $n$ with coefficients fixed by the labels.

**Lemma 2.** Let $\kappa\le N/2$. For every unit vector $\varphi\in\mathcal K_q$ (in the domain of $J^2$), $R_a:=A_a-a\cdot T_{\rm lin}$ obeys
$$
 \|R_a\varphi\|\le\frac{10}{N}\big[m_4+\kappa m_2+m_2+\kappa+1\big],
$$
with $m_2,m_4$ evaluated at $\varphi$.

*Proof.* Let $O_a=\sum_l(P_{l-1}n_aP_l+P_ln_aP_{l-1})$ and $G_a=\sum_lP_ln_aP_l=qJ_aJ^{-2}$ (zero at $l=0$). Since $\sqrt{(N^2-l^2)_+}=N-c(l)$,
$$
 R_a=c(\kappa)\big[G_a-(a\cdot\hat\kappa)(\hat\kappa\cdot n)\big]+\sum_l(c(\kappa)-c(l))(P_{l-1}n_aP_l+P_ln_aP_{l-1}).
$$

*(i) The second sum.* For $\kappa\le N/2$ and every $t\ge0$ we have $|c(t)-c(\kappa)|\le\frac{4}{3N}|t^2-\kappa^2|$. For $t\le N$ this is $|t^2-\kappa^2|$ over a sum of roots at least $\frac{\sqrt3}2N$. For $t>N$ the left side is at most $N$ and $t^2-\kappa^2\ge\frac34N^2$. As $\|n_a\|\le1$, the lowering and raising parts contribute at most $\frac4{3N}(\|(\hat l^2-\kappa^2)\varphi\|+\|((\hat l+1)^2-\kappa^2)\varphi\|)$, where $J^2=\hat l(\hat l+1)$. Both squares differ from $J^2$ by at most $\hat l+1$, and $\|(\hat l+1)\varphi\|\le1+\kappa+m_2$. Further $J^2-\kappa^2=\delta\cdot\delta+2\vec\kappa\cdot\delta$, so $\|(J^2-\kappa^2)\varphi\|\le\sqrt3m_4+2\kappa m_2$. In total $\frac{8}{3N}[\sqrt3m_4+2\kappa m_2+\kappa+m_2+1]$.

*(ii) The first term.* Here $c(\kappa)\le\kappa^2/N$. From $n\cdot J=q$ we get $\vec\kappa\cdot n=q-n\cdot\delta$. Hence, on $l>0$,
$$
 \kappa^2\big[G_a-(a\cdot\hat\kappa)(\hat\kappa\cdot n)\big]
 =qJ_aJ^{-2}(\kappa^2-J^2)+q\,\delta_a+(a\cdot\vec\kappa)\,n\cdot\delta .
$$
On $l=0$ we have $q=0$ and the first two terms are zero. Now $\|qJ_aJ^{-2}\|\le1$ because $|q|\le l$. Also $q\,\delta_a\varphi=(\vec\kappa\cdot n)\delta_a\varphi+(n\cdot\delta)\delta_a\varphi$ has norm at most $\kappa m_2+m_4$, and the last term has norm at most $\kappa m_2$. (For commuting multiplication operators with $|n|=1$, $\|\sum_cn_c\psi_c\|^2\le\sum_c\|\psi_c\|^2$.) The total is $\frac1N[(\sqrt3+1)m_4+4\kappa m_2]$. Add (i). $\square$

**Kicks.** Let $\varphi=e^{i\tau a\cdot T_{\rm lin}}\psi$. Here $a\cdot T_{\rm lin}=t\cdot n$ with $|t|\le N$, so $e^{-i\tau t\cdot n}Je^{i\tau t\cdot n}=J-\tau\,t\times n$ exactly. Write $w=-t\times n$, so $|w|\le N$. The entries $[J_c,w_d]$ are, up to a factor of modulus one, $t_cn_d-\delta_{cd}\,t\cdot n$, whose squares sum to $t^2+(t\cdot n)^2\le2N^2$. By Minkowski's inequality,
$$
 m_2(\varphi)\le m_2(\psi)+|\tau|N,\qquad m_4(\varphi)\le m_4(\psi)+2|\tau|Nm_2(\psi)+\sqrt2|\tau|N+\tau^2N^2. \tag{2}
$$

**Lemma 3.** Let $\omega_b\ge0$ with $\sum_b\omega_b=\omega$, let $X,X'$ be bounded and self-adjoint, and let $p,p'$ be the laws of (outcome plus $sZ$, $b$) for $X$ and $X'$. Then
$$
 H^2(p,p')\le\mathbb E_\theta\,\theta^2\sup_{|\tau|\le|\theta|}\operatorname{tr}\big(\omega\,e^{-i\tau X'}(X-X')^2e^{i\tau X'}\big),\qquad\theta\sim N(0,1/(4s^2)).
$$
*Proof.* Let $g^2$ be the $N(0,s^2)$ density. Then $\sqrt{p(y,b)}=\|g(y-X)\omega_b^{1/2}\|_2$, so $(\sqrt p-\sqrt{p'})^2\le\|(g(y-X)-g(y-X'))\omega_b^{1/2}\|_2^2$. Integrate over $y$. By Plancherel this is $\mathbb E_\theta\|(e^{i\theta X}-e^{i\theta X'})\omega_b^{1/2}\|_2^2$, since $|\hat g|^2$ is the density of $N(0,1/(4s^2))$. Then use $e^{i\theta X}-e^{i\theta X'}=i\int_0^\theta e^{i(\theta-\tau)X}(X-X')e^{i\tau X'}d\tau$. For each $b$, Cauchy–Schwarz in $\tau$ bounds the squared norm by $|\theta|\,\big|\int_0^\theta\|(X-X')e^{i\tau X'}\omega_b^{1/2}\|_2^2\,d\tau\big|$. Only then sum over $b$, which gives $\omega$, and take the supremum over $\tau$. So the supremum sits outside the sum. $\square$

**Comparison 2.** Apply Lemma 3 with $X=A_a$ and $X'=a\cdot T_{\rm lin}$ in each sector $(N,q)$. Call a sector and label **bad** if $N<|V|/2$ or $\kappa>|V|/4$. In a good one $\kappa\le N/2$. Use $H^2\le2\,\cdot$ probability on bad ones. On good ones combine Lemma 2, (2), (1) and $1/N^2\le4/|V|^2$. Terms with $\theta^2N^2$ in the numerator lose the $N^{-2}$, and the $\theta^4N^4$ term becomes $\theta^4N^2$. Since $\mathbb E\theta^{2p}=C_ps^{-2p}$, given the labels
$$
 H_2^2\le2\Pr({\rm bad})+C\Big[\frac{W^2+\kappa^2W+\kappa^2}{|V|^2s^2}+\frac{W+\kappa^2}{s^4}+\frac{\mathbb E N^2}{s^6}\Big]. \tag{3}
$$

## Step 4. Fixing the length, and one law for every question

**Length.** On good sectors put
$$
 \varrho=\sqrt{N^2+q^2-\kappa^2},\qquad T=\varrho\,\hat T,\quad\hat T=T_{\rm lin}/|T_{\rm lin}| .
$$
On bad ones put $\hat T=n$ and $\varrho=\sqrt{(N^2+q^2-\kappa^2)_+}$. For $\kappa\le N/2$ we have $|T_{\rm lin}|^2=N^2-\kappa^2+(\vec\kappa\cdot n)^2\ge\frac34N^2$, and also $\varrho^2\ge\frac34N^2$, so
$$
 |T-T_{\rm lin}|=\big|\varrho-|T_{\rm lin}|\big|\le\frac{1}{\sqrt3N}\,|q^2-(\vec\kappa\cdot n)^2| .
$$
Let $f=q-\vec\kappa\cdot n$, a multiplication operator with $f\psi=n\cdot\delta\psi$. Then $\|f\psi\|\le m_2$. Also $f^2\psi=\sum_cn_cf\delta_c\psi$, and $f\delta_c\psi=\delta_c(n\cdot\delta\psi)+[f,J_c]\psi$. The commutator vector has norm at most $\kappa$, and $\delta_cn_d=n_d\delta_c+i\epsilon_{cde}n_e$. So $\|f^2\psi\|\le m_4+m_2+\kappa$. As $q+\vec\kappa\cdot n=f+2\vec\kappa\cdot n$,
$$
 \|(q^2-(\vec\kappa\cdot n)^2)\psi\|\le m_4+2\kappa m_2+m_2+\kappa .
$$
$T$ and $T_{\rm lin}$ are functions of the same reading, so the coupling bound gives a cost $H_3^2$ bounded by the right side of (3).

**Isotropy.** Rotate all $u_i$ together. The label law, $\eta$, $N$, $q$ and $\varrho$ are unchanged and $\vec\kappa$, $n$, $T$ rotate. So, averaged over labels, $\hat T$ is uniform on the sphere and independent of $\varrho$.

**Coupling the length to the original total spin.** In $\omega_{\rm old}$ the operators $(J^+)^2,(J^-)^2$ and $(J^{\rm old})^2=L(L+1)$ commute. So $(N,q,L)$ has a joint law given the labels, whose $(N,q)$ marginal is the one already in use. Averaged over the labels, the state is maximally mixed on all $n$ qubits. **So $L$ has the law of the total spin of $n$ maximally mixed qubits, for every partition.** The set $S$ depends on $\vec u$, but it does not enter $L$. Put $\chi=(D^{\rm old})^2=N^2+q^2-1-L(L+1)$. Then
$$
 \varrho^2-(L+\tfrac12)^2=\chi-\kappa^2+\tfrac34,\qquad \chi-\kappa^2=\delta'\cdot\delta'+2\vec\kappa\cdot\delta' .
$$
By (1) for $\delta'$, $\mathbb E(\chi-\kappa^2+\frac34)^2\le C(W^2+\kappa^2W+1)$. On good sectors $\varrho\ge\frac{\sqrt3}2N$, so $|\varrho-L-\frac12|\le\frac2{\sqrt3N}|\chi-\kappa^2+\frac34|$.

Now draw $L$ from its conditional law given $\varrho$ (labels averaged out), conditionally independent of everything else given $\varrho$, and set $T_0=(L+\frac12)\hat T$. Since $\hat T$ is uniform and independent of $(\varrho,L)$, **$T_0$ is a uniform direction times $L+\frac12$, a law that depends only on $n$.** As $|a\cdot(T-T_0)|\le|\varrho-L-\frac12|$, the cost $H_4^2$ of replacing $a\cdot T$ by $a\cdot T_0$, averaged over labels, is at most the average of the right side of (3).

**The local model $Q$.** Share $T_0$. Alice outputs $a\cdot T_0+sZ$. Bob, knowing $y$, samples $b$ from the conditional law given $T_0$ constructed above. That law never involved $a$. If the partition was random, he first draws it. By the triangle inequality $H^2(P_{ay},Q_{ay})\le4(H_1^2+H_2^2+H_3^2+H_4^2)$ for every $a,y$.

**Two quantities in (3).** First, $L$ is at least the count along $V/|V|$ in $\omega_{\rm old}$, whose mean is $|V|$, and $N\ge L+1$. By Chebyshev and (1),
$$
 \Pr(N<|V|/2)\le\min\{1,12W/|V|^2\}.
$$
Second, $N^2+q^2=2(J^+)^2+2(J^-)^2+1=(J^{\rm old})^2+\chi+1$, so $\mathbb EN^2\le\mathbb EL(L+1)+\kappa^2+3W+1$ given the labels.

## Step 5. The labels

**Lemma 4.** Suppose $\lambda\ge n^{-1/6}$ and $M\ge M_0$, $n\ge n_0$. There are absolute $c_1,c_2,C$ and an event $\mathcal L$ on $\vec\jmath$ with $\Pr(\mathcal L^c)\le Ce^{-c_2M}$, such that on $\mathcal L$

- (a) $\sum j_i^2\le36n$, so $\kappa\le6\sqrt n$ and $W\le C\sqrt{nM}/\lambda$;
- (b) $\mathbb E[\kappa^{10}\mid\vec\jmath]^{1/10}\le C\sqrt n\,e^{-c_1M}$;
- (c) $\Pr(|V|\le r\mid\vec\jmath)\le C(r/\sqrt n)^3$ for all $r>0$, so $\mathbb E[|V|^{-5/2}\mid\vec\jmath]\le Cn^{-5/4}$ and $\mathbb E[|V|^{-2}\mid\vec\jmath]\le C/n$.

**Order of the constants.** Fix $c_0$, then $C_0$ (which sets $\epsilon$ and $\theta_0$), then $c_1,c_2,c_6,M_0$. None of these depends on $A$. Next fix $A$ with $Ac_6/4>1/6$. Then fix $n_0$. Only $n_0$ and the outer constants $C$ may depend on $A$.

*Proof.* *The event.* Call $i$ *normal* if $c_0\sqrt h\le j_i\le C_0\sqrt h$, *large* if $j_i>C_0\sqrt h$, *small* otherwise. $\mathcal L$ requires three things.

- $\sum j_i^2/n_i\le12M$. This gives $\sum j_i^2\le36hM\le36n$. It fails with probability at most $(7e^{-3})^M$ by (J2).
- At least $M/2$ normal indices. By (J1) and (J2), small $c_0$, large $C_0$ and large $h$ make each index fail to be normal with probability at most $1/16$. A union bound over sets of $\lceil M/2\rceil$ failing indices gives at most $2^M16^{-M/2}=2^{-M}$.
- $\sum_{\rm large}j_i^2\le\epsilon^2Mh$, with $\epsilon^2=C'e^{-C_0^2/C'}$ for a suitable absolute $C'$. Let $\beta=\frac1{16}$. By (J2), $\mathbb Ee^{\beta j_i^2\mathbf1({\rm large})/n_i}\le1+Ce^{-C_0^2/C}$. Chernoff gives failure at most $\exp[M(Ce^{-C_0^2/C}-\beta\epsilon^2/3)]\le e^{-cM}$ with $c$ depending on $C_0$.

Fix $c_0$ now and $C_0$ below. Both are absolute. For normal $i$, $\lambda j_i\ge c_0n^{-1/6}\sqrt h\ge2$ for large $n$, since $h\ge n/(A\ln n)$. So $\bar\nu_i\le1/\lambda\le j_i/2$ and $\mu_i\ge j_i/2$.

(a) Greedy signs give $\kappa^2\le\sum\mu_i^2$. For $W$ use Cauchy–Schwarz, and $\lambda\leq 1$.

(b) Choose the signs of the large indices greedily. Their sum $w$ has $|w|\le\epsilon\sqrt{Mh}$. Let $G$ be the set of all other indices. Take $f=\chi_0*\chi_0\ge0$ with $\chi_0\geq0$ a smooth radial bump supported in radius $\frac12$. Then $f$ is supported in the unit ball and $\hat f=\hat\chi_0^2\ge0$ is integrable. With $\eta_i$, $i\in G$, uniform random signs, let
$$
 \Psi=\mathbb E_\eta f\Big(\tfrac1R\big(w+\sum_{G}\eta_i\mu_iu_i\big)\Big)=\frac{R^3}{(2\pi)^3}\int\hat f(R\xi)\cos(\xi\cdot w)\prod_G\cos(\mu_i\xi\cdot u_i)\,d\xi .
$$
If $\Psi>0$ some choice of signs gives length at most $R$, so $\kappa\le R$. Split at $|\xi|=\rho_0=1/(C_0\sqrt h)$.

*Low part.* Here $|\mu_i\xi\cdot u_i|\le1$, and $e^{-t^2}\le\cos t\le e^{-t^2/2}$ for $|t|\le1$. If $R\rho_0$ is below a small constant then $\frac12\hat f(0)\le\hat f(R\xi)\le\hat f(0)$. Use $\cos(\xi\cdot w)\ge1-(\xi\cdot w)^2/2$. With $\Gamma=\sum_G\mu_i^2u_iu_i^T\le MC_0^2h$, the main piece is at least $cR^3\int_{|\xi|\le\rho_0}e^{-MC_0^2h\xi^2}d\xi\ge c_3R^3C_0^{-3}(Mh)^{-3/2}$. If also $\Gamma\ge c_4c_0^2Mh$, the correction is at most $CR^3|w|^2\int|\xi|^2e^{-\xi\cdot\Gamma\xi/2}d\xi\le C_5(c_0)\,\epsilon^2R^3(Mh)^{-3/2}$. As $\epsilon^2C_0^3\to0$ when $C_0\to\infty$, fix $C_0$ so that the correction is at most half the main piece.

*The condition on $\Gamma$.* It suffices to treat the normal indices, at least $M/2$ of them, with $\mu_i\ge c_0\sqrt h/2$. For a unit vector $e$, $\mathbb Ee^{-4(u\cdot e)^2}\le\sqrt\pi/4$. So $\Pr(\sum(u_i\cdot e)^2\le0.1m)\le(e^{0.4}\sqrt\pi/4)^m\le0.67^m$ for $m$ normal indices. A fixed finite net of directions and $(u\cdot e)^2\ge\frac12(u\cdot e')^2-|e-e'|^2$ extend this to all $e$. The condition fails with probability at most $Ce^{-cM}$.

*High part.* For $|\xi|\ge\rho_0$ and normal $i$, $\mathbb E|\cos(\mu_i\xi\cdot u_i)|=\int_0^1|\cos(\mu_i|\xi|t)|dt\le\theta_0<1$, because $\mu_i|\xi|\ge c_0/(2C_0)$, and this integral is continuous, below 1 for positive argument, and tends to $2/\pi$. So the expected modulus of the high part is at most $C\theta_0^{M/2}\int R^3\hat f(R\xi)d\xi\leq C\theta_0^{M/2}$. By Markov it exceeds half the lower bound for the low part with probability at most $C\theta_0^{M/2}(Mh)^{3/2}/R^3$. Choose $R=\sqrt{Mh}\,\theta_0^{M/12}\le\sqrt n\,\theta_0^{M/12}$. The probability is at most $C\theta_0^{M/4}$, and $R\rho_0=\sqrt M\theta_0^{M/12}/C_0$ is small for $M\ge M_0$.

So $\kappa\le\sqrt ne^{-cM}$ except with conditional probability $Ce^{-cM}$, and then $\kappa\le6\sqrt n$ by (a). This gives (b).

(c) $\Pr(|V|\le r)\le\mathbb Ee^{1/2-|V|^2/2r^2}\le Cr^3\int\prod_i|\mathrm{sinc}(\mu_i|\xi|)|\,d\xi$, where $\mathrm{sinc}\,y=\sin y/y$. Keep $m\ge M/2\geq 4$ normal indices and let $\alpha=c_0\sqrt h/2\le\mu_i$. We have $|\mathrm{sinc}\,y|\le e^{-y^2/6}$ for $y\le1$ and $|\mathrm{sinc}\,y|\le\min(e^{-1/6},1/y)$ for $y\ge1$. So each factor is at most $e^{-\alpha^2\xi^2/6}$ if $\alpha|\xi|\le1$ and at most $\min(e^{-1/6},1/(\alpha|\xi|))$ otherwise. The integral is at most $C(m\alpha^2)^{-3/2}+Ce^{-m/6}\alpha^{-3}\le C(Mh)^{-3/2}\le Cn^{-3/2}$, since $n\le3hM$. Integrate the tail for the negative moments. $\square$

**Assembling.** Take $\lambda=\max(e^{-c_1M},n^{-1/6})$. Average (3), $H_3^2,H_4^2$ over the labels, with $H^2\le2$ off $\mathcal L$. By Hölder $\mathbb E[\kappa^2|V|^{-2};\mathcal L]\le Cne^{-2c_1M}\cdot n^{-1}=Ce^{-2c_1M}$. This also bounds $\Pr(\kappa>|V|/4,\mathcal L)$. On $\mathcal L$, $W\le Cn$ and so $\mathbb E[N^2;\mathcal L]\le Cn$. With $H_1^2$ from step 1,
$$
\begin{aligned}
 H^2(P_{ay},Q_{ay})\le C\Big\{&\frac{\lambda\sqrt{nM}}{s^2}+\frac{M}{\lambda^2s^2}+\frac{\sqrt{nM}\,e^{-2c_1M}}{\lambda s^2}+\frac{e^{-2c_1M}}{s^2}\\
 &+\frac{\sqrt M}{\lambda\sqrt n}+e^{-cM}+\frac{\sqrt{nM}}{\lambda s^4}+\frac{ne^{-2c_1M}}{s^4}+\frac n{s^6}\Big\}.
\end{aligned}
$$
Write $z=\sqrt n/s^2\ge1$ and $\varepsilon_M=Me^{-c_6M}+Mn^{-1/6}$ with $c_6=\min(c,c_1)$. Each term is at most $Cz\varepsilon_M$ when $z\varepsilon_M\le1$:

- first: $z\sqrt M(e^{-c_1M}+n^{-1/6})$;
- second: $\lambda^{-2}\le n^{1/3}$, so it is at most $zMn^{-1/6}$;
- third: $\lambda\ge e^{-c_1M}$, so it is at most $z\sqrt Me^{-c_1M}$;
- fourth and sixth: at most $ze^{-cM}$;
- fifth: at most $\sqrt Mn^{-1/3}$;
- seventh: at most $\sqrt M(n^{1/3}/s^2)^2\cdot 1=\sqrt M(zn^{-1/6})^2\le\sqrt Mzn^{-1/6}$;
- eighth: $(ze^{-c_1M})^2\le ze^{-c_1M}$;
- ninth: $(zn^{-1/6})^3\le zn^{-1/6}$.

(For the last three, $zn^{-1/6}$ and $ze^{-c_1M}$ are at most 1 up to a constant because $z\varepsilon_M\le1$.)

If $h=k$ then $M\ge n/(3k)$. Otherwise $M\ge\frac A4\ln n$, and $Ac_6/4>1/6$ makes $Me^{-c_6M}\le n^{-1/6}$ for large $n$. Always $M\le A\ln n$. So $\varepsilon_M\le C\varepsilon$ after decreasing the $c$ in $\varepsilon$. We have shown, for all $a,y$,
$$
 H^2(P_{ay},Q_{ay})\le C_7z\varepsilon\quad\text{whenever }z\ge1,\ z\varepsilon\le1 . \tag{4}
$$
(If $z\varepsilon\le1$ but $z\varepsilon_M>1$, then $z\varepsilon\geq 1/C$ and (4) is trivial from $H^2\le2$.)

## Step 6. From Hellinger distance to relative entropy

**Lemma 5.** Let $P,Q,R$ be probability densities, $H^2(P,Q)\le\gamma\le1$ and $\int P^2/R\le e^B$ with $B\ge0$. Then $Q'=(1-\gamma)Q+\gamma R$ satisfies, in nats, $D(P\Vert Q')\le\gamma\,(10+4B+8\ln(1/\gamma))$.

*Proof.* Put $r=P/Q'$. For $r=v^2$ we have $r\ln r-r+1\le(2+(\ln r)_+)(v-1)^2$. To see this compare derivatives in $v$, starting from equality at $v=1$. For $v\ge1$ the difference of derivatives is $4(v-1)-4\ln v+2(v-1)^2/v\ge0$. For $v\le1$ use $-v\ln v\le1-v$. Hence for $t\ge1$, $D(P\Vert Q')\le(2+t)H^2(P,Q')+\int_{r>e^t}P\ln r$. For $\ln r\ge t\ge1$ we have $\ln r\le te^{-t}r$, and $r\le P/(\gamma R)$. So the last integral is at most $te^{-t}e^B/\gamma$. Take $t=1+B+2\ln(1/\gamma)$, which makes it at most $t\gamma$. By convexity $H^2(P,Q')\le\gamma+2\gamma$. The total is at most $(6+4t)\gamma$. $\square$

**The reference model $R$.** Use SPIN's shared pair $(j,u)$ and Bob's sampling, valid for every Bob. Here $j$ is the total spin of all $n$ qubits. Let Alice output $j(a\cdot u)$ plus noise of variance $s_j^2=s^2+4j$. This is one local model. In SPIN's coupling $P$ is the mixture of $N(m,s^2)$ over the latent $(j,m,B,z')$, with $z'=a\cdot u$, and $R$ is the mixture of $N(jz',s_j^2)$ over the same latents. The functional $\int P^2/R$ is jointly convex and does not increase when latents are dropped. For Gaussians
$$
 \int\frac{N(m,s^2)^2}{N(m',s_j^2)}=\frac{s_j^2}{s\sqrt{2s_j^2-s^2}}\exp\frac{(m-m')^2}{2s_j^2-s^2}\le\frac{s_j}{s}\exp\frac{(m-m')^2}{4j}.
$$
Given $j,z'$, $m+j$ is binomial with $2j$ trials and mean $j(1+z')$. So $m-jz'$ is sub-Gaussian with variance proxy $j/2$, and the exponential has mean at most $(1-\frac14)^{-1/2}$. Since $\mathbb Ej\le\sqrt{3n}/2$,
$$
 \int P^2/R\le\tfrac2{\sqrt3}\,\mathbb E\sqrt{1+4j/s^2}\le\tfrac2{\sqrt3}\sqrt{1+2\sqrt{3n}/s^2}=:e^B . \tag{5}
$$

## Step 7. Conclusion

Let $z=\sqrt n/s^2\ge1$. By (5), $B\le C\ln(e+z)$. As set out under Reductions, $n$ and $n/k$ are large here, so $\varepsilon\le1$ and $\ln(e/\varepsilon)\ge1$. (At moderate $n$, near $e^6$, $\varepsilon$ can exceed $e$. Those cases are covered by the SPIN bound.)

*Case $C_7z\varepsilon\le1$.* Take $\gamma=C_7z\varepsilon$. The mixture $Q'$ is a single local model, with one shared coin, used for all questions. Lemma 5 and (4) give $K\le Cz\varepsilon(1+\ln(e+z)+\ln(1/(z\varepsilon))_+)$. As $1\le z\le C/\varepsilon$, both logarithms are at most $C\ln(e/\varepsilon)$. So $K\le Cz\,\varepsilon\ln(e/\varepsilon)$.

*Case $C_7z\varepsilon>1$.* Use $R$ alone. By Jensen $D(P\Vert R)\le\ln\int P^2/R\le B$. This is the side bound. Since $z>1/(C_7\varepsilon)$ and $\ln(e+z)/z$ is decreasing, $K\le C\ln(e+z)\le Cz\,\varepsilon\ln(e/\varepsilon)$ again.

Finally $\varepsilon\ln(e/\varepsilon)\le C(e^{-c'n/k}+n^{-1/6}\ln^2n)$. If the first term of $\varepsilon$ is the larger, the logarithm is at most $C(1+n/k)$, which a smaller $c'$ absorbs. Otherwise the logarithm is at most $C\ln n$. This proves the theorem. $\blacksquare$

## Where a referee should push

1. Step 2 is the only place Bob's restriction enters. It needs PPT for *every* union of groups, since $S$ is chosen after $\vec u$. The positivity of $\omega_b$ and the trace identity are the crux.
2. Step 4: the law of $L$ is partition-free only because the look in step 1 leaves the averaged state maximally mixed, and the joint law of $(N,q,L)$ is taken in the old picture while $T$ is read in the reversed one. The two are glued only through $(\text{labels},N,q)$. The glue is used after the labels are averaged out.
3. Lemma 4(b) is what gives $e^{-cn/k}$. Without it, fixed-dimension vector balancing gives $\kappa\le C\max_ij_i$ and a leading term of order $\sqrt k/s^2$ up to logarithms.

## Prior work

We opened these three on 27 December 2026. [PRIOR.md](PRIOR.md) has the full search. The reversal trick is not ours.

- **Two blocks, known.** [Becker, Datta, Lami and Rouzé, *Convergence rates for the quantum central limit theorem*, arXiv:1912.06129](https://arxiv.org/abs/1912.06129), Lemma 16, (65)–(66). Mixing any two states on an equal beam splitter gives a nonnegative Wigner function. The proof reflects one of the two states in phase space, which turns the convolution into the trace of a product of two positive operators. In our reading, this is the two-block case of the sign flip in step 2, for position and momentum in place of spin. They note that the mathematics was already known.
- **All subsets at once, known for another task.** [Miao, *Reading long-range information from a separable quantum record requires entangled measurements*, arXiv:2611.14295](https://arxiv.org/abs/2611.14295), Theorem 2. For effects that are PPT across every cut of the probes, the proof averages the measurement over partial transposes on all subsets. The task is guessing whether two distant spins agree. We choose one subset, after a look at the block directions, instead of averaging.
- **Depth as a fraction, for another task.** [Jiang, *How Many Copies Must a Quantum Work Meter Entangle?*, Zenodo 25137730](https://zenodo.org/records/25137730), (3). For a thermodynamic work measurement at the smallest joint batch, the least entanglement depth of the measurement effects tends to $1/\sqrt2$ of the batch. So a lower bound on measurement entanglement as a fixed fraction has a precedent.

- **The rotor identity is known in substance.** Lemma 1 restates the matrix elements of $J^+-J^-$, a generator of so(4), in the coupled basis, and their relation to the helicity representation of iso(3). See [Subag, Baruch, Birman and Mann, arXiv:1210.6023](https://arxiv.org/abs/1210.6023), §§2–3 and Theorem 1, and [Varlamov, math-ph/0211027](https://arxiv.org/abs/math-ph/0211027), §2.3. The realisation on monopole harmonics is the MICZ–Kepler structure ([Meng, math-ph/0507028](https://arxiv.org/abs/math-ph/0507028), Theorem 1). Only its use in Lemma 2, to read the difference vector jointly, was not found. Details are in [FINAL-SEARCH.md](FINAL-SEARCH.md).
- **The sign balancing is a routine variant of known work.** Lemma 4(b) is fixed-dimension random vector balancing, where Costello (Israel J. Math. 172, 2009) found the rate $\sqrt n\,2^{-n/m}$. We read this only through [Turner, Meka and Rigollet, arXiv:1910.13972](https://arxiv.org/abs/1910.13972), §§1–2. Our version allows random lengths and needs a tenth moment.

None of the three has a Bell test. What we add is the spin version with many blocks, the leftover for random block spins, and one local model for every question. We found no earlier example of that, within the limits listed in PRIOR.md.

## Numerical checks

NUMERICAL. In scratch code, for five pairs $(j_+,j_-)$ up to 7, the formula in Lemma 1 for the reduced elements of $D$, and the relations $[n_1,n_2]=0$, $n\cdot n=1$, $J\cdot n=q$, held to $10^{-12}$.

- Lemma 2: over at most 200 random nearly reversed pairs (those with $\kappa\le N/2$, cut to $l\le N-3$ so the finite matrices for $n$ are exact), the root mean square of $R_a$ was at most $0.39$ times $N^{-1}[m_4+\kappa m_2+m_2+\kappa+1]$. The lemma allows 10. The length estimate in step 4 was at most $0.10$ of its bound.
- Step 1 cost: below $\lambda j/6$ at nine values of $(j,\lambda)$, and within 10% of it at $\lambda=1$, $j\ge7.5$. The one-spin fourth-moment identity in step 2 held to $10^{-6}$ at nine values.
- Step 2: for spins 2 and 3/2 with random separable effects, the characteristic function of the count agreed between the two pictures to $10^{-14}$, and $\omega_b$ had no negative eigenvalue beyond $10^{-15}$. With an entangled effect the smallest eigenvalue was $-0.54$ (unnormalised), so the restriction on Bob is really used.
- Lemma 4(b): for $M$ Gaussian vectors, the median of $\kappa/\sqrt n$ fell from $0.34$ at $M=4$ to $0.019$ at $M=16$, close to $2^{-M/3}$.

These test the algebra. They do not test the theorem as a whole.

## Status

- **Checked by one independent referee.** [REVIEW-JOINT.md](REVIEW-JOINT.md) re-derived every step and found the theorem correct as stated. It also tested the identities and the local model numerically, on small cases only.
- The referee asked for eight minor fixes, F1 to F8. All are now applied. They change wording, conventions and one harmless factor (F8). The theorem is unchanged. Nobody has re-read the text since the fixes, or the remark on noise and the prior-work section, which were added at the same time.
- **Not checked by a specialist.**

## What remains open

- Is the term $n^{-1/6}$ real? It comes from trading the gentle look against the reading error. Below $s\approx0.344$ blocks of two already violate CHSH for odd $n$. Between there and $n^{1/6}$, can blocks of at most $n/\ln n$ qubits keep a violation that does not fade? Neither side is known here.
- Is $e^{-cn/k}$ the right decay for blocks of a fixed fraction $k=\epsilon n$ at $s\sim n^{1/4}$? A lower bound would need an explicit product measurement on $1/\epsilon$ blocks. We have none.
- What if the blocks share entanglement, or overlap as in a shallow circuit? The reversal step then fails, and we have no replacement.
- What if Alice's own reading is a sum of separate noisy block readings instead of one noisy total?
- The constants are not evaluated, so the theorem gives no finite-size prediction.
