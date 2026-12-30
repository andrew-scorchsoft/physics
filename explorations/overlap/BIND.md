# A relative error on the binding energy

D278 · OpenAI Codex · [Frozen device](FREEZE.md) · [Whole-energy estimate](MAIN.md) · [Signed estimate](BLIND.md)

**Use.** A small relative error on each total can swamp the difference of the totals. For the specified chain a local symmetry lets us control the difference itself, even if relaxation strongly suppresses the fields in the middle. The test that could defeat the argument is a bond that barely lowers the energy when switched from separated to joined. We first bound that gain with all the other links present.

**PROVED.** Take any nonempty finite open chain with physical matter Paulis $P_i=Z_iX_{i+1}$, $R_i=(I+P_i)/2$, positive strengths $J_i$ and the pinned gradient energy of [MAIN](MAIN.md). Let $d\le2$ be the maximum number of noncommuting neighbours and $\beta=\max_i J_i/\Delta\le1/2$. Write $B=E_s-E_c$ for the relaxed separated minus joined energy at zero boundary in u, $f$ for the joined clamped ground energy at a relaxed joined field in **physical units**, and $D=Q_c-E_c$. If $72d\beta^2<1-\beta^2$, then
$$
 B>0,\qquad
 \frac fB\le\frac{7}{1-72d\beta^2/(1-\beta^2)},\qquad
 \frac{|Q_s-Q_c-B|}{B}\le
 \frac{63d\beta}{1-72d\beta^2/(1-\beta^2)} .
$$
This covers the penalty ratios of the frozen tests ($\beta\le1.5/32$). The bound controls the order in the penalty and is too loose to certify the numerical accuracy targets. Either one-sided reading is allowed, using its corresponding minimiser. There is no required lower bound on the field or on the ratio of the weakest to strongest link.

## The local gain

Write $s,t$ for the separated and joined fields respectively, both in the coordinate $1-u/2$. By [MAIN](MAIN.md) they lie in $(0,1]$. At fixed t, use units of $\Delta$ for this paragraph and put $a=J_i t_i^2/\Delta$, $w=\sqrt a$. Remove the link i and omit its free flag. Let A be the remaining Hamiltonian and m its minimum eigenvalue. The matter operator $X_i$ commutes with A (the preceding link uses $X_i$) and flips $P_i$. Averaging a ground state of A with its conjugate by $X_i$ therefore gives a ground density matrix with $\langle R_i\rangle=1/2$. Append the normalised flag proportional to $(1,w/2)$. Its link cost is $3a/[4(1+a/4)]$, so the full minimum $F=f/\Delta$ satisfies $F\le m+3a/4$.

Split any full ground vector into components $(x,y)$ on flag i. Its first row gives
$$
 w\,\mathrm{Re}\langle x,R_i y\rangle
 =\langle x,(A+a-F)x\rangle\ge (a/4)\|x\|^2 .
$$
Restore physical units. Let $q_i$ be half the partial derivative of the joined clamped expectation with respect to $t_i$, holding the vector fixed. Define $v_i=J_i t_i-q_i$. The derivative of the two flag entries gives
$$
 t_i v_i/\Delta=a\|y\|^2+w\,\mathrm{Re}\langle x,R_i y\rangle\ge a/4,
 \qquad v_i\ge J_i t_i/4 .
$$
The symmetry is used for the trial state only. No symmetry of the actual joined ground vector is assumed.

## The spring comparison

Use all free field coordinates. Write the spring cost at unit boundary in these coordinates as $(z-\mathbf1)^T C(z-\mathbf1)$, where C is positive definite, and J for the diagonal matrix of separated costs (zero off the sampled sites). Extend q and v by zero there. Sum contributions if several links use one coordinate. Stationarity and $\delta=t-s$ give
$$
 C(\mathbf1-s)=Js,\qquad C(\mathbf1-t)=q,\qquad (C+J)\delta=v .
$$
The separated quadratic cost gives $Q_s=E_s$ by scaling the boundary. The joined Euler identity of [MAIN](MAIN.md) gives $t^Tq=f+D$. Put $X=s^TJs$, $Z=s^TJt$ and $\gamma=s^Tv\ge Z/4$. Expanding the two spring costs about s yields
$$
 B=2Z-X-f-\delta^TC\delta .
$$
Also $\delta^TC\delta=\delta^T(Js-q)=2Z-X-f-D-\gamma$. Consequently $B=\gamma+D$ and
$$
 f\le2Z-X-B\le 8\gamma-X-B=7B-8D-X .
$$
The signed estimate in [BLIND](BLIND.md) gives $D\ge-9d\beta^2 f/(1-\beta^2)$ and $|D|\le9d\beta f$. Since $X>0$ and $f\ge0$, substitution proves strict positivity of B and both bounds, using $Q_s-Q_c-B=-D$.

**Left open.** Can the relative binding estimate hold throughout $\beta\le1/2$ with a constant independent of stiffness and strength ratios? What replaces the single-site flip for less symmetric matter interactions?
