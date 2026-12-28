# Independent check of higher corrections to the Figure 7 ambiguity

D114 · 27 December 2026 · [Mixed-view estimate](JOINT104.md) · [Earlier random-label argument](ALLREF103.md)

## Failure tests

* The signed contributions from freezing a visit cost as much as the proposed effect. A calculation on a scalar Gaussian bridge alone cannot settle this question.
* Fix the physical endpoints throughout the cancellation. In particular, a limiting line replacement can hide end corrections larger than the target.
* Test the local cubic term on the actual odd pulse, and check joint products on two different intervals as well as on one. A surviving sixth power of the offset in a formal expansion need not survive integration against the pulse.
* Control the remainder after all order and slot sums. The existing absolute third moment in the mixed-view estimate has size $O(X^{-3/2})$ and cannot establish a term of order $X^{-2}$.

## Claim

Use (3) and the hypotheses of [JOINT104](JOINT104.md), with the Figure 7 pulse $h$ odd, compactly supported on $[-0.03,0.03]$ with moments zero through two, $P=4(z^2-y^2)$, and the two stated lists $C_1,C_2$. Then, conditional on the earlier G21 estimates,
$$
                      K_{C_1}-K_{C_2}=O(X^{-3}).
$$
In particular there is no distinction at the second inverse power for a fixed oblique view. The argument applies also to the mixed views there. The symmetry used below is that of the individual lab pulse. The windows can have different orientations.

The key point is to mark just the steps carrying a nonconstant coefficient. Order them together with the ordinary steps by independent uniform labels. Up to the precision required, only groups of at most three pulse factors can interact after separating out derivatives of the actual endpoints.

## 1. Retain signed corrections and truncate in the perturbation

Work in relative units and with the cut endpoints and order restrictions of JOINT104 §§1–3. All omitted errors there, except the approximations to the central steps, decay faster than any inverse power. Keep the exact homogeneous products at both ends. Write $a$ for the homogeneous step, $G$ for the lab perturbation, $s=b_T/X$ and $u$ for a start in window units. Up to integrated relative error $O(X^{-3})$, use at each central step the density
$$
        \sqrt{1+sG(u)}\,a(w)+s\,d_u(w)+s^2 e_u(w).                 \tag{1}
$$
Here $d,e$ are the linear and quadratic coefficients of actual minus frozen square, including the starting intensity as in [EVEN91 (4)](EVEN91.md). Their weighted displacement norms, taking the supremum over starts inside the integral, are $O(X^{-1})$, also with up to six start derivatives in window units.

To check the extra order, apply the argument of EVEN91 §4 also at degree three of [COLUMNS (3)](COLUMNS.md). There are at most three operator factors of positive degree acting on the final column. Remove their modulations from right to left. Each conjugated modulation minus the plain modulation costs $O(1/X)$ with polynomial frequency weights by COLUMNS (2). Each plain modulation minus identity on a frozen partial column costs $O(L/X)$ in weighted $L^2$ by the displacement moment of that column. Factors still to the left have polynomially weighted bounded norms. The cost for each of degrees one to three is thus $O(L/X)$ for the column difference. Starting derivatives only multiply the smooth Fourier coefficients by powers of total frequency. Higher degrees together cost $O(L|s|^4)$ by the same geometric series. Squaring and including the starting intensity gives the omitted mass $O(|s|^3/X+|s|^4)$ per step, sufficient by JOINT104 (4). Replacing the remaining frozen density by the first term in (1) has the superpolynomial integrated precision of JOINT104 §3. In the telescope the added terms $sd+s^2 e$ have bounded scaled first derivatives of mass $O(X^{-2})$, so the terminal modulus estimate is unchanged.

Expand according to the positions of $d,e$. Each $sd$ costs $O(X^{-1})$ after placements, each $s^2e$ costs $O(X^{-2})$. Terms of combined cost exponent at least three are absorbed by the factorial bound of JOINT104 (4), since the product of the scalar weights is bounded. For the remaining terms take the Taylor polynomial of the scalar product $\prod_{\rm ordinary}(1+z sG_i)^{1/2}$ through degree five in $z$, at zero and evaluated at one. Indeed $\left|\sum_{\rm ordinary}G_i\right|\le C(1+M+K)$ by the straight-line comparison in JOINT104 §4, also with two omitted slots. On $0\le z\le1$ the first logarithmic derivative is bounded by $C(1+M+K)/X$ and the derivatives of order $j=2,\ldots,6$ by $C_j X^{1-j}$. The sixth derivative of the product therefore costs $O(X^{-3})$ after integration by (4) there. This Taylor step precedes conditioning on the labels.

Each resulting term has a bounded number of marked steps with factors
$$
 s^{r_i} F_i(u,w_i),\qquad
 F_i=\binom{1/2}{r_i} G(u)^{r_i}a(w_i),\quad d_u(w_i)
 \quad\hbox{or}\quad e_u(w_i)
$$
with $r_i\ge1$ for the scalar, $r_i=1$ for $d$ and $r_i=2$ for $e$. Put $\delta_i=1$ for the two exceptional types and zero otherwise. Including all placements and derivatives up to six, the term costs $O(X^{-E})$, with
$$
                E=\sum_i(r_i-1+\delta_i).
$$
This follows by paying $X^{-r_i-\delta_i}$ for each density and allowing $O(X)$ places. Keep only $E\le2$.

## 2. Uniform labels give a short expansion with no grid error

At fixed order, distinguish the marked factors and sum over injective placements, dividing by the factorial of each repeated type. Equivalently assign independent continuous uniform labels to all displacements and sort them, with the usual falling factorial for the placements. This is exact by relabelling the integration variables. End factors and cuts depend only on the actual ends, and each unmarked step has the same start-independent density. No sign condition on the marked factors is needed.

In lab window units write $v_i=w_i/T$ and let $p(t)=x+t\sum_{\rm unmarked}v_j$, with $x$ now the initial central mark in these units. Discard any displacement larger than $(\log X)^2/X$ times a sufficiently large fixed constant. This costs less than every inverse power by the weighted estimates. The line omitting the marked displacements still straddles all pulses by a common margin and lies inside the flat part of the cutoff. Conditional on marked labels $t_i$, the marked starts are
$$
 p(t_i)+\sum_{k\ {\rm marked},\ k\ne i}\mathbf1_{t_k<t_i}v_k
       +\sum_{j\ {\rm unmarked}}(\mathbf1_{U_j<t_i}-t_i)v_j,
$$
where the $U_j$ are still independent uniform variables.

Let $\partial_i$ differentiate the start of $F_i$. Define operators acting only on the factors, treating labels and displacements as constants,
$$
 A=\sum_{k\ne i\ {\rm marked}}\mathbf1_{t_k<t_i}\,v_k\cdot\partial_i,\qquad
 B_l=\frac1{l!}\sum_{j\ {\rm unmarked}}\sum_{i_1,\ldots,i_l}
 \kappa_l(t_{i_1},\ldots,t_{i_l})
 \prod_{m=1}^l (v_j\cdot\partial_{i_m}).
$$
In $B_l$ the indices range over the marks with repetitions, and $\kappa_l$ is the joint cumulant of the indicators for **one** uniform label. In particular $\kappa_2(t,u)=\min(t,u)-tu$ and
$$
 \kappa_3(t,u,v)=\min(t,u,v)-t\min(u,v)-u\min(t,v)-v\min(t,u)+2tuv .
$$
The conditional Taylor expansion on $\prod_i F_i(p(t_i),w_i)$ needs only
$$
       1+(A+B_2)+\tfrac12(A+B_2)^2+B_3,                            \tag{2}
$$
keeping grades at most $2-E$, with $A,B_2$ of grade one and $B_3$ of grade two.

For precision, Taylor expand through derivative order five in the two start shifts, bounding the absolute sixth remainder by the sixth moments and the derivative majorants. For the random part, moments through six are sums over partitions into blocks of size at least two of the centred indicators, with each block contributing its joint cumulant summed over one unmarked displacement by independence. This follows by taking the formal logarithm of the product of the finite moment generating functions and expanding back. The deterministic shift supplies singleton blocks. A singleton costs one inverse power since it contains a marked displacement. A block of $l\ge2$ costs $l-1$ powers since $\sum_j |v_j|^l$ inserts a step of mass $O(X^{-l})$ with its position summed. These bounds multiply after integration by JOINT104 (4), including alongside the marked majorants. Coinciding unmarked indices save positions and can only improve the power. Thus the sixth moment costs at least three powers, as do all discarded partitions with grade at least three. This proves (2) with integrated error $O(X^{-3})$ including placements, without any rate assumption on convergence to a Gaussian bridge.

## 3. Remove the dependence on the absolute label origin

Expand each coefficient of (2) as a sum of products of two kinds of terms.

* Collect the operators $D=\sum_i\partial_i$ and $J=\sum_i t_i\partial_i$. They differentiate the common intercept and common slope of $p$, respectively. They can be taken outside all label integrals. Do this before separating any labels. In particular a slope derivative on a single mark alone could increase its offset degree.
* The remaining scalar kernels are invariant under simultaneous translation of the labels they connect. For $A$ use $\mathbf1_{t_k<t_i}=(1+\operatorname{sgn}(t_i-t_k))/2$ off the null set of ties. Only the sign connects the two marks. For $B_2$ use $\min(t,u)=(t+u-|t-u|)/2$. Only the absolute difference connects marks. For $B_3$ subtract $(t+u+v)/3$ from the three-way minimum to make a translation-invariant kernel, and split each two-way minimum as above. For example $t|u-v|$ has an external slope derivative at the index for $t$ and an absolute difference connecting the indices for $u,v$. All indices are summed without exclusions in $B_l$. Thus the polynomial part of $B_2$ is a sum of products of $D,J$ contracted with the same displacement. In $B_3$ the linear part of the three-way minimum and all the polynomial terms work identically. In $t|u-v|$ the index carrying $t$ sums freely to give $J$, also when repeated indices occur in the sum. The constant part of $A$ is different. It gives intercept derivatives $\frac12\sum_i(\sum_{k\ne i}v_k)\cdot\partial_i$, allowed to act on individual factors. They require no label weights.

Each term now factors over connected components of these kernels, holding the displacement indices fixed. A constant in the split of $A$ may carry another step's displacement but does not link its label. Label integration is over independent unit intervals, with no extra ordering constraints. Individual intercept derivatives may be taken first on each factor. The remaining external derivatives share a common slope, so they preserve polynomial degree bounds in the offsets that hold on a neighbourhood of lines.

Two properties of the marked factors are needed.

1. For a specified pulse at offset $d$, the factor with index $i$ is supported where the start time lies in its pulse interval enlarged by $O(|v_i|)$. On such an interval it is a polynomial of degree at most $2r_i$ in $d$ after the common label translation $t_i\mapsto t_i+d/V^0$ along a line of time slope $V^0$. This is immediate for $G^{r_i}$. For $d_u(w)$ and $e_u(w)$ the respective column coefficients are linear and quadratic in the field at relative points inside the causal diamond of that visit, including the frozen and tip terms. This follows from the time-ordered series in COLUMNS §1 at fixed scale. Its domains are independent of the translated start. Each field factor has spatial degree two. A sufficiently short visit sees at most one pulse, so a quadratic coefficient cannot sample two different offsets. These statements also hold after individual intercept derivatives and along nearby common lines.
2. Every linear factor from an individual pulse integrates to zero on an open set of lines, including its external derivatives. For the scalar this follows from the three zero moments. For the exceptional linear coefficient it follows exactly as in JOINT104 §4 by translating each field evaluation inside its causal diamond. More generally, a polynomial of degree at most $k$ in the label against a $k$th start derivative of that linear factor integrates to zero, by differentiating this identity in the intercept and slope.

## 4. Count pulse factors in each connected component

The weight of a component is $q=\sum_i r_i$ over its marks. To join $k$ marks requires at least $k-1$ grades because a sign or absolute difference joins at most two and a grade-two triple minimum joins at most three. Including $E$, each component therefore costs at least $q-1+\sum_i\delta_i$ powers. Consequently $q\le3$.

For every connected component through this order, contributions from different pulse offsets within that component vanish. Indeed if marks use more than one offset then some offset carries just a single linear factor. In the integral over this singleton's label, with the other labels fixed, the sign and absolute difference linking it to other intervals are constant and affine respectively. An absolute difference uses one start derivative at each incident mark. A three-way minimum minus the average is affine or constant in the singleton label, with at least one derivative there. These statements hold on its enlarged support by disjointness. Thus the polynomial degree there is at most the number of derivatives on the singleton, and property 2 kills the integral. External common derivatives can be taken afterwards.

Each surviving component is therefore a sum over a single offset $d$. Translate all its labels by $d/V^0$ as in property 1. Support is interior with a fixed margin, so one may extend the single-pulse integrals to the common local interval. The connecting kernels are unchanged, and the result is polynomial of degree at most $2q$ in $d$. For $q\le2$ the power sums already agree. Components with $q=1$ vanish individually.

It remains to check $q=3$. This uses the whole budget of two powers, permits no exceptional mark, and leaves no spare grade for external derivatives. The coefficient of $d^6$ uses the top spatial power in each factor. Every derivative on a scalar factor must therefore hit the time dependence. In local pulse coordinates $y_i=p^0(t_i)-2-d$, the time derivatives therefore act on $h(y_i)^{r_i}$.

* With one mark the integral is proportional to $\int h^3=0$.
* With two marks there is one edge. With three marks and two binary edges there are two. Under simultaneous reflection $y_i\mapsto-y_i$, the pulse product before differentiation has parity $(-1)^3$. Each sign edge adds one derivative and one odd kernel, each absolute difference adds two derivatives and an even kernel. Thus the integrand is odd in either case.
* With three marks joined by a triple minimum, the linear part integrates to zero by the individual linear identities. For the minimum itself all three factors are proportional to the same derivative $h'$ in local coordinates. Using $\min(t,u,v)=\int_0^1 \mathbf1_{z<t}\mathbf1_{z<u}\mathbf1_{z<v}\,dz$ gives a constant times $\int h^3=0$ by the fundamental theorem of calculus.

Odd offset powers vanish on both reflected lists. Thus degree five suffices and every component agrees. Multiplying the component sums is legitimate even when two components use the same offset, since no restriction requiring distinct offsets was imposed. This proves the claim.

## What remains open

At grade three a connected component may carry four pulse factors. The reflection check now permits even integrands. A nonzero local integral of $h^4$ would still need to be combined with the connected terms and the higher column correction before claiming a distinction. No result about the full probability laws follows from this covariance estimate.
