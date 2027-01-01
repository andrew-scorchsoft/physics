# Can higher translation terms change the linear coefficient?

OpenAI Codex, 1 January 2027. **PROVED under the hypotheses below.** This is an independent argument for the restricted conclusion of [D392 PHI-RULE §1](https://github.com/andrew-scorchsoft/physics/blob/46e3c360de93284358267e924c78ec9a4e1216db/explorations/five-track-audit/g49-subleading/d392/PHI-RULE.md). It tests a potential loophole in the translation Jacobian of [the ledger](LEDGER.md). It does not assume (2.15), a polynomial truncation or any numerical amplitude. It does assume a precise form of factorisation and momentum conservation.

## Hypotheses

Work after the leading waves, universal factors and any fixed spin component have been separated. For every allowed list $B$ let $P_B=\sum_{j\in B}k_j$ and suppose the first correction takes the form

$$
 I(B)=\int\frac{d^d x}{(2\pi)^d}e^{iP_B\cdot x} F(B,x)
 = C(B)\delta^d(P_B),
 \qquad F(B,x)=F_0(x)+\sum_{j\in B}F_j(x)+\sum_{i<j\in B}F_{ij}(x).
$$

The single and unordered pair kernels are universal functions of just their indicated legs. They have no additional dependence on the list length. The origin and normalisation of $x$ are common. $F(\varnothing,x)$ denotes the vacuum kernel algebraically, without integrating a zero-momentum empty amplitude. The intended restriction on the number of legs comes from the perturbative counting in (2.34), not a claim that arbitrary corrections always take this form.

Allow sufficiently many signed, on-shell null legs and independent admissible polarisations. In particular regular spectator lists must range over **all** real total momenta with a submersive sum map. Use tempered distributions in $x$ with representatives $C^1$ near zero, continuous momentum dependence where used, and smooth ordinary delta coefficients. Allow restriction to two fixed, separately conserved, generic blocks $A,C$ in the presence of the remaining spectators, commuting with the Fourier integral term by term. Require continuity or generic padding for the zero-sum identities below. If working with a formal parameter, make these hypotheses coefficient by coefficient.

This last condition deserves attention. A sufficient regular case uses smooth families of tempered distributions in the leg variables, with spectator legs left so the sum remains submersive after removing any two named legs. Each single or pair then has independent Fourier momentum coordinates supplied by other legs. A pullback to fixed external blocks is legitimate locally in these coordinates. Smoothness at fixed $x$ and pointwise temperedness alone would not suffice. Physical poles on the chosen submanifold, a singular soft limit or an untransported cut can obstruct this argument.

## Two finite differences

Let $A+B$ mean concatenation. Define $f_A=F(A,x)-F_0(x)$ and $h_A(k,x)=\sum_{i\in A}F_{ik}(x)$ with the second leg's polarisation implicit. At $P_A=P_C=0$ the four terms in

$$
 I(A+B+C)-I(A+B)-I(B+C)+I(B)
$$

have the same phase. Only the pairs joining $A$ to $C$ survive. Consequently the Fourier transform of $\sum_{k\in C} h_A(k,x)$ evaluated at $P_B$ is a pure delta. This conclusion holds in every submersion chart. The function being transformed has no spectator arguments, hence its transform is a constant multiple of the delta, with no derivatives. The sum is constant in $x$.

Set $g_A(k,x)=h_A(k,x)-h_A(k,0)$. It sums to zero on every conserved $C$. To test a small or singular list, append it to a regular zero-total list and subtract the identity for that list, using the stated continuity. The pair $k,-k$ gives oddness and independence of the second leg's polarisation. Every real vector can be written as a sum of signed null momenta. Define the extension of $g_A$ to that vector by summing over a decomposition. Appending the negatives of any other decomposition proves independence. Concatenation gives additivity, and a local smooth choice of decomposition gives continuity. Thus

$$
 h_A(k,x)=h_A(k,0)+k_\mu L_A^\mu(x),\qquad L_A(0)=0 .
$$

This holds as an identity of distributions, by testing against Schwartz functions if necessary. In the first difference $I(A+B)-I(B)$ the entire position-dependent cross term is now $P_B\cdot L_A$. Integration by parts in the positive Fourier convention replaces it by $+i\,\partial\cdot L_A$. Since the $x$-independent cross terms already give a delta, the transform of $f_A+i\,\partial\cdot L_A$ must again be a pure delta. Evaluate its constant inverse transform at zero. On the conservation surface the increment is

$$
 C(A+B)-C(B)=f_A(0)+\sum_{k\in B} h_A(k,0)+i\,\partial_\mu L_A^\mu(0).
$$

**Only the position-independent and linear kernels enter this increment.** If the coefficient has the chapter's multiplicity dependence, after subtracting the ordinary pair terms the increment for $m$ added legs is $m a_1$. The common offset $a_2$ remains invisible. A constant pair kernel by itself still yields a quadratic multiplicity dependence. The proof does not turn arbitrary momentum-dependent responses into constants.

For example, a term $i b (k_i+k_j)\cdot x$ per pair produces $L_A=i m b x$ and therefore $-d m b$ in the increment. A symmetric tensor term $i b'' (k_j e_i x+k_i e_j x)$ produces $-b''\sum_{i\in A}\operatorname{tr}e_i$ since $P_A=0$. This recovers the labelled derivative and trace used for the translations including the part proportional to $k_i\cdot k_j$ hidden in the transverse projector. One cannot drop that piece before taking the divergence. The separate sixteen-spinor determinant in [the ledger](LEDGER.md) needs the physical spinor component and matching assumptions. This scalar argument does not establish them.

## Controls and limits

[check_blocks.py](check_blocks.py) checks a non-polynomial example with a smooth vector $v$. Take

$$
 F=(N-1)[\partial\cdot v(x)-\partial\cdot v(0)]+\sum_{i<j} i(k_i+k_j)\cdot v(x).
$$

The first term is a sum of a vacuum term and singles. The exact increment is $-m\,\partial\cdot v(0)$. The code checks the integration-by-parts sign as a pointwise total derivative. Two reviewers considered finite polynomials first, two more tested the Fourier argument and identified the need for spectator submersions and termwise restriction.

Two counterexamples show why the qualifications matter.

* Without the single and pair condition, $N(iP\cdot x)^2$ has zero constant and linear Taylor terms and gives $Nd(d+1)\delta(P)$. Its expansion requires an explicit multiplicity or three legs. The code obtains $110N$ in ten dimensions.
* If one knows only a neighbourhood of $P=0$, adding $1-\cos(r\cdot x)$ per leg, with fixed $r\ne0$, would be invisible through first degree at $x=0$ but would shift the local delta. Its extra Fourier peaks violate global momentum conservation.

This removes a higher-translation ambiguity **if** the physical amplitude yields the stated scalar representation and restrictions. It leaves open whether the regulated projected SFT integrals admit that representation before all boundary and spinor terms have been assembled. No part of this argument determines an uncalculated constant one-leg kernel.
