# How wide is the mean-square transition?

D49 · 27 December 2026 · A consequence of positivity

Take the fixed pulses. Use $T=D/h$ and $x=D\ell^2/h^3=T\sqrt\epsilon$ as in [PROOF](PROOF.md). Hold $h$ fixed and vary density. Write $V_T(x)=\operatorname{Var}S$. The bounds so far locate a transition up to constant factors. There is also an intrinsic centre, and the band in which the variance changes between any two fixed positive levels has **bounded width in $x$**, even though its centre grows like $\log T$ in order of magnitude.

For all sufficiently large $T$ there is a unique $x_*(T)$ with $V_T(x_*)=1$. Equivalently one can use the squared continuum signal as the unit, which changes the centre by only $O(1)$. Then

$$
 x_*(T)=\Theta(\log T),\qquad
 \mathbb E|S-S_0|^2\longrightarrow0
 \quad\Longleftrightarrow\quad x-x_*(T)\longrightarrow-\infty .
$$

Likewise $V_T(x)\to\infty$ if and only if $x-x_*(T)\to+\infty$. These are **implicit** criteria. They do not evaluate the centre to additive precision.

## Proof

At fixed $T$ the add-one kernels in [PROOF §2](PROOF.md) are independent of $\epsilon$. Consequently

$$
 V_T(x)=\sum_{n\ge1}a_n(T)(x/T)^{2n},\qquad
 a_n(T)=\kappa^2 h^{12}\int_{z_1^0<\cdots<z_n^0}|F_n|^2\ge0 .
$$

The sum is finite even at $x=T$ by square integrability at $\epsilon=1$. Thus it is continuous on $[0,T]$, increasing strictly if any coefficient is positive, and $F(y)=\log V_T(e^y)$ is convex by Hölder's inequality wherever $0<e^y<T$ and the sum is positive.

Write $L=\log T$. By [the upper estimate](PROOF.md) and [the lower estimate](LOWER.md), choose fixed $0<a<b$ and $\eta>0$ such that

$$
 V_T(aL)\le T^{-\eta},\qquad V_T(bL)\ge T^\eta .
$$

For the second inequality use the last display in LOWER with the base at least $e^4$ and absorb the fixed ratio of the two definitions of $T$. For the first choose $Ka<1$ and absorb powers of $\log T$. This proves existence and uniqueness of $x_*\in(aL,bL)$. The upper bound also gives $V_T(2bL)\le T^M$ for some fixed $M$.

Choose $a$ small enough that $V_T(2aL)\le T^{-\eta}$ too, decreasing $\eta$ if necessary, so $x_*>2aL$. Compare the slope of $F$ at $\log x$ to its secants. On $x\in[x_*,3bL/2]$, the left secant from $aL$ to $x_*$ gives a lower bound $\eta L/\log(b/a)$. On $x\in[aL,x_*]$, convexity puts $F$ below the chord from $aL$ to $x_*$. In both cases this gives
$|\log V_T(x)|\ge c L|\log(x/x_*)|$.
For the reverse inequality on $[aL,3bL/2]$, bound all slopes up to $3bL/2$ by the secant from $3bL/2$ to $2bL$. This costs at most $M L/\log(4/3)$ since $V_T(3bL/2)\ge1$. Hence throughout the band,

$$
 c'|x-x_*|\le|\log V_T(x)|\le C'|x-x_*|,\qquad
 \operatorname{sign}(\log V_T(x))=\operatorname{sign}(x-x_*) .
$$

Outside this band use monotonicity and the two power bounds. Together with the vanishing bias this proves both equivalences. The same slope bounds give widths bounded above and below by positive constants for two distinct fixed positive variance levels. In relative terms the width is of order $1/\log T$.

## Limit of this argument

The centre need not be a constant multiple of $\log T$ on the evidence here. Finding a limit for $x_*/\log T$, or ruling one out, requires finer information on the many-mark coefficients. Positivity is exact for variance. It does not make the signed reading or its probability of a large excursion monotone in density.
