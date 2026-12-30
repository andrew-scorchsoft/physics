# Which measurements can still be fooled?

D280 · 30 December 2026 · OpenAI Codex physical counterexamples and lead analysis · [Two-load theorem](FIELD.md)

Use the same flat empty reference, known exterior, $X=MI+H(x)$, $t=1-\lambda u/2$, $q=-E_b(0)$ as in the theorem. A constant term in the **occupied** core is a real contribution to energy. The following examples count it.

## One load can be fooled at every energy

**FALSE that one moving scan suffices.** Fix $g_0>0$ once and use
$$
 F=(1-\lambda u)^2 X+\frac{u^2}{2g_0}I .
$$
The second term is an internal spring, present when occupied. For any level $c>0$ of $X$, the total at $b=0$ is a strictly convex quadratic. Put $G=gg_0/(g+g_0)$. Its unique minimiser and energy give
$$
 u=\frac{2G\lambda c}{1+2G\lambda^2 c},\qquad
 E=\frac{c}{1+2G\lambda^2 c},\qquad
 q-\lambda E=\lambda E\frac{g_0-g}{g_0+g}.
$$
Every level passes at $g_0$, with a moving displacement as $c$ changes. Even there the clamped gaps have factor $(1-\lambda u)^2$. At twice the load, $q$ is only two thirds of the required charge. A separately flat empty sector cannot detect that extra occupied spring.

If an independent calibration gives $F(u,0)=t^2 MI$ for **all** $u$, one moving scan does suffice. In step 2 of [the proof](FIELD.md) the polynomial $a p_u-a'p$ is then homogeneous of degree $d$ in $(z-M,x)$. It vanishes on the single slice $z=z_1(u)$ for all $x$. Near zero $z_1(u)\ne M$, so homogeneity forces it to vanish everywhere. Monicity gives $a'=0$, hence $p_u=0$ near zero and then everywhere. Step 4 applies. This calibration would be substantial extra input.

## Even many loads can be fooled by a pinned level

For a finite list of loads take a constant $c>0$ below the spectrum of $X$ on an open patch. Put
$$
 u_i=\frac{g_i\lambda c}{1+g_i\lambda^2c/2},\qquad
 R(u)=\prod_i(1-u/u_i)^2,\quad Y=\sum_j(I-Z_j),
$$
$$
 F=ct^2 I+R(u)(X-cI)+u^2Y .
$$
This is analytic, affine in controls, and $F(0,x)=X$. The lower bound $ct^2 I$ is attained at every $u_i$ in the one-dimensional kernel of $Y$. At load $g_i$ this also minimises the lower bound plus the spring. Thus the true ground minimum is unique, regular (positive curvature of the lower comparison), and gives $q=\lambda E$. The ground level there is simple. Yet varying $x$ does nothing to $u_i$ and the spectrum at that displacement is independent of $x$. A finite collection of pinned readings cannot replace the moving scans in the theorem.

### One moving scan plus one pinned scan can also fail

Here the extra control directions beyond all site fields are absent. On two qubits put $M=\lambda=1$. Let $P$ project onto the singlet and $Q=I-P$. For a sum $H$ of site fields, $PHP=0$ since both reduced singlet states are maximally mixed. With $s=u/t$, $h=1-s/4$, $A=P+hQ$, set
$$
 F=t^2 B,\qquad B=P+(1-s/2+5s^2/16)Q+AHA .
$$
After multiplication by $t^2$ this is a quadratic matrix in $u$, with $F(0)=I+H$. At $H=0$ the two scalar core branches are $t^2$ and $1-3u/2+13u^2/16$. The exterior adds $u^2/(2g)$.

* At $g=4$ the minima are $1/3$ and $2/5$. At $u=4/3$ one has $h=0$. The singlet remains the isolated ground level there with derivative unchanged, since $PHP=0$. Thus the same point stays stationary and $q=E$ throughout a small control patch. It remains the unique global minimum. The positive leading matrix coefficient gives uniform coercivity, the separated minimum excludes distant rivals by continuity, and the isolated branch keeps positive curvature nearby.
* At $g=1$ the $Q$ branch wins at zero controls. Turn on $H=\delta(Z_1+Z_2)$ for small positive $\delta$. The singlet decouples and the lowest triplet adds $-2\delta(1-3u/4)^2$. Its unique minimum is $u=4(1-2\delta)/(7-6\delta)$, moving with $\delta$. The level is simple there. The same stability argument gives an open neighbourhood in **all** fields. Direct differentiation gives $B_s=(h'/h)\{Q,B-sI\}$ with the braces denoting the anticommutator and $h'=-1/4$. For the normalised level $z$ at a stationary point, $z_s=t(z-s)$ from the force equation. Hence $(2(h'/h)\langle Q\rangle-t)(z-s)=0$. The first factor is negative nearby, so $z=s$ and $q=E$ on that whole patch.
* At $g=2$ on the same diagonal line, as $\delta$ decreases to zero the winning triplet has $u\to12/17$ and $E\to8/17$. Thus $q-E\to-2/17$.

This example permits unrestricted two-qubit output support. It tests the moving-scan assumption in the site-control version of the theorem.

## No uniform error bound from two precise scans

**PROVED.** Even for fixed finite dimension and fixed local support, two moving, gapped ground scans with residual uniformly tending to zero can leave an order-one error at another load. This holds even with bounds independent of the example index on every fixed real derivative on compact intervals. It does not impose a uniform complex analyticity radius with a common bound there, or a fixed number of coefficients in the field dependence.

Use $\lambda=1$ and take $c$ the ground energy of $X$ varying within $[0.9,1.1]$ with simple gap bounded below. For example centre a small patch at $M=1.2$, $H=-(0.2/n)\sum Z_j$, so $c=1$ at its centre. Let
$$
 F^A=(1-u)^2X+u^2 I/2,\qquad
 F^B=(1-3u/4)^2X+u^2 I/8.
$$
The scalar ground energy of a core $(1-au)^2 X+ku^2I$ plus its exterior at $b=0$ is minimised at $u=ac/(a^2 c+K)$, with value $c/(1+a^2c/K)$ where $K=k+1/(2g)$. Compare the two global minima.

| Load $g$ | Minimum using A | Minimum using B | Lower branch and displacement |
|---|---|---|---|
| 1 | $c/(1+c)$ | $c/(1+0.9c)$ | A at $c/(1+c)<0.53$ |
| 2 | $c/(1+4c/3)$ | $c/(1+1.5c)$ | B at $2c/(1+1.5c)>0.76$ |
| 1/2 | $c/(1+2c/3)$ | $c/(1+c/2)$ | A at $c/(c+1.5)<0.43$ |

Choose once a smooth weight $w$ between zero and one which is zero below 0.56 and one above 0.72. For instance integrate a positive smooth bump supported on the intervening interval and normalise its total integral to one. Use the same field rule at all three loads,
$$
 w_N=w * \big(\sqrt{N/\pi}\,e^{-N u^2}\big),\qquad
 F_N=(1-w_N) F^A+w_N F^B .
$$
The convolution is real analytic (the Gaussian integral continues to complex arguments by domination on compact sets). It preserves the range and bounds on every fixed derivative, by moving derivatives onto $w$. At $u=0$ both cores equal $X$. Both share a ground vector and their coefficients of $X$ are nonnegative. The total ground objective is exactly a convex combination of the two scalar objectives at each $u$.

For each load the gap between the two tabulated minimum values is uniformly positive on the stated compact $c$ interval. Outside a fixed small neighbourhood of the winning minimiser its own objective is also uniformly above its minimum by quadratic growth. The mixture inherits the smaller of these two lower margins. In those neighbourhoods, chosen a fixed positive distance from the transition interval, the mixture approaches the winning quadratic in $C^2$ with error $O(e^{-\alpha N})$ for some $\alpha>0$ by Gaussian tail bounds. Thus for large $N$ each global minimum is unique, interior and regular, with displacement and energy errors of that same order by positive curvature. The gaps there stay positive, and displacement ranges across the patch stay nonzero.

At $g=1,2$ the winning displacements give $u/g=E$ exactly in the limit. Both observed residuals therefore vanish exponentially. At the centre and $g=1/2$ the limits are
$$
 E\to 3/5,\qquad q\to4/5,\qquad q-E\to1/5 .
$$
For an exact comparison **at the same relaxed energy** take a second core $t^2 c_N$ with $c_N=E_N/(1-E_N/4)$, using the actual third-load energy $E_N$ of the first. This specifies the matched preparation, without changing its response law. Its charge is $E_N$, while the first differs by a quantity tending to $1/5$. Even on the measured $g=1$ clamp at the centre the gap factor tends to $1/4$ instead of $9/16$. With $w$ itself the two ground scans pass exactly, so merely smooth field dependence would also invalidate the exact theorem.

These are engineered rivals. They show why two-load agreement to finite precision cannot certify universality without quantitative restrictions on the device. The [finite calibration](TANGENT.md) addresses a specified low-order error family.

### Even checking the absolute energies does not certify another load

The measured absolute energies in the mixture example disagree with the ideal formula for known bare $c$. That gives an extra diagnostic. Here is a stricter case. Now take a smooth window equal to one on $[0.29,0.51]$, supported in $[0.20,0.58]$, with values in $[0,1]$. Smooth it again with the same Gaussian to give $w_N$. Use
$$
 F_N=t^2 X+u^2 w_N(u)I/16 .
$$
The term is an occupied local scalar energy and vanishes at $u=0$. At loads 1 and 2 the ideal minimisers $gc/(1+gc/2)$ for $0.9\le c\le1.1$ lie above 0.62. The perturbation is nonnegative and exponentially small there in $C^2$ on fixed neighbourhoods. The same comparison proves that the **absolute** energies and charges converge exponentially to the calibrated answers.

At load $1/2$ and $c=1$ the unperturbed objective is $4/5+(5/4)(u-2/5)^2$. Inside the plateau the limiting objective is $1-u+21u^2/16$. Its minimum at $8/21$ gives $E=17/21$, just $1/105$ above $4/5$. Outside the plateau the unperturbed excess is already at least $(5/4)(0.11)^2>1/105$. Thus the limiting minimum is unique and interior, and the same separation and curvature argument applies after smoothing. The limiting charge is $16/21$. The limiting error is $-1/21$ despite the arbitrarily precise absolute checks at both measured loads. The third load lies outside the sampled range. No such inference to an unvisited displacement band follows from finite accuracy within this class.
