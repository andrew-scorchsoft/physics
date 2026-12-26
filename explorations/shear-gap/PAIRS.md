# Two horizons in the same theory

**Claim 1.** There is one Einstein–Maxwell theory with a canonical neutral
scalar in AdS₄ and two smooth nonextremal planar solutions of that theory
with the same $M=Q=1$, zero scalar source, and exactly the two optimised
shear readings of Figure 53. Their areas differ by **more than 10.48
percentage points** of the common neutral reference. Both have
nonnegative homogeneous fixed-flux scalar form.

**Claim 2.** For any prescribed finite optical depth, there is such a theory
and a pair with distinct areas that agree in the entire optimised shear
work curve through that depth. They can also have the same chemical
potential and match the two Figure 53 readings. Here we give no uniform
lower bound on the difference in area. The theory and pair can depend
on the requested depth.

These are existence claims for engineered couplings with at least two
continuous field derivatives. No assertion of analyticity, global thermal
preference, stability at nonzero momentum, or a dual quantum theory.
The two constructions differ. In Claim 1 the chemical potentials differ.
The signs of the normalisable scalar coefficients distinguish the states
in both constructions. Neither pair is indistinguishable by all probes.

## Common construction

Use the notation, reconstruction and estimates in [LOWER.md](LOWER.md).
One obstruction is that gluing arbitrary reconstructions across $\phi=0$
can give incompatible derivatives. Another is that a change to the UV
profile can make the scalar form negative. We check both.

Keep $q$ of §1 there. Use
$\epsilon=2\cdot10^{-5}\sqrt h\,b_c^4$ and change only the formula for
$D'$ to

$$
D'=[d+(b_c-d)W(r/h)-10b_c\epsilon r^4] (1-P)+20\epsilon(2.5-r)P,
$$

where $W$ is smooth, nonincreasing, one up to $1/2$ and zero from 1
onwards. Both rectangles below have $b_c>d$. This changes $D$ by
$O(h+\epsilon)$ uniformly and leaves $D'>0$, $c>0$ up to $r=2$ for
sufficiently small widths. The change in $D'$ on the main step is
$O(\epsilon)$. All the limiting formulae and the positive exit margin
on the main step therefore persist, since $h/\epsilon\to0$ uniformly.

Use $b\phi_b=+2\sqrt u$ for one solution and $-2\sqrt u$ for the other.
Near zero $\phi=\pm\sqrt\epsilon\,r^2$ and

$$
Z^{-1}=3 e^{\phi^2/4}(1-10\phi^2),\qquad
U=-6-\phi^2+O(r^7).
$$

The factor $10 b_c$ in the profile is important. Using the same
coefficient instead on both branches would give different second
derivatives of the coupling at zero, since $b_c$ differs. Here $10 b_c$
exceeds 5 on both rectangles. The expansion for $U$ follows by substituting
$D=b_c r-2 b_c\epsilon r^5$ in the reconstruction. The expressions
are analytic in $r$ near zero, so the remainder has two field derivatives
tending to zero. The two halves give a single $C^2$ potential and a
single positive $C^2$ coupling. Monotonicity on each half makes both
single-valued. They can be extended beyond the sampled field intervals
by extending $U$ and $\log Z$ with matching two derivatives. Both
solutions have the same standard Dirichlet condition on $\chi/b$.
In particular $U_{\phi\phi}=-2+O(r^3)$ cancels the inverse-square
term in the Schrödinger potential at the boundary, as in G05.

### The part near the boundary

Before the main step $A'=cu'-uD'+rD''\le\epsilon(4r^3-20r^4)$,
including the narrow layer since $W'\le0$. This suffices for $r\ge1/2$.
For $0\le r\le1/2$ set $g=-2\epsilon r^4(1-2r)$. Then

$$
A'+g'\le-4\epsilon r^3,\qquad
g^2/K\le6B\epsilon r^6/f<4\epsilon r^3\quad(r>0),
$$

using $B<0.26$ and $f\ge1-B/8$. Completing the square as in LOWER §2
leaves the nonnegative integrand $(-A'-g'-g^2/K)\eta^2$ and zero
endpoint terms. This works on the form core and passes to its closure.
Every other interval has exactly the sign or step argument of LOWER §2.

## Claim 1. Widely separated areas

For the positive branch use the rectangle in LOWER §4. For the negative
branch take $d=0.4$ and

$$
|B-0.25818822331262|\le10^{-7},\qquad
|J-1.23189507501950|\le3\cdot10^{-7}.
$$

[lower.py](lower.py) checks both rectangles with the same integer
interval arithmetic. On each, the four faces have the same required
strict time signs, the limiting horizon has $r_h<2$, and the step
margin is positive. On the second rectangle the limiting area lies
strictly between 0.642822 and 0.642823. Choose one sufficiently small
positive $h$ for both families. Uniform convergence preserves these
bounds. Apply the two-dimensional intermediate value theorem separately
to fit each branch, then join the two halves of the couplings as above.
The area separation exceeds $0.747664-0.642823=0.104841$ of the
reference. Only $M,Q$ and the two work measurements are being fixed
here. The limiting horizon deficits $d$ are different.

## Claim 2. Agreement up to any prescribed finite depth

Start with the fitted high-area construction above, now copied with
opposite scalar sign and identical $D,q$. Let $R$ denote its horizon
in $r$. Choose $a<R$ beyond the main step exit, both reading radii
and the radius at the requested optical depth. This is possible since $f$ has a simple zero and $dz/dr=b_c/(qf)$.

Change only the negative branch. Keep $q$ and choose smooth functions
$w,v$ on $[0,2]$ vanishing up to $a$, with $w$ a nonnegative nonzero
bump strictly inside $(a,R)$, and $v=1$ near $R$. Change $D$ to

$$
\widetilde D=D+\alpha w+\beta v.
$$

For any $R'$ sufficiently near $R$ put $\beta=D(R)-D(R')$.
Then $\widetilde D(R')=D(R)$, which fixes the chemical potential since
$Q\mu=3D(R)$. Set

$$
\alpha=\frac{-f(R')-\beta\int_a^{R'}3Bt^2 v(t)/q(t)\,dt}
                  {\int_a^{R'}3Bt^2 w(t)/q(t)\,dt}.
$$

The denominator is positive. Direct integration gives
$\widetilde f(R')=0$. Both coefficients tend to zero as $R'\to R$.
On $[a,2]$ we had strict $D',c>0$ and
$A'\le\epsilon(4r^3-20r)<0$. These persist under a sufficiently
small $C^2$ change at fixed positive width. Thus the horizon remains
simple, the form stays nonnegative, and the gluing at zero is unchanged.
Pick $R'\ne R$. The area changes by the factor $(R/R')^2$.
All geometry through $a$ coincides, including the optical coordinate
and $\int b^2 dz$, which is exactly what the optimised shear experiment
reads. The temperatures differ because $C_h$ is fixed and $b_h$ changes.

## A measurement that separates the widely spaced pair

In Claim 1, ask how long the optimised shear pulse needs to reach the
work corresponding to $X=0.70$, between the two given settings.
The dimensionless half-duration lies in $(1.0978,1.0979)$ on the
larger-area branch and $(1.1098,1.1099)$ on the smaller-area branch
for sufficiently small widths. The last check in [lower.py](lower.py)
for the third setting evaluates the same time formula on each **whole**
rectangle, with the same tail bounds. Strict signs persist by the uniform
convergence in LOWER §3. This discriminates this pair only. Claim 2
explains why no preassigned finite list works throughout the class.
