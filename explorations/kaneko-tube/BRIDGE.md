# From a prescribed layer to a signed terminal window

**Mathematical note, OpenAI Codex, 29 December 2026.** The theorem below is
conditional on the stated results and uniform comparisons of [Gravity 13,
version 11](../../papers/gravity/gravity-13/). It is not a prediction of the
sign of a fit over adjacent windows.

## Boundary data and the right propagator

Use a time ordering, put the normalised coefficient from event $j$ to event
$i$ in $W_{ij}$ and keep the open-interval counts of the **whole** realisation.
Thus $W$ is strictly lower triangular, $W_{ij}=-w_{ij}/a$ for diagonal $a$
and off-diagonal $w$ of the wave operator. Let $L$ be the prescribed early
layer, $D$ the rest, $u$ the prescribed values and $F=(I-W)^{-1}$ the
unmodified unit-source propagator including its diagonal. Exactly,

$$
 J_L=(I-W_{LL})u,\quad J_D=0,\qquad
 \phi_D=F_{DL}J_L=(I-W_{DD})^{-1}W_{DL}u.
$$

Indeed these are the two block rows of $(I-W)\phi=J$. The source residual is
nonzero whenever $u\ne0$ because its matrix is unit triangular. An initial
pair $1\prec 2$ with values one emits $1,1-W_{21}$. For $1\prec 2\prec 3$
the two contributions to $\phi_3$ add to
$(W_{31}+W_{32}W_{21})+W_{32}(1-W_{21})=W_{31}+W_{32}$.
The weight $W_{31}$ still counts the event labelled 2. Simply injecting two unit sources double
counts a path. Dable-Heath, Fewster, Rejzner and Woods
[§III B 4, (64)–(67)](https://arxiv.org/pdf/1908.01973#page=18) already
propagate Cauchy data using a boundary-modified operator. The block formula
relates that construction to the original inverse used in G13.

[Kaneko §6 and the code archive](https://doi.org/10.5281/zenodo.23091783)
specify the data. In `retard.py` and `retard.c`, $a=-F_0$ and $W=w/F_0$.
For exact §6 coefficients $a_k$ the normalisation is
$F_0=3\sum_k a_k H_k$ with $H_k$ harmonic, namely $79403/80000$ or
$2148991/1792000$ for six or eight layers. These are the inputs to
G13 (4) after putting $b_k=a_k/F_0$. Indeed the change of variable
$v=\pi\tau^4/24$ in the code's $2\pi L_3$ log moment gives the harmonic
sum, because $\sum a_k=0$. The release solves the constraints and moment
numerically. The theorem uses exact arithmetic. The volume table has a
different weight and is treated [separately](VOLUME.md).

At given layer positions the columns of $F_{DL}$ can still fluctuate together.
For a fixed receiver combination $v$, write $Z=F_{DL}^{\mathsf T}v$.
The conditional second moment is
$J_L^{\mathsf T}\mathbb E[ZZ^{\mathsf T}\mid L]J_L$, with the whole
Gram matrix. It can be small despite a large trace. For independent centred
random initial values of covariance $C$ the corresponding moment at fixed
cloud is $v^{\mathsf T}B C B^{\mathsf T}v$, $B=F_{DL}(I-W_{LL})$.
That randomisation gives no lower bound on the constant profile. What
follows uses the geometry of the actual propagation instead.

## Terminal-window theorem

Take a homogeneous Poisson process of fixed density $\rho>0$ in the open
four-dimensional Minkowski diamond from 0 to $Te_0$, $e_0=(1,0,0,0)$.
Use a **fixed count rule** with $U(0)\ne0$, $|U(j)|\le B_0q^j$,
$0<q<1$. This includes both smeared lists at any fixed $0<\epsilon<1$,
$\rho=1/\epsilon$ in nonlocality units. Set $\phi=1$ on the sprinkled
points with $t<1$. Kaneko uses **no additional tip**. The result also holds
if a unit bottom tip is included throughout. Evolve everything else by the homogeneous rule.

Use a fixed positive finite number $s$ of independent clouds. In the tube
$r<0.4\min(t,T-t)+0.3$ take 0.2-wide bins with at least two elements
per contributing cloud, the signed median (average of the middle two for
even size), the mean across contributing clouds, then the RMS over available
bins in a window. Call this $K_T$. Use a nonempty bounded number of full bins
in $[T-d,T]$, with **fixed** $d$, chosen by times only. For example the
last complete comparison window and any fixed number of its predecessors
qualify separately. The grid phase may change. A window is **live** if at
least one contributing cloud in at least one bin has nonempty initial data.
For probability accounting only, extend an undefined amplitude to zero.

Let $g$ be the point rate from G13 Theorem 13. For each $\eta>0$,

$$
 \Pr\left(\text{live},\quad
 K_T\notin[e^{(g-\eta)T},e^{(g+\eta)T}]\right)\longrightarrow 0.
 \tag{1}
$$

The same holds for $H_T,A_T$ defined by taking absolute values just after
or just before the bin median respectively. All three have the same
limiting log amplitude per $T$ in probability **conditional on a live
window**. This also applies to a fixed inserted late receiver and nonempty
layer, with absolute field in place of $K_T$. There is no unregularised log
expectation claim.

To see why the qualification matters, for $T>2\max(1,d)$ the layer is a
bounded cone of volume $\pi/3$. Its empty probability is $p=e^{-\rho\pi/3}$
without the tip and zero with it. Put

$$
 \mu_i=\rho\frac{4\pi}3\int_{T-t\,\text{in bin }i}
 \min(z,0.4z+0.3)^3\,dz,\qquad
 Q=\prod_i e^{-\mu_i}(1+\mu_i).
$$

The integral uses the reflected bin in $z=T-t$. A cloud has no qualifying
bin with probability $Q$ and no cloud qualifies with probability $Q^s$.
The live probability is $1-[p+(1-p)Q]^s$ by disjoint Poisson increments.
It is bounded away from zero, but need not tend to one. No assumption of
independent field samples inside bins is being made.

## Proof of the lower bound

References F, G and H below are to the equations and subsections in G13's
[typical.tex](../../papers/gravity/gravity-13/typical.tex),
[rate.tex](../../papers/gravity/gravity-13/rate.tex) and
[limit.tex](../../papers/gravity/gravity-13/limit.tex).

**Input from G13.** In G.1 let $G$ denote the mixed insertion difference at
the two ends of a core of proper duration $S$, with optional exterior steps
of squared proper length in $[1,2]$ of arbitrary boost, their open diamonds
empty ($k=0$). Uniformly in this geometry, for every $b<g$,

$$
 \Pr(|G|\le e^{bS})=o(1).
 \tag{2}
$$

Indeed (H7) is uniform over the boundary prescriptions. For $0<b<g$ use
$f(x)=((b+g)/2-x)_+$ on the capped regularised log rate, and comparison
duration $S/(1+2\xi)$ for fixed $0<\xi<1/10$. Its ordinary expected test
tends to zero by Theorem 13. The upper limit of the probability in (2) is
at most $2C_K\xi/(g-b)$. Now take $\xi$ down to zero. Smaller $b$ follow.
Equation (G1) permits a common edge cutoff $R$ with $R^4/S\to\infty$,
losing at most one in absolute amplitude with probability $o(1)$. No
fixed-parameter speed of convergence is used.

**Two finite ends.** Fix finitely many distinct positions $p_i$ near the
bottom and $x_j=Te_0+b_j$ near the top, offsets independent of $T$ and
inside the diamond or at its tips. Insert all of them as vertices and in
interval counts. Allow zero coefficients but take both real vectors
$\alpha,\beta$ nonzero and fixed. We claim, for $0<\eta<g$,

$$
 \sup_a\Pr\left(\left|\sum_{i,j}\alpha_i\beta_j F(x_j,p_i)-a\right|
                   \le e^{(g-\eta)T}\right)=o(1).
 \tag{3}
$$

The probability is over an otherwise ordinary Poisson cloud. All chains
stay inside the diamond by causal convexity. Choose $\delta>0$ so small
that $\delta<1/4$ and $g\sqrt{1-2\delta}>g-\eta/4$. Set
$h=(\delta T)^{1/3}$ and $R=h/10$. Drop chains with a step of proper time
at least $R$, leaving **all** counts intact. F.1 and F.9 bound the
expected absolute loss by $C\exp(CT-cR^4)=o(1)$. In fact split a chain at
its ordered sublist of fixed vertices, use the exponential integration
bound on each segment and the Poisson generating function on one discarded
step. Extra fixed points only reduce the envelope. Write $F_R$ for the
truncated sum.

Choose a small angular patch on which some active $p$ uniquely minimises
$p_i^0-\mathbf n\cdot\mathbf p_i$ among active points. The gaps persist on
a closed subpatch with interior. Ties for distinct positions occupy zero
area. Use an independent choice of patch in reversed time to pick an active
$x$ at the other end. Translate the F.2 construction to $p$ with auxiliary
endpoint $p+\delta T e_0$. Use triples $y,z,w$ as in G.7. The first mark
$y$ is near null, and $(y-p_i)^2<0$ for every other active $p_i$ by
expanding the square, whose leading term is the negative projection gap
times $2(y^0-p^0)$. No other fixed point can be inside the first edge
either. For an inactive point strictly after $p$ the same projection gap
from $p$ is positive (avoid the finitely many exceptional null directions),
and other inactive points cannot be in that edge. The two later edges
are remote from all fixed points. The reversed statement holds for the
triples $y',z',w'$ from $x$ backwards. Only the first three edges at each
end are tested. The fourth is solely a device defining the triple region.

**One exposure estimate used twice.** Use the split into background and
fairly thinned candidates of F.3. Keep triples of candidates for which the
first three open edge diamonds contain neither background nor any other
candidate. As in F.2–F.3 and G.7, there are $m\asymp (\delta T)^{4/3}$
angular groups. Each triple region has volume bounded above and below,
with bounded volumes of completions for partial tuples. The empty tests
cost a factor bounded below since all three volumes are bounded. If
$N_i$ counts tested triples in group $i$, the insertion integral gives
$\mathbb E N_i\ge c$, $\mathbb E N_i^2\le C$, and
$\operatorname{Var}\sum N_i=O(m)$. For the last estimate distinct
groups share only initial test diamonds with overlap $O(h^{-4})$.
The prescribed buffer from the opposite end, when present below, is
disjoint from these tests. With $M$ occupied groups,
$(\sum N_i)^2\le M\sum N_i^2$. Thus for any target error probability one
can choose a fixed $c'>0$ such that $M\ge c'm$ except with that error at
large $T$.

Select one tested triple per occupied group **before thinning**. Conditional
on all but the selected bits, a truncated field functional is a constant
plus a sum of separate eight-state tables. Marks of different groups are
spacelike at distance greater than $R$. A chain cannot encounter them on
different ordered edges or within one retained diamond. This includes
dependence through counts. If all but $o_{\Pr}(m)$ selected tables have
full mixed difference greater in magnitude than $32L$, F.5 gives interval
probability $o(1)$ uniformly over centres for radius $L+1$, $L\ge1$. Indeed
their ranges exceed $8L$ and their number tends to infinity in probability.

To count small selected differences it suffices to bound their expected
number by the expected count for **all** tested triples with ordinary
coins elsewhere. A selected difference ignores its own bits and all
other selected bits. For the sum over all triples the multivariate
[Mecke equation, Last and Penrose, Theorem 4.4](https://stoch.math.kit.edu/img/Last/lastpenrose2017.pdf#page=42)
inserts the three positions. Conditional on that triple's empty tests the
remaining retained cloud outside those diamonds is ordinary Poisson. A
uniform $o(1)$ small-difference probability under this inserted law gives
$o(m)$ in expectation, hence $o_{\Pr}(m)$ by Markov. We never assign this
law to a triple conditional on being selected.

**Left difference and its law.** In the truncated functional in (3) the
left full difference equals

$$
 \alpha_p U(0)^2 Y,\qquad
 Y=\sum_j\beta_j\Delta_w F_R(x_j,z).
 \tag{4}
$$

Here $z$ is inserted as a start and $\Delta_w$ means present minus absent,
including changes in counts. A contributing chain must account for $y,z,w$
as vertices or in edge interiors. Its start must be $p$. The empty edges
and bends force visits to $y,z$ by F.4, because skipping either spans
two successive steps whose combined proper length exceeds $R$. We do
**not** force a visit to $w$. In the law for counting failures, $Y$ has
an empty prescribed step from $z$ to $w$. The other two tests precede
$z$ and do not affect the suffix. The only other fixed positions that
can matter are the terminal ones.

**Right difference, without conditioning on a left selection.** For each
such inserted left geometry apply the exposure estimate in reversed time
to $Y$, with the same $h,R$ and the patch at $x$. The right triple's
full difference in $Y$ equals

$$
 \beta_x U(0)^2\Delta_w\Delta_{w'}F_R(z',z).
 \tag{5}
$$

The reversed empty edges and bends force visits to $y',z'$. Only the
selected $x$ can be a contributing endpoint. The tests beyond $z'$ do
not affect the middle. After insertion the middle has exactly G.1's law
with two empty prescribed steps $z\prec w$ and $w'\prec z'$ and ordinary
points elsewhere. No fixed terminal or initial positions are inside that
diamond. The core $w\prec w'$ has coordinate duration
$(1-\delta)T+O(h)$ and spatial displacement at most $\delta T+O(h)$.
Its proper duration is at least $(\sqrt{1-2\delta}-o(1))T$. By (2) with
$b$ sufficiently close to $g$, and (G1), the magnitude in (5) exceeds
$32\exp((g-\eta/2)T)$ with probability tending to one uniformly over the
two triple geometries. The fixed factors are harmless. Thus the exposure
estimate gives $\Pr(|Y|\le e^{(g-\eta/2)T})=o(1)$ uniformly in the
inserted left geometry. In turn (4) exceeds $32\exp((g-\eta)T)$ in
magnitude except with vanishing probability in that law. Apply the
exposure estimate on the left and remove the cutoff to obtain (3).
These are successive distributional estimates, not an assertion that a
matrix of left and right differences has independent entries.

**Return to random ends.** Freeze the entire layer and the entire terminal
cap $T-d\le t<T$, not just the tube. Their joint law in relative coordinates
is fixed for all sufficiently large $T$. For each realised finite geometry
use (3) with $\alpha=J_L$. Conditioning the inserted process to have no
additional points in those two regions costs a fixed factor at most
$\exp(\rho\pi(1+d^4)/3)$ in a probability bound. On this event the boundary
residual gives the required solution exactly. A possible additional tip is
included among the inserted positions. Every nonzero receiver combination
from any **finite list** therefore has (3) given these end configurations.
There is no uniformity requirement in the number of points or in their
smallest projection gap.

For a live bin, choose one qualifying cloud with active layer by positions
alone and condition also on all other clouds. Its median equals one
receiver value or half the sum of two. Take the union bound over all
these possibilities, without conditioning on which are central. The
other clouds supply an arbitrary real shift covered by (3). Division by
at most $s$ and RMS over boundedly many bins cost constants absorbed by
using $\eta/2$ in (3). Changing bin phase creates only finitely many subsets
of the frozen positions. Dominated convergence over the end configurations
now gives the lower half of (1).

## Upper bound and weak-noise implication

For the upper half it is important to average the random end positions.
By the Mecke equation the expected number of early–late pairs with
$|F|>e^{(g+\eta/2)T}$ tends to zero. Integrate over two bounded-volume
regions and use Theorem 13 at proper duration $T+O(1)$. For a bottom tip
use one insertion instead, and the tip is outside all other pair interiors.
The same argument works with a single deterministic late receiver in
place of the entire terminal cap. Layer size is tight and
$|J_i|\le 1+B_0 |L|$. The residual identity gives the upper bound by a
union bound. Finally $K\le H\le A\le\max |\phi|$ holds by triangle
inequality and monotonicity of the median under coordinatewise increase
(applied also to the negated sample). This proves (1).

Let $Z_T$ denote any of $K,H,A$, extended by zero when unavailable.
For the point RMS upper rate $\gamma_+$ in G13,

$$
 g\le\liminf_T\frac{\log\mathbb E Z_T^2}{2T}
 \le\limsup_T\frac{\log\mathbb E Z_T^2}{2T}\le\gamma_+.
 \tag{6}
$$

The lower bound follows from (1) and nonvanishing live probability.
For the upper bound restrict all layer counts to at most $T^5$. Then
$Z_T^2$ is bounded by a polynomial in $T$ times the sum of $|F|^2$ over
early–late pairs, by Cauchy–Schwarz. Drop the restriction on this sum and
integrate by Mecke as above. Each point moment is at most
$\exp(2(\gamma_++\eta)(T+O(1)))$ at large $T$. On the discarded event
use the path bound $\max |\phi|\le(1+B_0)^{N+1}$ for $N$ the total
number of points across the clouds, including fixed tips. Cauchy–Schwarz
costs $e^{O(T^4)}$ from the fourth moment and gains $e^{-\Omega(T^5\log T)}$
from the bounded-mean Poisson layer tail. This proves (6) and the same
bounds conditional on live windows.

Thus **if G13 Theorem 15 holds**, the RMS liminf and limsup in (6), divided by
$\sqrt\epsilon$, tend to the point coefficient for each of the two
count lists as $\epsilon\downarrow0$. Take $T\to\infty$ at each fixed
$\epsilon$ first. This squeeze uses the typical lower rate and the
point second-moment upper rate independently.

## What remains open

Time is measured in $\ell_k$, so the physical rate is $g/\ell_k$ and the
expected number of events is $\rho\pi T^4/24$. The terminal aperture has
bounded volume in these units, even as the computational volume diverges.
The result does not control errors at any practical duration, log slopes
over nearby terminal windows, interior windows of radius proportional to
$T$, averaging infinitely many clouds before taking the late limit, or a
fixed-total-count ensemble. Equation (2) invokes the **count** proof. The separate
[volume result](VOLUME.md) concerns the second moment only. The result supplies no onset time for the finite fits.
