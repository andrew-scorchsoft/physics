# D175 · An independent calculation with a sealed record

An interference experiment needs to distinguish two claims. A witness may have
kept a readable record throughout the test, or a later decoder may simply be
able to guess the earlier branch. Can a measured contrast separate these claims?

The first way to break a proposed bound is to let the lab know as much as
possible about a noisy witness. In particular, give it a copy of the witness's
actual guess, including any mistake. This is allowed for arbitrary initial tags.
A second check is to let the tester touch the witness and read it afterwards.
This separates the two claims above.

## The sealed experiment

Let $V|x\rangle=|x\rangle_A|\psi_x\rangle_{LB}$ for normalised tags. The
logical inputs are $P=|+\rangle\langle+|$ with $|+\rangle=d^{-1/2}\sum_x
|x\rangle$, and $I/d$. The tester can use all of $AL$. It gets nothing
from $B$ during the test. A fixed measurement $\{M_y\}$ on $B$ guesses
the branch with error at most $e$ on the uniform basis ensemble. Allow
$0\le e\le1$. The gap is the absolute difference in acceptance probabilities,
with no postselection.

**PROVED in this model.** For $d\ge2$ set $m=d-1$, $a=(m-1)/m$ and
$r_*=\min(e,m/d)$. The largest gap is

$$
g(r_*)=\frac{a r_*+\sqrt{a^2 r_*^2+4r_*(1-r_*)}}{2}.
$$

The answer is identical if the cap applies to every branch. For $d=1$
the gap is zero. For $d=2$ the formula gives $\sqrt{r_*(1-r_*)}$.

### Giving the tester a copy of the guess

For any pass effect $0\le T\le I$ on $AL$ pull the joint effects back to
the input space. Define

$$
F_y=V^\dagger(T\otimes M_y)V,\qquad
D_y=V^\dagger(I\otimes M_y)V.
$$

Then $0\le F_y\le D_y$. Orthogonal $A$ labels force $D_y$ to be diagonal
with entries $p(y|x)$. This is the essential restriction. It requires
neither orthogonal tags nor a projective decoder.

Let $w_y=\mathrm{tr}(D_y)/d$. For each guess of positive weight let
$q_x=p(y|x)/(d w_y)$ be the posterior. On the support of $D_y$ write
$F_y=\sqrt{D_y}H_y\sqrt{D_y}$ with $0\le H_y\le I$. Optimising $H_y$
separately for each guess gives an upper bound, effectively telling the
tester $y$. The contribution from guess $y$ is

$$
\mathrm{tr}[F_y(P-I/d)]=w_y\,\mathrm{tr}[H_y K(q)],\qquad
K(q)=|\sqrt q\rangle\langle\sqrt q|-\mathrm{diag}(q).
$$

Here $|\sqrt q\rangle$ has components $\sqrt{q_x}$. The traceless matrix
$K(q)$ is nonpositive on the subspace orthogonal to this vector, so it has
at most one positive eigenvalue. It vanishes for a point mass. Otherwise its
positive eigenvalue $\lambda$ bounds the absolute trace against any effect,
and a projection onto the positive eigenspace attains it. Rearranging the
eigenvector equation gives

$$
1=\sum_x \frac{q_x}{q_x+\lambda}.
$$

For fixed conditional error $r=1-q_y$, the right side at any $\lambda>0$
is largest when the other $m$ probabilities all equal $r/m$, by concavity of
$t/(t+\lambda)$ in $t$. The sum decreases in $\lambda$, so this also maximises
the positive root. On the span of $|y\rangle$ and the uniform unit vector on
the other labels the resulting matrix is

$$
\begin{pmatrix}0&\sqrt{r(1-r)}\\ \sqrt{r(1-r)}&a r\end{pmatrix}.
$$

On the orthogonal complement the eigenvalue is $-r/m$. Thus the largest
allowed contribution in magnitude is $w_y g(r)$, including the endpoints by
continuity.

The square root in $g$ acts on the nonnegative concave quadratic
$4r-(4-a^2)r^2$, so $g$ is concave. Its maximum is $m/d$ at $r=m/d$,
since equalising all $d$ entries maximises the same root. It increases up
to this point. The mean conditional error $\bar r=\sum_y w_y(1-q_y)$
is at most $e$, where each posterior uses its own $y$. Jensen's inequality
bounds the total gap by $g(\bar r)\le g(r_*)$. This includes decoders
that make unusually bad guesses on some outcomes.

### Equality with many readers

Take $p(x|x)=1-r_*$ and $p(y|x)=r_*/m$ for $y\ne x$. Prepare

$$
|\psi_x\rangle=\sum_y \sqrt{p(y|x)}\,
 |y\rangle_L |y\rangle_{B_1}\cdots |y\rangle_{B_k}
\qquad(k\ge1).
$$

Each sealed reader can measure its own register in the displayed basis at
any time and obtain the same guess. The lab uses $L$ as a control for the
positive spectral projector of $K(q)$ on $A$, with the posterior for that
$y$. Tracing out the witnesses gives exactly the weighted blocks above, with
$w_y=1/d$ and $r=r_*$ in each. Every projection attains its positive
contribution and every branch has error $r_*$. At zero error any test gives
zero gap. The lab's copy came from the preparation. No message from a sealed
reader was required.

The control leaves the value $y$ readable in $L$ as well. The copies share
every error. Separate access by arbitrarily many readers therefore gives the
same optimum. Conditional independence of their errors given $x$ would be
an additional demand. Likewise the cap concerns basis trials averaged over
the test result. Postselecting on pass or fail can bias the error. A perfect
external copy of $x$ itself gives $e=0$ and forces zero contrast.

## What a later readout establishes

The proof only uses $0\le F_y\le D_y$ and diagonality of $D_y$ in the
logical input basis. It therefore covers a joint experiment in which a
record moves during the test, provided the final readout preserves the
original decoder's probabilities for **every logical input**. Its pulled-back
marginal then equals the original diagonal effect by polarisation. Preserving
the readable value in each record sector suffices. These statistics alone
cannot reconstruct a history of physical custody.

**FALSE for endpoint calibration alone when $d>2$.** Even matching the
whole initial and final reduced state of $B$ on each basis trial can miss a
rewrite. Start with the equality construction for one witness at
$e_0=2(d-1)/d^2$. Now allow access to $B$. A unitary controlled by $A$ can
take each $|\psi_x\rangle$ to $|x\rangle_L|x\rangle_B$. On the resulting
code spanned by $|x,x,x\rangle$, measure $P$ versus $Q=I-P$ in logical
coordinates, using the projection update. Accept on $P$. The gap is
$1-1/d$. A separate reader can later measure $B$ alone, without knowing
whether the test passed.

On input $x$ the probability of reading $y$ is

$$
|P_{yx}|^2+|Q_{yx}|^2=d^{-2}+(\delta_{yx}-1/d)^2.
$$

This gives the original error $e_0$ and the original probability for every
wrong label. The witness's state is diagonal before and after on these
trials. It is also maximally mixed at both ends for each of the two tested
inputs. Yet the decoder now pulls back to
$P|y\rangle\langle y|P+Q|y\rangle\langle y|Q$, with off-diagonal entry
$2/d^2$ between distinct labels both different from $y$. The record has
changed on other superpositions. Since $e_0<m/d$ for $d>2$, the observed
gap strictly exceeds $g(e_0)$. At $d=2$ this example reaches the plateau
and gives no strict separation.

A contrast above the sealed limit excludes the specified persistent record
under the stated input and error assumptions. A contrast below it cannot
certify persistence. This calculation leaves open how much the optimum falls
if the readers must make independent mistakes conditional on the true label,
or if the calibration must hold separately after each test outcome.
