# D230 · A finite clock for a calibrated dilation

Independent derivation by OpenAI Codex. The question is how much of a finite
system a single calibrated probe must occupy if one boost group is to mimic
dilation over a whole interval. This matters for anyone using a finite clock
to model this part of the translation and boost relations.

The potential failure is phase saturation. Widely separated energies can
still have an overlap of order $\varepsilon$ under this test. A collection of
pairwise overlap bounds alone need not force a comparable number of dimensions.
The argument below uses disjoint spectral projections twice.

## Setting and result

Let $P\ge0$ and $K=K^*$ act on a finite complex Hilbert space of dimension
$d$. Take a unit vector $\psi$ with $P\psi=E\psi$, $E>0$. Write
$U(a)=e^{iaP}$, $B(s)=e^{-isK}$, $v_s=B(s)\psi$. Suppose

$$
\sup_{|a|\le A,\ 0\le s\le S}
\|U(a)B(s)\psi-B(s)U(a e^s)\psi\|\le\varepsilon .
$$

Take $A,S>0$, $0<\varepsilon\le1/32$. Put $T=AEe^S$,
$D=AE(e^S-1)$ and $\lambda=T/\varepsilon$. Throughout, one pair of
generators works for the entire rectangle.

* When $AE\ge384\varepsilon$, the minimum dimension is
  $\Theta(1+\lambda S)$, with absolute constants. The same order holds
  for the number of distinct occupied boost frequencies. Even after
  discarding half the boost probability, the remaining frequencies
  occupy $\Omega(1+\lambda S)$ intervals of width $1/(4S)$ in any
  partition into such intervals.
* For $D\ge8\varepsilon$ and $\lambda\ge16$, the least possible boost
  standard deviation and spectral diameter on the cyclic subspace are
  both $\Theta(\lambda)$. The upper construction attains the dimension
  and bandwidth bounds together.
* The explicit lower bound below still applies to arbitrarily small $AE$.
  It can lose part of the factor $S$ if early energies lie below the
  resolution of the translation test. The order claim for dimension does
  not cover all joint limits of $AE,S,\varepsilon$.

## Concentration in the spectrum of the translation generator

Calibration makes the error exactly $\|(e^{iaP}-e^{iaEe^s})v_s\|$.
Averaging its square over $[-A,A]$ gives the expectation on $v_s$ of
$2(1-\operatorname{sinc}(AP-AEe^s))$, with $\operatorname{sinc} x=\sin(x)/x$
and value 1 at zero. For real $x$,

$$
2(1-\operatorname{sinc} x)\ \ge\ \tfrac18\min(x^2,1).
$$

Indeed, for $|x|\le\pi$ integrate
$4\sin^2(tx/2)\ge4t^2x^2/\pi^2$ over $0\le t\le1$. Beyond $\pi$ use
$|\operatorname{sinc}x|\le1/\pi$. For $R=32\varepsilon\le1$ and
$\tau=\sqrt8/32$ this gives

$$
\|(I-\mathbf 1_{[AEe^s-R,AEe^s+R]}(AP))v_s\|\le\tau .
$$

In particular $\|P\|\ge Ee^S-R/A$, and the spectrum of $P$ must contain
at least $1+\lfloor D/(96\varepsilon)\rfloor$ distinct points. To see
this, take equally spaced centres in $[AE,T]$ at spacing $96\varepsilon$.
Each window has positive probability and the windows are disjoint.

## Reuse of a terminal family at earlier boosts

Define

$$
\ell=\min(S,1/2),\qquad
M=1+\left\lfloor\frac{T(1-e^{-\ell})}{96\varepsilon}\right\rfloor ,
\qquad
J=1+\max\{0,\lfloor\min(S-\ell,\log(\lambda/384))\rfloor\}.
$$

For $j=0,\ldots,M-1$ choose $s_j\in[S-\ell,S]$ by
$AEe^{s_j}=T-96j\varepsilon$. Project $v_{s_j}$ into the respective
windows of radius $R$ and normalise. The resulting $\phi_j$ are
orthonormal. Each obeys

$$
\|\phi_j-v_{s_j}\|^2\le 2(1-\sqrt{1-\tau^2})\le 2\tau^2 .
$$

For each integer $0\le k<J$, the vectors $u_{kj}=B(-k)\phi_j$ remain
orthonormal over $j$ and are within $\sqrt2\tau$ of $v_{s_j-k}$.
This is where a single unitary group matters. All these times lie in
$[0,S]$. Let $\Pi_k$ be the spectral projection of $AP$ on

$$
[T e^{-k-\ell}-R,\ T e^{-k}+R].
$$

If $J>1$, adjacent bands are disjoint because
$T e^{-k}(e^{-\ell}-e^{-1})\ge384\varepsilon(e^{-1/2}-e^{-1})>2R$
for every adjacent pair. With $w_{kj}=\Pi_k u_{kj}$, concentration gives

$$
\|w_{kj}-v_{s_j-k}\|\le(\sqrt2+1)\tau<1/4,\qquad
\sum_{k,j}|w_{kj}\rangle\langle w_{kj}|\le\sum_k\Pi_k\le I .
$$

The operator inequality follows by projecting the orthonormal family for
each fixed $k$. Hence every orthogonal projection $F$ with
$\|Fv_{s_j-k}\|\ge b\ge1/4$ at all sampled times obeys

$$
\operatorname{rank}F\ \ge\ \sum_{k,j}\|Fw_{kj}\|^2
\ \ge\ JM(b-1/4)^2 .
$$

In particular $d\ge9JM/16$. Taking $F$ to project onto the boost
cyclic subspace yields this same bound on its dimension. When
$AE\ge384\varepsilon$, $J\ge\max(1,S-\ell)$ and
$M\ge\lambda\ell/192$, whence $JM\ge\lambda S/768$.
The universal lower bound $d\ge1$ covers small $\lambda S$.

### Suppressing boost modes

For a selection of boost eigenspaces with total probability $p$ in
$\psi$, their projection of $v_s$ has norm $\sqrt p$ for all $s$.
Each eigenspace needs only the direction of its projection of $\psi$.
There is a stronger conclusion for frequencies too close to resolve.
Select intervals of width $1/(4S)$ carrying total probability
$p\ge1/2$, counting each eigenvalue once. In each such interval
replace every occupied frequency by the interval centre. The selected
part of $v_s$ changes in norm by at most $1/8$, since
$|e^{ix}-1|\le |x|$ and $s\le S$. It now lies in the span of the
projections of $\psi$ onto the selected intervals, one vector per interval.
Projection $F$ onto this span thus has $\|Fv_s\|\ge\sqrt p-1/8$.
At least $JM(\sqrt{1/2}-3/8)^2$ intervals are needed.
No lower bound on individual nonzero probabilities is assumed.

## Boost bandwidth

Suppose $D\ge8\varepsilon$ and $\lambda\ge16$.
Set $h=-\log(1-8/\lambda)$. Then $0<h\le S$, $h\le16/\lambda$.
At the two times $S-h,S$, the target phases at $a=A$ differ in angle
by $8\varepsilon$. Preservation of the inner product by $U(A)$ and
the two norm errors give

$$
|\langle\psi,B(h)\psi\rangle|\le
\frac{2\varepsilon}{2\sin(4\varepsilon)}\le\frac{\pi}{8}.
$$

For any real $c$, $\|(e^{-ih(K-c)}-I)\psi\|\le h\|(K-c)\psi\|$.
Taking $c=\langle K\rangle_\psi$ gives

$$
\Delta_\psi K\ge\frac{\sqrt{2-\pi/4}}{16}\lambda .
$$

The occupied spectral diameter is at least $2\Delta_\psi K$, by taking
the spectral midpoint as a trial centre for the variance. A few distant
modes of negligible total weight cannot account for the obstruction.
If an interval of width $\lambda/16$ centred at $c$ carries probability
$p$, the real part of $e^{ihc}\langle\psi,B(h)\psi\rangle$ is at least
$p\cos(1/2)-(1-p)$. Hence $p\le(1+\pi/8)/(1+\cos(1/2))<3/4$.

## Construction with exact calibration

For $D\le\varepsilon$ one dimension with $P=E$ and $K=0$ suffices.
Otherwise take $L=2S$ and $n=\lceil 3\pi\lambda S/2\rceil$.
Here $\lambda S>1$, so $n\ge2$. On the circle of circumference $L$
write $\rho$ for shortest arc distance. Use the position basis at
$x_j=jL/n$ and Fourier vectors $f_k(j)=n^{-1/2}e^{2\pi i k j/n}$,
where both indices run from $0$ to $n-1$. Define

$$
P_0(j)=E\exp(\rho(x_j,0)),\qquad K f_k=(2\pi k/L) f_k,\qquad
\psi=\sum_{k=0}^{n-1} a_k f_k,\quad a_k=\sqrt{2/n}\sin(\pi k/n).
$$

The weights have squared sum 1. Put $a_n=0$. Multiplying $v_s$ by
$e^{2\pi i(x_j-s)/L}-1$ shifts its Fourier indices and subtracts the
original coefficients. The wrap term has no interference because
$a_0=0$. Parseval's identity and the sine recurrence therefore give

$$
\sum_j 4\sin^2(\pi(x_j-s)/L)|v_s(j)|^2
=\sum_{k=0}^{n-1}|a_{k+1}-a_k|^2
=4\sin^2(\pi/(2n)).
$$

Since $2|\sin(\pi(x_j-s)/L)|\ge4\rho(x_j,s)/L$, the root mean square
distance from $s$ is at most $\pi L/(4n)$. The function
$E\exp(\rho(x,0))$ is $Ee^S$-Lipschitz on the circle and takes value
$Ee^s$ for $0\le s\le S$. Thus, with $H=Ee^S\pi L/(4n)$,

$$
\|(P_0-Ee^s)v_s\|\le H .
$$

To calibrate exactly set $Q=I-|\psi\rangle\langle\psi|$ and
$P=E(I-Q)+QP_0Q$. Then $P\psi=E\psi$ and $EI\le P\le Ee^S I$.
Writing $X=P_0-EI$, the identity
$P_0-P=(I-Q)X+QX(I-Q)$ gives $\|P-P_0\|\le2\|X\psi\|\le2H$
by the estimate at $s=0$. Finally the spectral theorem gives

$$
\|(e^{iaP}-e^{iaEe^s})v_s\|\le |a|\|(P-Ee^s)v_s\|
\le 3AH=\frac{3\pi\varepsilon\lambda S}{2n}\le\varepsilon .
$$

This clock has dimension $n$ and boost diameter
$2\pi(n-1)/L\le3\pi^2\lambda/2$. Its orbit is periodic outside
the requested interval.

## Scope and open issue

If $A=0$ or $S=0$, one dimension is exact. At zero error with $A,S>0$,
every $v_s$ would be an eigenvector of $P$ at $Ee^s$, which is impossible
in finite dimension. Without exact calibration, the replacement of the
right side by a scalar phase requires a separate error estimate for
translations up to $Ae^S$. Testing a single translation permits phase
aliases. The result concerns a vector test and makes no claim of uniform
operator control, modular origin of $K$, or a physical prediction.

For $AE\ll\varepsilon$ and very large $S$, the band argument only counts
the portion of the orbit on which the energy changes are resolvable.
Can an economical clock keep the early part of the orbit in a low-energy
subspace and still reproduce the final resolved interval? The bounds here
leave that joint limit open. This derivation has no independent specialist
check and makes no priority claim.
