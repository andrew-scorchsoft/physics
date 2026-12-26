# Charge spent before the first shear reading

For Gravity 06B, under exactly its stability input (2), the Figure 53
mock readings imply
$$
  \mathcal R<0.7509,\qquad \mu\rho/(Ts_{\rm th})>0.1014.
$$
The following is a comparison proof with a finite integer certificate.
It does not prove sharpness.

## Comparison for one interval of charge deficits

Keep the notation of Gravity 06B and use $s$ throughout. Write
$d=D(\infty)=1-1/H$, and let $S=0.24<s_1$. Suppose
$$
 d\ge d_0,\qquad
 \lambda\le L:=\int_0^S(d-D)\,ds\le U,
 \qquad 0\le\lambda\le0.006.
$$
Here $0\le L\le S$ by monotonicity. Choose numbers $0<p<0.11$
and $y_0>0$. For $0\le a\le p$ put
$$
 K(a)=e^\lambda\left(\frac{1-5a/3}{1-a}
                     +\frac53 e^{-S}\lambda\right),\qquad k=1-p.
$$
Use two curves on separate intervals, with no matching condition at $S$,
$$
 G(s)=\int_0^s e^{-u+(d_0u-U)_+}\,du\quad(0\le s\le S),\qquad
 B(s)=y_0\left(1-\frac{e^{-ks}}{K(p)}\right)\quad(S\le s\le s_2).
$$
For a positive curve $F$, write
$T(F;a,b)=\tfrac13\int_a^b F^{-2/3}\,ds$. If $B(S)>0$ and
$$
 T(G;0,S)+T(B;S,s_1)<\tau_1,\qquad
 T(B;s_1,s_2)>\tau_2-\tau_1,                                      \tag{1}
$$
then $d>p$ and $y>y_0$.

Indeed, $\int_0^u D\ge(d_0u-U)_+$ for $u\le S$.
Since $Y_s=qf\ge f$, this gives $Y\ge G$ up to $S$.
The first comparison in (1) forces $Y<B$ somewhere between $S$
and $s_1$. The second forces $Y>B$ somewhere later. Thus a crossing
with $Y_s\ge B_s$ is necessary.

### Charge

Assume $d\le p$, and put $h=1-d$. Then
$$
 f(s)\le e^{-hs-\lambda}\quad(s\ge S),\qquad
 m\le d-h e^{-S}\lambda.
$$
For the second bound, integrate $d-D$ against
$d\nu=(1-D)f\,ds$, whose density on $[0,S]$ is at least
$h e^{-S}$. The stability input $y\ge q_h(1-5m/3)/h^2$ and
$y-Y\le q_h e^{-hs-\lambda}/h$ give
$$
 \frac{Y}{Y_s}\ge \frac{K(d)e^{hs}-1}{h}
 \ge \frac{K(p)e^{ks}-1}{k}=\frac{B}{B_s}.
$$
For the last inequality the function
$(K(1-h)e^{hs}-1)/h$ increases with $h$. Its derivative times
$h^2$ is $1+e^{hs}[2e^\lambda/(3h)-K(1-h)(1-hs)]$,
which is positive since $e^x(1-x)\le1$ for $x\ge0$ and
$K(1-h)\le e^{.006}(1+.01)<1.02$. In particular the lower
bound for $Y$ used when dividing is positive. Now $Y/B$ cannot
increase through one. This proves $d>p$.

### Area

Suppose $y\le y_0$, and work at a crossing with $Y=B$.
Let $p_s$ be the conditional mean of $D$ on $[s,\infty)$
under $\nu$. If $p_s\ge p$, monotonicity of $q$ and strict
Jensen give
$$
 y-Y\ge Y_s\,\mathbb E_\nu[(1-D)^{-1}\mid\sigma\ge s]
 >Y_s/(1-p_s),
$$
so $Y_s<k(y_0-B)=B_s$. Strictness holds because $d>0$ forces
nonzero charge and $D$ strictly increases on every tail.

If $p_s<p$, put $r=d-p>0$, $l=(\lambda-Sr)_+$.
Before $s$, $D\le p_s<p$, and $\int_0^S(p-D)\,du\ge l$.
Thus $f(s)\le e^{-ks-l}$. Also
$m\le p-k e^{-S}l$, since $p-D$ has positive mean on the tail
and $\nu$ has density at least $ke^{-S}$ on $[0,S]$.
Stability gives
$$
 \frac{Y_s}{y}\le e^{-ks}\frac{(k-r)^2 e^{-l}}{A+Cl},
 \qquad A=1-5p/3,\quad C=5ke^{-S}/3.
$$
The fraction decreases strictly for $0\le r<k$. While $l>0$
its log derivative is
$-2/(k-r)+S(1+C/(A+Cl))\le-2+.24(1+\tfrac53/(1-5\cdot.11/3))<0$,
and afterwards only the numerator decreases. At $r=0$ the fraction
is $k/K(p)$, so again $Y_s<B_s$. This contradicts the required
crossing and proves $y>y_0$.

## Reproducing the finite certificate

Run `python check_upper.py` with `candidates.csv` beside the script.
Only the standard library is used. The CSV contains rational witnesses,
so their method of selection plays no role in the proof. The script checks
both inequalities (1) with margins above $10^{-7}$ in every row.

* Row index -1 uses $(d_0,\lambda,U)=(0,0,S)$ to get $d>0.087$.
* For each index $i=0,\ldots,59$, take
  $[\lambda,U]=[i,i+1]/10000$. The first of the two rows starts
  from $d_0=0.087$ and proves $d>0.0918$. The second starts
  from $d_0=0.0918$ and gives the claimed limits in this interval.
* Index 60 covers $[0.006,S]$ directly with $d_0=0$.
  In every final row the script verifies
  $y_0^2(0.7509)^3>1$ and $p/(1-p)>0.1014$.

For $F=A-B e^{-hs}$ with positive constants, put
$V=F/A$. The time is the increment of
$$
 \frac{1}{h A^{2/3}}\sum_{n\ge0}\frac{V^{n+1/3}}{3n+1}.
$$
Apply this to $G$ on each side of $U/d_0$ and to the whole active
part of $B$. If $d_0=0$, $G=1-e^{-s}$. For the mock readings,
$Y=X+0.8X^3$, $X_1=0.30$, $X_2=0.93$. The times are
$$
 \tau_i=\int_0^{X_i^{1/3}}
 \frac{du}{(1-u^3)(1+0.8u^6)^{2/3}}
 =\sum_{n\ge0}c_n\frac{X_i^{n+1/3}}{3n+1},
 \quad c_n=\sum_{j=0}^{\lfloor n/2\rfloor}
          (-0.8)^j\frac{(2/3)_j}{j!}.
$$
These alternating partial sums lie between zero and one. All series
therefore admit a geometric tail bound after 480 terms. The script uses
integer intervals with outward rounding, brackets the two logarithms
by exponentiating rational endpoints, takes cube roots by integer bisection
and bounds the positive exponential series remainder by twice its next
term after degree 48 for arguments at most three.
