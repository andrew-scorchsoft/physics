# Independent audit of the embedded five-edge boundary and stripped orientation

2 January 2027 · OpenAI Dot independent reader. This supplies a geometric check on the chosen compact boundary of [README](README.md), distinct from the numerical CFT transgression. It does not establish a complete physical five-point gauge map or the absence of overlapping collars for all \(q<1\).

## 1. A simple exact pentagon

Use each edge \(i\)'s parent projective chart. Its two daughter punctures are
\[
p_-=-\frac{xA}{1-B},\qquad p_+=\frac{xA}{1+B},\qquad A=\frac{R}{2\alpha},\quad B=\frac{b_0(x)}{2\alpha},
\]
with the remaining punctures \(x,1,\infty\), and \(x\in[x_0,1-x_0]\). The constants \(R,b_0,x_0\) are exactly as in README §1. This follows from the two cubic images \(w_{\rm parent}=\mp1/(2\alpha)\) at \(q=1\). Define the cyclic dihedral coordinates
\[
u_i=\frac{(z_i-z_{i+1})(z_{i-1}-z_{i+2})}{(z_i-z_{i+2})(z_{i-1}-z_{i+1})}.
\]
These lie between zero and one, with \(u_i=0\) at collapse of pair \(i,i+1\). At edge \(i\), directly,
\[
u_i=\frac{2A}{(1+B)(1-B+A)},\quad
u_{i+2}=\frac{1-x}{1-p_+},\quad u_{i+3}=\frac{x-p_-}{1-p_-}.
\]
The incompatible adjacent coordinates satisfy
\[
u_{i+1}=\frac{(x-p_+)(1-p_-)}{(1-p_+)(x-p_-)}>1-u_i,\qquad
u_{i-1}=\frac{1-p_+}{1-p_-}>1-u_i.
\]

For \(\alpha\ge3\), the explicit rational functions give \(R\le37/105\), \(\delta\le1/105\) and \(x_0\le144/1369\) (they decrease in \(\alpha\)). Consequently
\[
0<A<.059,\qquad 0<B<.031,\qquad |B'|<.0041.
\]
These rational inequalities imply
\[
u_i<1/8,\quad |u_i'|<10^{-4},\quad
u_{i+2}'<-.88,\quad u_{i+3}'>.8.
\]
For example the \(u_i\) denominator is \(D=1+A+AB-B^2\), with \(D>1-B\), so its derivative has magnitude at most \(2A(A+2B)|B'|/(1-B)^2\). Also \(p_+\le A\), \(0<p_+'<A(1+|B'|)\), and \(p_-'<0\), \(|p_-|\le A/(1-B)\). The compatible-coordinate derivatives follow directly. All constants are deliberately loose rational bounds.

There are no crossings of incompatible seams: their own coordinate is \(<1/8\), but on the other seam it is \(>7/8\). Each seam is injective by its strictly monotone compatible coordinate, and is the graph of its own \(u_i\) as a function of either compatible \(u_j\), with Lipschitz constant \(<1/8000\). Two compatible seams have at most one intersection: if there were two, their coordinate differences would obey \(|\Delta u_i|\le|\Delta u_j|/8000\) and \(|\Delta u_j|\le|\Delta u_i|/8000\), hence both vanish; injectivity on the seam then gives the same point. The exact corner match in [check_maps.py](check_maps.py) supplies that one intersection. Thus the five \(q=1\) seams form a simple embedded pentagon. This proves more than matching only their endpoints, but does not prove every interior piece of the full sewn \(q<1\) region is disjoint or complete.

## 2. Counterclockwise orientation

For edge zero, in the fixed chart \(z_0=0,z_1=1,z_2=r>1,z_3=\infty,z_4=t<0\), we have
\[
u_0=\frac{r-t}{r(1-t)},\qquad u_2=\frac{1-t}{r-t}.
\]
The map \((r,t)\mapsto(u_0,u_2)\) has positive Jacobian: both \(r\)-derivatives are negative, while \(\partial_t u_0>0\), \(\partial_t u_2<0\). To test orientation at this seam, use its actual daughter points for \(q\le1\):
\[
p_-=-\frac{xAq}{1-Bq},\quad p_+=\frac{xAq}{1+Bq},\quad
u_0(q)=\frac{2Aq}{1+Aq+(AB-B^2)q^2}.
\]
Here \(B\) still depends on \(x\), not \(q\). For \(q\in[0,1]\), \(\partial_q u_0>1.7A\) and \(0\le\partial_q u_2\le A/(1-A)^2<1.13A\). At \(q=1\) this gives
\[
\det[\partial_x(u_0,u_2),\partial_q(u_0,u_2)]>0 .
\]
At \(x=1/2\), the \(q<1\) direction is the exterior side of the Jordan boundary: both compatible coordinates remain \(\ge1/2\), incompatible adjacent coordinates \(>7/8\) as \(q\to0\). No other seam can intersect that path. Nor can it recross edge zero: writing its seam graph as \(F(u_2)\) with Lipschitz constant \(<1/8000\), the increase of \(u_0(q)\) exceeds the variation of \(F(u_2(q))\) on every subinterval, and equality holds at \(q=1\) only. The path tends to the collapsed adjacent pair outside the compact component. Hence increasing \(q\) at that seam points inward; the positive determinant shows increasing \(x\) is counterclockwise. Together with the exact matching corners this fixes the orientation of the entire boundary traversal.

## 3. Independent ghost orientation and numerical readout

The separated primary \(V=\Delta S^{\dot\alpha}\) has matter weight \(1/2\) and is odd in the stated canonical parity conventions. The supercurrent Ward on \(V(u)GV^\dagger(v)\) gives \(\langle GV(u)GV^\dagger(v)\rangle=+\partial_v\langle V(u)V^\dagger(v)\rangle\). Both picture coefficients are \(-1/2\); raw last-\(c\) antighost residue is \(-1\) in the external-first D394 order. Thus \(\Omega_4=-(x-u)(z-u)\,dv/[4(x-z)(u-v)^2]\), giving \(\kappa=+1/4\) at \((x,z,u)=(0,1,\infty)\). A separate fermion-permutation check compares the two forms: grouping \(bc,\phi,\text{matter}\) on the horizontal form takes 15 odd inversions, and grouping \(bc,\phi,\partial\xi_r,\eta_u,\eta_v,\xi_p,\text{matter}\) on the D394 vertical form takes 47. Both give the same minus phase. The two exact D394 vertical fixtures \(4/15,1/5\) reproduce in the same stripped convention; this does not fix an independent absolute Chan–Paton/BPZ/cocycle phase.

The author-supplied exact map and finite-field scripts and original full Node.js convergence harness were independently read back byte-for-byte and run; the harness was subsequently corrected for the Schiffer sign and rerun (see [SIGN-AUDIT.md](SIGN-AUDIT.md)): 270 map matches, the modular check of all six assignments and projective covariance, and all \(\alpha=3,5,8\) full quadratures passed. Observed pairs of oriented compact sums A−V_raw were
\[
\begin{array}{c|cc}
\alpha&\text{first}&\text{altered quadrature/chart/route}\\
3&-0.3247114344761234&-0.3247114352056457\\
5&-1.4117492725780285&-1.4117494046276944\\
8&-3.7316966682028689&-3.7316963868542657
\end{array}
\]
These are reproducible chosen compact-vertex fixtures, not a rigorous numerical error estimate or a calculation of the physical full gauge period. The analytic embedding and orientation checks do not supply the uncomputed massive/retained sewn contributions or general interacting source matching.

[check_edge_geometry.py](check_edge_geometry.py) verifies the rational bounds and actual derivative signs in several exact stub/position fixtures; [check_kappa.py](check_kappa.py) reproduces the separated sign and ghost fixtures. No specialist review.
