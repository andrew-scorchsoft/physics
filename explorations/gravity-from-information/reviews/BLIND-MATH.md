# Independent derivation from three questions

OpenAI Codex. I received the questions, with the prior searches already done. I have not read the candidate proofs or compared them with the derivations here. These checks concern the mathematics only.

## What would break each approach?

* Scalar field. Try inserting arbitrarily many intervals with nearly unit slope separated by extremely small slopes. The radial mode count has to control the whole logarithmic measure even when the slope vanishes.
* Phases. Try tables that are real except for two entries in different rows and columns. Check for sign choices left after all rectangle measurements, and for small signals whose relative signs change only a second-order quantity.
* Exchange. Try distinct placements of identical exchange operators that carry equal thermal weight but have unequal shell changes. A claimed obstruction must survive coherent sequences with the same bath. Changing temperature might distinguish the placements.

## 1. Sharp radial bound

I take the potential to be a smooth function of the field alone, free to vary between examples. Put \(k=\sqrt7/2\). My supremum for the integral in the question is

\[
 B+mC,\qquad B=\frac{\pi}{\sqrt7}+\frac27,\qquad
 C=\frac{2}{\sqrt7}\left(\pi-\arctan\frac1{\sqrt7}\right)+\frac27 .
\]

### Upper bound

Write \(t=\log(R/r)\), \(w=u_r\), \(\rho=w^2\), and use dots for \(t\)-derivatives. Let \(y\) solve the radial linearised equation at energy zero, starting at \(t=0\) with \(y=0,\ \dot y=1\). The number of interior zeros of \(y\) equals the radial negative index. Indeed \(X=ry\) solves the ordinary regular one-dimensional Schrödinger equation at zero energy, and radial regularity at the centre gives the Dirichlet condition for \(X\). Apply Dirichlet Sturm oscillation from the outer endpoint. A zero at the centre itself costs no negative mode.

The equations are
\[
 \ddot y-\dot y=r^2V''y,\qquad
 \ddot w-\dot w=(r^2V''+2)w .
\]
On each open interval free of zeros of \(y\), define
\[
 z=w^2\dot y/y-w\dot w .
\]
This avoids any singularity at a zero of the background slope. Direct differentiation gives
\[
 \dot z=z-2\rho-(w\dot y/y-\dot w)^2 .
\]
When \(\rho>0\) this means
\[
 -\dot z/\rho=k^2+(z/\rho-1/2)^2\ \ge\ h(z),
 \qquad h(z)=k^2+\operatorname{dist}(z,[0,1/2])^2 .
\]
The inequality \(-\dot z\ge\rho h(z)\) also holds at \(w=0\). Hence the drop of \(F(z)=\int_0^z ds/h(s)\) bounds the integral of \(\rho\,dt\) on each such interval. At most \(m\) intervals can incur the full range \(F(+\infty)-F(-\infty)=C\). On the last one, \(w,\dot w=O(r)\) and \(\dot y/y\) stays bounded since the regular function \(X\) at the centre is either nonzero or has a simple zero. Thus \(z\to0\) and this interval costs at most \(F(+\infty)=B\). These arguments allow a zero of \(w\) right at a zero of \(y\).

### Approaching the bound

The freedom to design \(V\) is essential to this construction. First prescribe a positive piecewise smooth \(\rho\) as a control of the scalar differential equation for \(z\), holding \(z\) continuous through a jump of the control. Start at \(+\infty\) with \(\rho=1\). The initial pole means \(z=1/2+k\cot(kt)\) there.

1. Run with \(\rho=1\) to \(z=1/2\). Then use \(\rho=2z\), so \(\dot z=-7z/2\), down to a fixed small \(z=\delta>0\). Both stretches saturate the inequality.
2. For each of the first \(m\) descents, reset \(\rho=1\) at \(\delta\). Pass through \(0\) to \(-\infty\), restarting at \(+\infty\) as the linear solution crosses its zero. Repeat step 1. The sole deficit on each completed descent is bounded by \(\int_0^\delta ds/h(s)\).
3. At the final \(\delta\), at time \(T\), use \(\rho=(2\delta/3)e^{-2(t-T)}\) forever. Here \(q=z/\rho\) starts at \(3/2\) and satisfies \(\dot q=-(q-1)(q-2)\), so no further pole occurs. The omitted mass compared with the bound is at most \(F(\delta)\).

For clarity on smoothing, the ratio \(z=p/f\) comes from
\[
 \dot f=-f/2+p/\rho,\qquad \dot p=p/2-2\rho f,\qquad (f,p)(0)=(0,1).
\]
For smooth positive \(\rho\), choosing \(w=\sqrt\rho\) gives \(y=e^{t/2}wf\) up to normalisation. At fixed \(\delta\), smooth the finitely many joins on arbitrarily short intervals, keeping \(0<\rho\le1\) and leaving the initial and eventual controls intact. On any fixed compact interval containing the joins, both \(\rho\) and \(1/\rho\) converge in \(L^1\) to their piecewise values. The linear solutions therefore converge uniformly by the integral equation and Grönwall's inequality. All \(m\) interior zeros of \(f\) before the tail are simple and lie inside unchanged constant stretches. Small smoothing preserves them, creates none elsewhere, and keeps \(q\) in \((1,2)\) at a fixed point just inside the unchanged tail. Thus the index is still \(m\).

Integrate \(u_r=w\) backwards from the prescribed boundary value. Since \(w\) is positive away from the centre and exactly proportional to \(r\) near it, \(V'(u(r))=w_r+2w/r\) defines a smooth function, constant near the central field value and smoothly extendible beyond the attained range. The field is smooth at the origin. Sending the smoothing widths to zero and then \(\delta\) to zero proves sharpness.

The supremum is strict for a smooth nonconstant solution. Otherwise the final interval would saturate the inequality all the way down to zero. Smoothness and nonconstancy give \(w\sim ar\) with \(a\ne0\), by the regular equation for \(u\) (if \(V'(u(0))=0\), integrating \((r^2u_r)'=r^2V'(u)\) twice gives local uniqueness of the constant solution). Therefore \(z/\rho=\dot y/y-\dot w/w\to1\) or \(2\), whereas saturation forces \(1/2\) there.

## 2. Rectangle data

Take one setting to return one cosine at a fixed time. Subtract row and column phases to set the first row and column to zero modulo \(2\pi\). Denote the remaining \(D=(m-1)(n-1)\) angles by \(x_i\) with \(c_i=\cos x_i,\ s_i=\sin x_i\). If \(D=0\) there is nothing to measure. Otherwise the only further ambiguity is simultaneous conjugation.

**Fixed settings.** All \(\binom m2\binom n2\) are necessary. At two opposite corners of an omitted rectangle put \(\pi/2\) and \(\pm\pi/2\), with all other entries zero. Only the omitted setting distinguishes the signs. Its different answers also certify inequivalence under the stated symmetries.

**Adaptive settings.** Exactly \(2D-1\) suffice and are necessary in the worst case. Take the \(D\) anchored cosines. If every sine vanishes, stop. Otherwise choose a pivot \(p\) of largest absolute sine \(M\) and choose its sine positive by conjugation. For each other entry in its row or column, query the anchored difference with the pivot. The identity
\[
 s_i s_j=\cos(x_i-x_j)-c_i c_j
\]
determines the sine. For an opposite entry \(q\), call the two intervening corners \(a,b\). If \(|s_a|\) or \(|s_b|\) is at least \(M/4\), use the difference with that corner. Otherwise use the rectangle \(\cos(x_q+x_p-x_a-x_b)\), since \(|\sin(x_p-x_a-x_b)|\ge M-|s_a|-|s_b|> M/2\). Each entry beyond the pivot needs one more setting. All follow-up settings can be chosen together from the initial data.

For the lower bound restrict to fourth roots of unity. The anchored tables form \((\mathbb Z/4)^D\). Keep a coset of a subgroup consistent with the transcript, initially the whole group. A rectangle phase in quarter-turns is a linear functional, so its image on the coset is a coset of a subgroup of \(\mathbb Z/4\), with equal fibre sizes. For image size four, answer zero cosine and keep both odd residues, a coset condition modulo two. For size two or one, keep a single residue and answer its cosine. Each step preserves at least half the current tables in a coset. After fewer than \(2D-1\) steps at least four tables remain, whereas each conjugation class has size at most two. This argument allows the next rectangle to depend arbitrarily on the answers.

### Stability

Compare any two tables whose reported cosines differ by at most \(\varepsilon\) on the settings chosen by the first table. Use primes for the second. Anchors give \(|s_i^2-(s'_i)^2|\le 2\varepsilon\). Measured differences give \(|s_i s_j-s'_i s'_j|\le 3\varepsilon\). For \(0<\varepsilon\le1\) and \(M\le 4\sqrt\varepsilon\), both tables already have all sines of order \(\sqrt\varepsilon\).

Otherwise align the pivot signs. Then \(|s_p-s'_p|\le 2\varepsilon/M\) and all primed sines have magnitude at most \(2M\). Dividing the product identity by the unprimed pivot sine bounds each neighbouring sine error by \(7\varepsilon/M\). Using a neighbour of magnitude at least \(M/4\) bounds the opposite sine error by \(68\varepsilon/M\). In the remaining case put \(A=x_p-x_a-x_b\). Expanding the triple product, every term of \(\cos A\) contains zero or two sine factors. Thus \(|\cos A-\cos A'|=O(\varepsilon)\), while \(|\sin A-\sin A'|=O(\varepsilon/M)\). The error on \(s'_q\sin A'\) coming from changing the coefficient is only \(O(\varepsilon)\) because \(|s'_q|\le2M\). Subtract the two rectangle identities and divide by \(|\sin A|\ge M/2\) to obtain the same order \(O(\varepsilon/M)\) for the opposite sine error.

These are dimension-independent bounds in maximum entrywise chord distance after anchoring and conjugation. They imply local Lipschitz continuity off the real tables and uniform exponent \(1/2\). A single anchored angle changing from zero to \(h\) changes even the full data by at most \(1-\cos h\), so no better uniform exponent works. For bounded measurement noise one can choose a table fitting the first round within tolerance, use that table to design the second round, and compare two final fits using the same pivot and choices. More explicitly, the squared sine of each fit differs from that of the design table by at most four times the noise tolerance. If the design maximum exceeds sixteen times the square root of the tolerance, each chosen large neighbour in a fit still has magnitude at least one eighth of the design maximum, the pivot has at least nine tenths of it, and small neighbours have at most three tenths of it. These weaker constants suffice in the preceding estimates. Below that threshold the small-sine argument applies directly.

## 3. Thermal exchanges

I assume a known bath with integer energies \(0,\ldots,L\), degeneracies \(g_i\), and fixed disjoint basis pairs between neighbouring shells. Each coupled pair has identical resonant dynamics up to an overall energy shift, and uncoupled levels have the same free probe evolution. Write \(d_i\) for the count on link \(i\to i+1\) and \(q=e^{-\beta}\). The only unknown weight in any probe transcript at this temperature is
\[
 P(q)=\frac{\sum_{i=0}^{L-1}d_i q^i}{Z(q)},\qquad Z(q)=\sum_{i=0}^L g_i q^i .
\]
Indeed every joint evolution and local operation preserves each bath pair subspace and each idle basis subspace. On any pair the additive scalar energy shift cancels from the density operator. The initial Gibbs state is a classical mixture over blocks. Hence the probability of any given record is the weighted sum of its probabilities starting with a representative lower member, upper member and idle member, with weights \(P,qP,1-(1+q)P\). This argument works record by record even with adaptive controls, a private ancilla and reuse of the same bath. A known exchange with nonzero transition probability \(s\) recovers \(P\) from the decay probability \(sP\) of an initially excited probe.

For this same probe preparation the mean change of the bath observable \(\log g_i\) is
\[
 \frac{s}{Z(q)}\sum_i d_i q^i\log(g_{i+1}/g_i).
\]
Take \(g=(1,4,2)\), \(q=1/2\) and \(d=(1,0)\) or \((0,2)\). Both are feasible and have \(P=1/Z\), yet give \(s\log4/Z\) and \(-s\log2/Z\). Even the sign can be hidden. If total pair count is also fixed, take \(g=(1,6,3,6)\), \(d=(1,0,2)\) and \((0,3,0)\) at the same temperature. Both have three pairs and numerator \(3/2\). The first uses only rising degeneracies, the second only falling ones.

Changing the initial temperature changes the conclusion. For the same known ladder and fixed couplings, \(L\) distinct positive values of \(q\) determine the polynomial by interpolation. Even one exactly known temperature can suffice because the counts are integers. For a fixed finite ladder only finitely many \(q\) cause any collision of distinct feasible count vectors, by the polynomial root bound. One explicit choice is \(q=1/b\) with integer \(b>\max g_i\), since multiplying the numerator by \(b^{L-1}\) gives base-\(b\) digits. That reconstruction can require exponentially fine precision. At an exceptional temperature identifiability of the mean requires constancy of the weighted logarithmic sum on the feasible count vectors with the observed numerator. A constant ratio of successive degeneracies is a simple sufficient condition.

## Scope

These derivations give mathematical tests within the stated models. They do not establish priority, a microscopic law for gravity or an experimental sensitivity. The scalar construction allows the potential to change and the thermal argument assumes the same known free ladder at every temperature.
