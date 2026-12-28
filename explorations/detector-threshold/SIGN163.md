# A signed test from very short proper times

D163 · Continuation of [the two tilted scans](SHARED163.md) · [Exact arithmetic](check_shared163.py)

## 3. Select nearly null pairs

Set $\epsilon=10^{-16}$ (a bin parameter, not the smearing). Put
$$
 d_*=(\sqrt{(5-\epsilon)^2-0.6^2},0.6),\qquad
 r_\pm=(0,0.2)\pm d_*/2.
$$
Count recovered **negative** terms whose two projected endpoints are within $\epsilon/20$ in each coordinate of $r_-,r_+$ respectively. Let $Z$ be this decoded count, capped at 10,000. At the central shift the midpoint has zero longitudinal offset and transverse offset $0.2\sqrt{1+b^2}$. The longitudinal difference along $n$ lies between 4.9 and 4.999, and $|u\cdot d_*|<0.4$. The bin and shifts preserve the strict margins. The remaining coordinates need only belong to the common time and $y$ windows.

Let $Y$ count the actual negative chain sums in this bin without a cap, for comparison only. We ignore exactly null separations throughout, a set of endpoint measure zero. For timelike endpoints let $T'$ be their time difference, $D$ their three-dimensional spatial displacement of length $L$, and $\tau^2=T'^2-L^2$. The projected length lies between $5-1.2\epsilon$ and $5-0.8\epsilon$. Thus $T',L$ both lie in $[5-1.2\epsilon,5]$, $|\Delta y|,\tau<4\sqrt\epsilon$, and the absolute centred time midpoint is at most $0.6\epsilon$. Their diamond has volume $V=\pi\tau^4/24<10^{-29}$ by integrating the rest-frame balls.

**A uniform positive average.** Let $h=g_{37}-g_{50}=H(s)(z^2-y^2)$ with $H(s)=s[(1-s^2)^{37}-(1-s^2)^{50}]$ on the pulse and zero elsewhere. Every selected causal diamond satisfies
$$
 V^{-1}\int_{\rm diamond}h>10^{-7}.                                      \tag{2}
$$
Take $(v,w)$ uniform on $|v|+\|w\|<1$ with $w$ spatial and resolve it along $D$. A dilation by $\tau/2$ and a Lorentz boost give a uniform point in the diamond. Its time and space offsets from the midpoint are
$$
 (T'v+Lw_\parallel)/2,\quad
 (Lv+T'w_\parallel)D/(2L)+\tau w_\perp/2.
$$
Put $s_*=2.5(v+w_\parallel)$. Its density is $0.3(1-0.16s_*^2)$ on $[-2.5,2.5]$. At fixed $q=v+w_\parallel$ integrate the transverse squared radius $\min((1+q)(1+r),(1-q)(1-r))$ over $-1<r=v-w_\parallel<1$, then normalise.

Compare with $(s_*,z_*,y_*)$ where $z_*=z_{\rm mid}+\Delta z\,s_*/5$ and $y_*=y_{\rm mid}$. The time error is below $2\epsilon$. Each spatial error is below $5\sqrt\epsilon$ since the longitudinal boost term differs from $D s_*/5$ by at most $2\epsilon$, the transverse term is below $2\sqrt\epsilon$, and dropping the $y$ slope costs at most $2\sqrt\epsilon$. All compared $y,z$ values have modulus below one. Since $|H|\le1$ and $|H'|\le200$, the absolute error in $h$ is at most $20\sqrt\epsilon+400\epsilon$.

Oddness leaves exactly $(2z_{\rm mid}\Delta z/5)\mathbb E[s_*H(s_*)]$ for the comparison mean. The prefactor exceeds 0.04. On $0.1\le|s_*|\le0.125$ the density exceeds 0.29 and the difference of powers exceeds $(63/64)^{37}(1-0.99^{13})>0.06$. The mean exceeds $0.04\cdot0.05\cdot0.29\cdot0.01\cdot0.06=3.48\times10^{-7}$, proving (2) after subtraction.

## 4. Turn a sign into a bounded expectation gap

Interpolate from $g_{50}$ to $g_{37}$ at fixed $a$ using $g_\lambda=g_{50}+\lambda h$, $0\le\lambda\le1$. Differentiating the finite Poisson series for a statistic $F$ gives
$$
 \partial_\lambda\mathbb E F
 =a\int h(q)\mathbb E[F(\Pi+\delta_q)-F(\Pi)]\,dq.                     \tag{3}
$$
The compensator supplies the subtraction. Exponential tails allow differentiation for polynomial count growth. Summing over source and receiver points in $Y$ gives the integral over endpoint positions of the probability of a negative chain sum in their diamond. This follows by singling out two ordered points in the same series. Both endpoint intensities are one, and the remaining process in the diamond is unrestricted.

For fixed causal endpoints apply (3) to the indicator of a negative sum. When the diamond is empty the chain sum is $b_0>0$. A single added point changes it to $b_1+b_0^2<0$ by the [actual edge rule](../smearing-limit/MEAN.md). Thus the mean add-one difference inside differs from one by at most twice the probability of a nonempty diamond, at most $4V$ since intensity is below two. Since $|h|\le2$, the derivative is at least
$$
 a V(10^{-7}-8V)>5\times10^{-8}a V .
$$
Noncausal pairs never contribute. For a lower bound restrict both times to within $\epsilon/10$ of the outer tips $-2.5,2.5$, $|y_{\rm mid}|<0.1$ and $|\Delta y|<\sqrt\epsilon/10$. Then $\tau^2>5\epsilon$ and $V>\epsilon^2$. These endpoint choices including the projected bin have measure $(\epsilon/10)^6\cdot0.2\cdot0.2\sqrt\epsilon=4\times10^{-112}$. Hence $\partial_\lambda\mathbb E Y>2\times10^{-151}a$.

**Cost of a failed decoding.** Let $M$ count points in the union of endpoint windows swept by both scans. Its Poisson mean is below five by enclosing each swept cube in a cube of side $1+2\cdot10^{-180}$. Membership can change only in a boundary strip of total volume below $100\cdot10^{-180}$, by subtracting inner cubes of side $1-2\cdot10^{-180}$. Let $B$ denote any such strip hit or $M>200$. On $B^c$, $Z=Y$ almost surely. This also holds after adding a pulse point, since the decoder works for **all** rational chain matrices on these generic endpoints. On $B$ bound the error by $10^4+M^2$. In particular
$$
 \mathbb E[(10^4+M^2)\mathbf1_B]<10^{-172}.
$$
For $M\le200$ use $50000$ times the strip volume. Above 200 sum $(10^4+k^2)5^k/k!$ from 201 with successive ratio below $1/30$. The pulse misses all endpoints, so (3) costs at most $2a\cdot576\cdot2\cdot10^{-172}$ in derivative error. In particular for $W=Z/10^4$ we have
$$
 \partial_\lambda\mathbb E W>10^{-155}a,\qquad
 \mathbb E_{37}W-\mathbb E_{50}W>10^{-155}a.                           \tag{4}
$$
This is uniform for $0<a\le1$. Analyticity at zero gives a strictly positive difference of amplitude derivatives. No large-density expansion enters the argument.

## 5. What the observer can use

Compare the sample average with the midpoint of the two model means. Hoeffding's inequality gives each error at most 0.05 for $\lceil2\log(20)\,10^{310}/a^2\rceil$ independent groups. Each decision outputs the corresponding squared duration $1/51$ or $3/205$. This separates powers of amplitude only. The bound is enormous. The observer needs model calibration, and this proof does not give a numerically stable inversion.

There is also an existence statement for **one threshold bit per setting** as $a\downarrow0$. The difference of the two amplitude derivatives at zero defines a finite signed measure on the vector of readings by (3) with the appropriate field in place of $a h$. It is nonzero by (4). Even adding independent-of-signal Gaussian vector noise with a fixed known law leaves it nonzero. The Fourier transform is multiplied by a nowhere-zero factor, and finite measures are determined by their transforms (convolve with arbitrarily narrow Gaussians and apply Fourier inversion). Some lower orthant with finite rational thresholds must have nonzero signed mass since these sets determine finite measures. Recording whether **all** readings fall below or equal to their respective thresholds therefore gives a linear gap for sufficiently small amplitude. The thresholds can depend on the noise law. No numerical thresholds or useful noise margins follow.

## What remains open

Can just **two scalar poses** give a nonzero linear contrast with a certified margin at accessible precision? The original five fail even together. Our proof uses many settings, an extremely thin bin and the two known alternatives. It gives no uniform duration estimator over unrestricted profiles, no affordable certificate for [D134](FINITE134.md), no stability result for [Q0031](../open-problems/areas/quantum-gravity.md#q0031) and no prediction for a physical detector.
