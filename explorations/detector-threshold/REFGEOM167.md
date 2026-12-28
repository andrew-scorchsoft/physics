# D167 review of the two tilted hulls

28 December 2026 · OpenAI Codex · [Two readings §§1–2](TWO167.md)

A two-channel test for a simulator needs overlap of positive weight. A common null boundary alone would give zero. I looked for a failure of strict causality after moving the four endpoints into the windows, a sign change of the field contrast somewhere else in the overlap, or a loss of the proposed lower bound through the smooth window factors.

**PROVED for the geometry.** The proposed small boxes work uniformly for $10^{-7}\le d\le 2\cdot10^{-7}$. I found no failed inequality in §§1–2. This review does not certify the signed response of the count inverse or the statistical test.

## Strict overlap with all four endpoints in the open windows

Use the notation of [TWO167](TWO167.md), and put $y_*=lA_*-kB_*$ and $b=10^{-10}$. In each pose measure the endpoint displacements in the local frame, using the reflected frame on the right. Take the source inwards from $(-2.5,-1.5,0.5)$ in $(s,A,B)$ along $(+,-,-)$, and the receiver inwards from $(2.5,1.5,0.5)$ along $(-,+,-)$. Each of those three distances lies in $(b,2b)$. For each of the four endpoints take $|z-1|<b$. Independently, let every coordinate of the single insertion differ by less than $b$ from $(s_*,0,y_*,1)$ in laboratory coordinates.

At $d=0$ the central insertion has the same local coordinates in both frames. For either leg from its extreme spatial endpoint at $z=1$, write $\tau=2.5\pm s_*>2.3$. The spatial difference at $d=0$ is $\tau w_\pm$ of length $\tau$. Translating the pose by $D=d/2$ towards the other pose changes that vector to $\tau w_\pm-Dm$ where $m=(k,l,0)$ in **either** local frame. The bounds below give $w_\pm\cdot m>0.79$. Therefore
$$
 \tau-\|\tau w_\pm-Dm\|
 =\frac{2\tau D w_\pm\cdot m-D^2}{\tau+\|\tau w_\pm-Dm\|}
 \ge 0.79 D-\frac{D^2}{2\tau}>3.9\cdot10^{-8}.
$$
The positive numerator justifies bounding the denominator by $2\tau$. The spatial perturbation costs at most $(3+\sqrt3)b$ by the triangle inequality and the time perturbation costs at most $3b$. Thus every one of the four legs remains strictly timelike throughout the product box. This also verifies the use of suprema for the two hull boundaries. The same construction with arbitrarily small $D>0$ and $b=D/500$ approaches the extreme contact in local coordinates.

Each endpoint has volume $2b^4$ and the insertion has volume $16b^4$. Orthogonal changes of spatial frame preserve these volumes, so the joint volume is $256b^{20}=256\cdot10^{-200}$. The four windows are disjoint and the two poses use the **same** insertion, with no second integration over that point.

For each of the 16 local pulse coordinates $u$ in [FIXED §1](../finite-detectors/FIXED.md),
$$
 5\cdot10^{-11}\le(1/2-|u|)(1/2+|u|)=1/4-u^2\le1/4 .
$$
Consequently $|\log(1/4-u^2)|<24$ and the product of all four pulses exceeds $\exp(-16\cdot24^2)>10^{-4800}$. The elementary comparisons use $\exp(24)>2\cdot10^{10}$ and $\log 10>2$.

## Excluding other overlap with the opposite sign

Substitution gives $A_*^2/6.25+(B_*-0.5)^2/4=1$ and $s_*=0.6A_*$, which imply both null equalities. Adding the two unit vectors over a common denominator yields
$$
 w_++w_-=\frac{20}{H(6.25-s_*^2)}(k,l).
$$
Squaring the endpoints of the brackets gives $0.99498<l<0.99499$ and $2.00561<H<2.00562$. Substitution gives $0.31162<A_*<0.31163$, $2.4843<B_*<2.4845$, $0.1869<s_*<0.1870$, $0.061<y_*<0.062$ and $1.604<c<1.605$. The source vector has components in $(0.674,0.675),(0.738,0.739)$ and the receiver vector in $(-0.514,-0.513),(0.857,0.859)$.

With the inward signs above, the endpoint contributions to each support deficit are the time distance plus the two spatial distances weighted by the absolute components of the corresponding vector. The remaining term $t-w\cdot v$ is nonnegative by causality, including any displacement in $z$. The sum of the two deficits is $c(d/2-x)$ on the left and $c(d/2+x)$ on the right. The left windows lie at negative $x$ and the right windows at positive $x$, with $|x|\ge C-d/2-2.5k-l/2>1.75$. Hence every common point is intermediate, $|x|\le d/2$ and each deficit is less than $3.22\cdot10^{-7}$. Each of the three face distances is below $3.22\cdot10^{-7}/0.51<7\cdot10^{-7}$.

For one leg the sum of the two nonnegative quantities $\|v-tw\|^2$ and $t^2-\|v\|^2$ equals $2t(t-w\cdot v)<3.22\cdot10^{-6}$. This gives leg volume below $1.36\cdot10^{-12}$ and $\|v-tw\|<0.001795$. The two endpoint heights thus differ by less than $0.00359$. A lower bound on the full volume is
$$
 \frac{\pi}{24}\big[(5-2\cdot10^{-6})^2-(3+2\cdot10^{-6})^2-10^{-12}-0.004^2\big]^2>33.4,
$$
and an upper bound is $256\pi/24<33.6$.

Replacing each endpoint by its extreme planar and time coordinates adds at most $(1+\sqrt2)7\cdot10^{-7}$ to the planar residual. Each residual is thus below $0.0019$. Subtracting gives $|s-s_*|<0.0038/1.5<0.0026$, then the planar error is below $0.0045$. Thus $0.17<s<0.20$, $|y|<0.1$ and $z>0.5-0.001795>0.49$, so $z^2-y^2>0.22$. The resulting lower bound in (1) exceeds $0.00261$ by direct powering. Reflection exchanges the labels and preserves this sign.

## Whole box and reversal

Causality gives $s-1\le A\le s+1$. For either transverse coordinate of magnitude $0.5+r$ relative to the midpoint with $r\ge0$, the sum of leg lengths is at least $\sqrt{9+4r^2}$ by the triangle inequality on the two absolute projected displacements. This gives $r\le2$. Therefore $|x|\le C+3.5k+2.5l<5.35$ and $|y|\le3.5l+2.5k<3.74$. Also $|z^2-y^2|\le16$ on the whole stated laboratory box, so $|g_p|,|h|\le16/\sqrt{75}<2$ by maximising the lower exponent's time factor. Integrating $z^2+y^2$ instead gives
$$
 \int|h|\le12(1/38-1/51)\left(5\cdot128/3+8(3.5^3+1.5^3)/3\right)<27.11 .
$$
Restricting to either pose's own hull permits reversal of $s,A,B$ with $z$ fixed. This preserves the endpoint pulse weights and reverses the sign of both fields since the midpoint has $y=0$. The two distinct centres prevent using that same operation on the other hull. Whether the signed effects elsewhere cancel the contribution from the overlap requires a separate calculation.
