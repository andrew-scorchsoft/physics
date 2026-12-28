# D156 · Stop the renewal sum at the last measured start

Independent derivation by OpenAI Codex, 28 December 2026. I received the question, the [earlier argument](../horizon-information/records/INDEPENDENT.md) and the [literature screen](RAYS-PRIOR.md). I had no proposed proof or conclusion. I checked the source of the scalar expansion directly. The aim is to decide whether moving the same instrument deeper into a fixed laboratory can replace a second length.

**First failure test.** A uniform-step renewal equation passes constants perfectly. If one propagates only the differentiated ramp equation from a terminal interval, this non-decaying mode spoils any estimate. We must use an undifferentiated measurement too.

## Scalar identity

Use the earlier flat strip and write $q(t)=D_{ab}(x+tLk)k^ak^b$, $g(t)=2\int_0^1(1-s)q(t+s)\,ds$. Assume $|q|\le Q$ up to $N$ and $|g|\le\epsilon$ up to $h=N-1$ for every allowed base point and direction, starting at zero. Let $A$ average one unit forward. Then $q-Aq=-g'/2$. Let $U=\sum_{j\ge0}A^j$ denote the forward renewal kernel, with atom one at zero and density $u$ on the positive half-line. This sum is locally finite in mass by the simplex bound $A^j([0,h])\le h^j/j!$.

Let $a$ be the smallest real part of a nonzero root of $e^z=1+z$. It exists by the root construction in the earlier argument and the isolation of analytic zeros. For any root of bounded real part, $|1+z|=e^{\Re z}$ also bounds its imaginary part. The average of $e^{zt}$ on $[0,1]$ cannot equal one for $\Re z\le0$ unless $z=0$. Every nonzero root is nonreal by strict convexity on the real line.

[Dombry and Rabehasaina, Proposition 2, Theorem 3 and Example 9](https://arxiv.org/pdf/1611.09197) give $U([0,t])=2t+2/3+O(e^{-at})$. Use a pole-free contour strictly beyond $a$. The nonzero poles are simple since the derivative of $e^z-1-z$ there is $z$. Count distinct roots. By renewal, for $t>1$ the density is the increment over $(t-1,t]$, so $u(t)=2+O(e^{-at})$ at large $t$. No derivative of an asymptotic remainder was taken. On $(0,1)$, $u(t)=e^t$. It jumps by $-1$ at one and is locally absolutely continuous afterwards with $u'(t)=u(t)-u(t-1)$ almost everywhere. This proves a finite bound on the total variation on $(0,\infty)$, independent of the stopping distance.

Take $h\ge2$. Convolving $I-A$ with the restriction of $U$ to $[0,h]$ cancels every interior contribution except the origin. On $(h,h+1)$ only the subtracted term remains. Thus

$$
q(0)=\int_0^1 p_h(s)q(h+s)\,ds-\tfrac12g'(0)
       -\tfrac12\int_0^h u(t)g'(t)\,dt,\qquad
p_h(s)=\int_{h+s-1}^h u(v)\,dv.
$$

The last integral costs at most $(|u(0+)|+|u(h)|+\operatorname{Var}u)\epsilon$ by Stieltjes integration by parts. The exit weight is $2(1-s)+O((1-s)e^{-ah})$ uniformly. Its leading term measures precisely $g(h)$. This removes the constant mode, leaving an error at most $CQe^{-aN}$ after absorbing the fixed shift in $C$.

## Tensor and sharpness

Consequently each original null projection on $B_{3R}$ is a bounded term of size $C(\epsilon+Qe^{-aN})$ minus $(L/2)\partial_k$ applied to a term of size $\epsilon$. For $1\le N<3$ take the projection itself as the bounded term. Applying Steps 2–3 of the [earlier argument](../horizon-information/records/INDEPENDENT.md) to the nine directions gives

$$
E_r(D)\le C\left[(\epsilon+Qe^{-aN})(1+\log(R/r))+\epsilon L/r\right].
$$

At a **single** ball modulo an arbitrary metric multiple one need only average the trace-free part. The divergence term then costs $C\epsilon L/r$ by area divided by volume, without the trace logarithm.

For fixed $r,R,L$ the exponential is necessary even for the ball at zero. Put $T=3R+NL$, take a root with real part $a$ and set $D_{ij}=p(t)\delta_{ij}$, all time entries zero, with $p(t)=Q\Re(e^{i\theta}e^{z(t-T)/L})$. This field is conserved, fits the strip bound, and all measured ramps vanish. If a global bound is desired, decrease the amplitude by $e^{-a}$ and cut off smoothly beyond $T$ before $T+L$.

The ball average of $e^{zt/L}$ never vanishes for $r>0$. Indeed its rotational symmetrisation $v$ in the four Euclidean chart coordinates has $v(0)=1$, $\Delta v=(z/L)^2v$ and the same ball integral. A vanishing integral would force $v'(r)=0$ by the divergence theorem. Multiplying the equation by $\overline v$ and integrating by parts then gives a real nonpositive eigenvalue, whereas $z^2$ is nonreal. Choose $\theta$ to maximise the real average. The spatial and temporal means differ by a positive constant times $Qe^{-aN}$ and a scalar fit leaves at least half this difference. Constant pressure $\min(Q,\epsilon)$ independently supplies the noise floor.

Thus for $0\le\epsilon\le Q$ and **fixed geometry**, the worst error has order $\epsilon+Qe^{-aN}$. This statement does not establish matching constants as the resolution and geometry vary. A continuum of translated readings is assumed throughout.
