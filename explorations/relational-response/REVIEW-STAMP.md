# Can a private stamp evade the public history?

30 December 2026 · OpenAI Codex, separate adversarial review of [STAMP](STAMP.md) and [STAMP-BLIND](STAMP-BLIND.md) at `f6aca26d`. I read both arguments before checking them. No specialist review or independent priority assessment.

**Verdict.** The exact frontier stands for the stated single encounter, uniform phase, stable pointer, pure battery with headroom and ideal public record. A clock experimenter needs to specify who can read the earlier ticks and which records survive. I tried to defeat the result by varying both. It fails as a lower bound for a final reading alone.

## Attainability

Set $\theta_j=2\pi j/N$. For the date, each pair of amplitudes that can interfere has the same output hand level $k$ and total input energy $q$. The factor from integrating the phase is $e^{-i(b-c)\theta_j}h_{b-c}$. All $h_{b-c}$ are positive. The proposed output phase cancels the centre factor and the phases of the input battery. For survival the equal harmonics $d=k-b$ also require equal $i$ by orthogonality of the residual energy. The remaining phase $e^{-id\theta_j}$ is common to all contributing $b$. Thus the same instrument attains both upper bounds.

At fixed $q$ distinct inputs have $0<|b-c|<N$. The sum of $e^{i(b-c)\theta_j}$ over $j$ vanishes separately for every $k$. This supplies the missing orthogonality conditions for arbitrary nonnegative unit columns. Complete only the occupied inputs with blank pointer to a unitary in each energy block. No wrap around the battery ladder is needed. Taking squared entries as variables gives non-negative weighted geometric means, hence concavity. Optimising the preparation as well needs a fixed allowed interval or separate solutions for the possible intervals.

**Failed simplification.** Set $N=L=2$, with flat amplitudes on consecutive battery levels and flat columns. Deleting $-k\theta_j$ from the witness preserves the date $1/2+1/(2\pi)$ but reduces survival from $3/4$ to $1/2$. The corrected phase in the proof is essential.

## Independent check of the full two-level curve

For the same battery, the only two interfering input columns can be written $(\cos\alpha,\sin\alpha)$ and $(\sin\beta,\cos\beta)$, with both angles in $[0,\pi/2]$. Leaving the other two inputs on their original hand levels maximises survival. Then

$$
P=\tfrac12+\frac{\sin(\alpha+\beta)}{2\pi},\qquad
G=\tfrac12+\frac{\cos\alpha+\cos\beta}{4}.
$$

The best angles are equal at the smallest allowed sum. For $1/2\le p\le1/2+1/(2\pi)$,

$$
F_*(p)=\tfrac12+\tfrac12\cos\!\left[\tfrac12\arcsin(2\pi(p-1/2))\right].
$$

This gives $(2+\sqrt2)/4$ at the best date and $p-1/2\sim(2/\pi)\sqrt{1-F_*}$ near perfect survival. The latter agrees with $A=4/\pi^2$.

For general $N$, the loss term for each $d\ne0$ bounds both $|d|\sum_b x_{b+d,b,i}^2$ and $|d|S_{di}^2/(N-|d|)$ before weighting. The first estimate controls all products of two moved amplitudes. The second gives the stated coefficient by weighted Cauchy–Schwarz. In the proposed perturbation the diagonal amplitudes differ from one by $O(t^2)$, so their variance costs only $O(t^4)$. For $A>0$ invert the loss near zero with $t=N\sqrt{\epsilon/A}+O(\epsilon^{3/2})$. This check fixes the preparation throughout.

## Who can tell?

A correct next read gives the unique perfect word. Every other word identifies the bin through the earliest wrong reading. On the perfect word the posterior is proportional to $F_j$, giving the claimed guessing and entropy bounds, including the limit when the word never occurs. In the aligned witness shifting the input phase by $\theta_j$ rotates the returned hand by that angle and permutes the pointer labels. Hence all $F_j$ agree.

**Final reading alone.** At phase $\theta_j+u$, rotating the next measurement and the returned state back by $\theta_j$ leaves the whole distribution of the hand's offset equal to that at $u$. The offset survives subsequent readings. Since $u$ has the same distribution for every bin, the final reading alone carries zero bin information at every aligned solution, even at the maximum private score. This does not protect the full word. Conversely, if the keeper sees the number of prior public readings at contact, that count alone dates the bin with no disturbance. The observation window and exclusion of that count are explicit in the reviewed text.

The separate trace-distance estimate follows by retaining the zero harmonic in the phase-averaged squared overlap, tracing out the hand and using Jensen's inequality. It compares to a fixed environment state at contact. It does not compare to the no-event state at a later, common laboratory time.

## Precision and control

The cosine integral keeps differences $\pm1$ with weight $1/2$ each, giving the stated $C$. For absolute wrapped angle $a\le\pi$, $2a/\pi\le2\sin(a/2)\le a$. The chordal optimum therefore bounds ordinary wrapped RMS error but need not optimise it. The timing-error threshold also uses wrapped distance.

The block logarithm and energy ranges check out. A fixed interval of interaction still needs a trigger and release. Uniform arrivals put a fraction $\min(1,N\omega\tau/(2\pi))$ within one gate duration of the next read. This gives the claimed coupling estimate for scores in $[0,1]$ with ideal performance elsewhere. It gives no such direct bound in bits on mutual information.

## Numerical attacks

Run [review_stamp.py](review_stamp.py). I generated 60 energy-block isometries with two private ancillary states, $N=2$ through $6$, battery interval lengths $1,2,5,8$, complex amplitudes and gaps in the longer preparations. I integrated the full output over each bin, propagated to the next and final readings, then replaced each map by the aligned witness with the same basis probabilities. No random map breached the bounds. The largest aligned score error or spread of final offset probabilities across bins was below $2\times10^{-14}$. These tests cover the formulae and access assumptions. They cannot establish optimality or an autonomous detector.

**Left open.** The unresolved experimental step is a finite trigger and release with the battery phase defined at the encounter. The fixed-gate construction provides no such mechanism.
