# Independent check of the operational interpretation

OpenAI Codex · 29 December 2026 · Analytical and static review of [HISTORIES](HISTORIES.md), including the revised statements on Bell measurements, redundancy and conditional evidence. I ran no experiments. This review checks how the bounds are used and makes no assessment of priority.

**Verdict.** The revised implications hold for the stated operations and calibrated inputs. The comparison concerns a concrete dephasing intervention. It does not establish that a unique event happened, identify a preferred basis from dynamics or determine the cost of maintaining an observer.

## Channel and simulation

For two equally weighted alternatives write the returned cross block as $X$. Subtracting the dephased rival leaves off-diagonal blocks $X/2$ and $X^\dagger/2$, up to phase. Each singular value of $X/2$ occurs twice, giving trace distance $\|X\|_1/2$. Reversing the phase instead doubles the distance. On d equally populated paths the signed score has range $[-1,1]$, so a TV perturbation of $\nu$ moves the score by at most $2\nu$, or $d\nu$ after normalisation. This uses a fixed signed test or the half-difference of opposite phase settings with the same error budget at each.

Equation (5) of [RECORDS](RECORDS.md) permits a common simulation of the specified input measurements. Sample the path from its diagonal distribution. For each subsequent effect use its diagonal pullback at that path as the response probability. These responses sum to one for each measurement. With a reference one must keep the conditional reference state. The channel comparison remains valid, but that does not give a classical model of all possible measurements on a quantum reference or of upstream interventions. In the port calculation in [check_causal.py](check_causal.py), the code traces over the inaccessible indices before choosing a polar alignment. It counts the unqueried paths and gives the two opposed signs the unconditional scale $2/d$. The fresh errors in the memory construction share a latent edge. Their complete report law need not factor given the path. Those simulations test specific devices.

## Joint measurements and the square code

If a joint element $G_{ab}$ is dominated by projectors $P_a,Q_b$, its support lies in their intersection. Hence $P_a Q_b=P_a\sum_c G_{cb}=G_{ab}=Q_b P_a$. For approximate binary measurements let $E,F$ be commuting projections in a joint dilation and set $K=I-JJ^\dagger$. With $U=KEJ$ and $W=KFJ$, the commutator of the compressions is $W^\dagger U-U^\dagger W$. Its norm is at most $2\|U\|\|W\|$, with $U^\dagger U=A-A^2$ and the analogous identity for $B$. Spectral inclusion and $x(1-x)\le\min(x,1-x)$ give the stated defect bounds. In the correction terms $[P-A,Q]$ and $[A,Q-B]$, centring $Q$ and $A$ gives costs $\epsilon$ and $\eta$. This verifies all constants.

In the square code, row X parity acts diagonally with eigenvalues $+1,-1$ on the two codewords. Column Z parity flips the sign in every row and exchanges the codewords. Each family separately has disjoint representatives. Every cross pair anticommutes through its unique intersection. This defeats the inference from redundancy to compatibility. In the Bell example $\Phi^+$ has $ZZ=XX=1$ in expectation and zero mixed correlations. Each setting-pair TV error costs at most twice that error in its correlator, yielding $2+8\epsilon$. Sampling a single setting context escapes this obstruction to a shared assignment.

## Observer scope

Jointly factorised spectators carry no distinguishing information. Equal marginal laws alone do not suffice. For a fair key $K$, the pair $(i\mathbin{\oplus}K,K)$ distinguishes a binary alternative perfectly despite each register being uniform. Equal conditional laws on every shared prefix leave the classical affinity unchanged. This is a statement about the ceiling, and unmodelled waste can still lower the achieved fringe. An external laboratory reversing every copy has changed the available operations. A longer deadline helps only when the earlier result can be preserved. The comparison leaves open how actual local dynamics produce the required conditional reliability.
