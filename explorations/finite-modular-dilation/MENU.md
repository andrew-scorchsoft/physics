# D230 implementation sheet

A synthetic finite-dimensional calculation only. Implement independently in complex double precision or better. No fitting or extrapolation to a physical field. Use stable log weights, never silently round a tiny weight to zero.

Use $(S,E,A,m)$ equal to $(1,1,1,8),(1,1,1,12),(1,1,1,16)$ then, separately, held out $(1.4,2,0.65,15),(1.4,2,0.65,20)$. For each set $n=m^2$, $k=mi+j$ with $i,j=0,\ldots,m-1$. Take a $2m$ level reference diagonal in two blocks. Its unnormalised log weights are $-2\pi^2mi/S$ and $+2\pi^2j/S$. The standard modular phase on the matrix unit from column $j$ of block two to row $i$ of block one is the exponential of $is/(2\pi)$ times their log difference. Work on this invariant block. In its frequency coordinates prepare $w_k=\sqrt{2/n}\sin(\pi k/n)$. The transform to positions $x_l=2Sl/n$ has entries $\exp(2\pi ilk/n)/\sqrt n$. Here the imaginary unit multiplies the two integer indices $l,k$.

In position coordinates take $D_{ll}=E\exp(\min(x_l,2S-x_l))$. Write $\psi$ for transformed $w$, $Q=1-\psi\psi^*$ and $P=E\psi\psi^*+QDQ$. With $v_s$ the transformed phased packet, compute

$$
 r(s,a)=\|e^{iaP}v_s-e^{iaE e^s}v_s\|_2 .
$$

Evaluate the Cartesian grid $s/S=0,1/16,\ldots,1$ and $a/A=-1,-1/2,0,1/2,1$. On held-out sizes **also** include $s/S=\sqrt{2}/3,\sqrt{3}/2$ and $a/A=1/\sqrt{3}$ in the Cartesian product. Report per case the maximum residual, $n\max r/(SAEe^S)$, $\|P\psi-E\psi\|$, endpoint leakage $1-|\langle\psi,v_S\rangle|^2$, and log condition number. Repeat with the reference mixed with $e^{-16}$ of the completely mixed state, computing normalised log weights with log-sum-exp. Report the new maximum and trace distance of the two references. Keep $P,\psi$ fixed. Also report the maximum with zero boost generator. No additional tests or discarded cases.
