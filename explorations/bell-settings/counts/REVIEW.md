# D119 · Checks of the two bounds

I checked [SPIN.md](SPIN.md) at commit `e204be3` with the claims and proofs in view. Both bounds hold under the stated one-sided noise model. This is an AI check of the maths. No specialist has reviewed it.

## Can an arbitrary Bob invalidate the classical simulation?

The main risk is conditioning incorrectly. Bob can predict a sharp component perfectly if he knows the axis. The mean square error need only hold **after** averaging over his answers.

Write $P_{jm}$ for the joint spectral projections on Alice's side, including multiplicities. At fixed $z=a\cdot u$, azimuthal rotation multiplies the $(m,m')$ entry of the coherent effect by $e^{-i(m-m')\phi}$. Integration kills every off-diagonal term, including for half-integral spin. The remaining density is $\sum_m p_j(z\mid m)P_{jm}$ with the binomial weights in the proof. This is an operator identity, so it stays true when paired with any Bob effect, even one mixing spin sectors. The hidden variable is the parent outcome $(j,u)$. The sharp $(j,m)$ record in the comparison can depend on the axis because it is only used to couple two laws for a given question pair.

As a check in the opposite conditioning direction, $(1+z)/2$ given $(j,m)$ has the beta law with parameters $j+m+1,j-m+1$. Its moments give

$$
 E[z\mid j,m]=\frac{m}{j+1},\qquad
 E[z^2\mid j,m]=\frac{2m^2+j+1}{(j+1)(2j+3)}.
$$

Using $E[m^2\mid j]=j(j+1)/3$ gives $E[(m-jz)^2\mid j]=j/3$. The bias at fixed $m$ is included. The conditional Gaussian comparison has equal variances and costs $(m-jz)^2/(2s^2\ln 2)$ bits. Discarding the extra records gives the claimed coefficient $1/(6s^2\ln 2)$ multiplying $E j$. The marginal identity $E[j(j+1)]=3n/4$ then suffices for every choice of questions.

## Could the oscillating bins or the noise destroy the violation?

For $|\Phi^+\rangle^{\otimes n}$ the transpose gives the normalised trace pairing. Expanding the cubic with words in $A,B$ gives $8(D_++D_-)=9A-BAB$ and its exchanged version for the difference. The noisy observable occurs once per correlator, on Alice's side. Replacing **both** copies of the same axis by noisy observables would change the experiment. The resulting damping is $e^{-k^2 t^2s^2/2}$ once, with $ts\le 0.1$.

I checked the surviving Fourier term via the rotation commutator. Conjugating the $z$ rotation by the $x$ rotation tilts its axis by $kt$. The half trace after multiplying by the inverse $z$ rotation is $\cos^2(lt/2)+\cos(kt)\sin^2(lt/2)$. Its deficit from one is $k^2l^2t^4/8+O(t^6)$, giving exponent $-2k^2l^2$ since $nt^4=16$. Unbalanced frequencies have a positive quadratic deficit. A possible loophole is a frequency growing with $n$ and aliasing on the count lattice. The fixed-degree Fejér approximation controls the whole tail in trace mean square before the degree tends to infinity. Weak convergence applies to the fixed error function because its jump set has zero uniform measure. This includes $s=0$ and either fixed tie sign.

The bound in the proof evaluates to $2.1035962203\ldots$. A separate margin check uses $|f_{\pm1}|=2/\pi$ and the absence of even modes. Outside $|k|=|l|=1$, all contributing pairs have $|kl|\ge3$. Dropping noise damping in the subtracted term therefore gives $u\le64e^{-2}/\pi^4+e^{-18}$. Even this estimate with the same sign-flip bound gives $\liminf S_n\ge2.11348$. Direct finite matrix checks for $n=1,\ldots,7$ at $s=0.05 n^{1/4}$ also reproduced the reduced trace formula to within $10^{-12}$. Some small sizes give $S_n<2$, as the asymptotic claim allows.

## Scope

For uniform independent questions the win flag gives $d_2(0.7625\Vert0.75)=0.0006080026\ldots$ bits per whole trial as a lower bound in the limit inferior. This uses the joint law of questions and answers with identical question weights for both hypotheses. The upper bound survives all local processing. The lower bound applies to the specified test and the full data from which it is computed. Returning a constant would erase the violation. Bob retains joint quantum control and receives no noisy counter constraint. The proofs leave the larger fixed noise multiples and a second restricted detector undecided.
