# Independent check of the continuum primitive

OpenAI Codex, 29 December 2026. This is an internal mathematical and computational check. I derived the convolution constant by a time Laplace transform independently of the double beta integral, checked the coefficient majorant and replayed the Arb certificate. The time range is $0\le\tau\le25/4$ in nonlocality lengths, or $0\le z=\tau^2\le625/16$. The profile is analytic in squared proper time within the cone. The indicator of the cone itself is not analytic across its boundary.

## Riesz coefficient

Put $c=\pi/24$, $L_n(t,\mathbf x)=\mathbf1_{t>|\mathbf x|}(t^2-|\mathbf x|^2)^{2n}$ and $D_n=(2n)!(2n+1)!$. By homogeneity and Lorentz invariance $L_j*L_k$ is a constant times $L_{j+k+1}$ inside the cone, vanishing outside. For $\lambda>0$ integration over all space and positive time gives

$$
 \int e^{-\lambda t}L_n\,d^4x
 =2\pi B(3/2,2n+1)(4n+3)!\lambda^{-4n-4}
 =2^{4n+3}\pi D_n\lambda^{-4n-4}.
$$

The transform of the convolution is the product by Tonelli. Taking the ratio at $n=j+k+1$ gives $(\pi/2) D_jD_k/D_n$. The actual monomials are $c^jL_j$, so dividing by the output scale $c^n$ replaces $\pi/2$ by $12$. For $j=k=0$ the coefficient is one, as the volume of the interval requires. The other derivation by symmetry of null coordinates gives the same coefficient.

## Absolute convergence

Write $f=\sum A_nv^n/n!$, $r=\sum R_nv^n/n!$ with $v=cz^2$. The coefficient equation for $r=f+f*r$ is

$$
 R_n=A_n+\sum_{j+k=n-1}\frac{12n!D_jD_k}{j!k!D_n}A_j R_k.
$$

In particular $R_0=b_0$ and $R_1=b_1-b_0+b_0^2$. This agrees with the scaled recursion used in the code. The expression $D_n/D_{n-1}=16n^4(1-1/(4n^2))$ has an increasing correction factor. Multiplying ratios shows $D_{j+k}/(D_j D_k)\ge\binom{j+k}j^4$. Together with $D_n/D_{n-1}\ge12n^4$ this bounds the coefficient of $A_jR_k$ by $n^{-3}\binom{n-1}j^{-3}$.

For a separate check I evaluated $A_n$ from the printed decimal rational lists and $R_n$ by the displayed, unscaled recursion using exact fractions through $n=31$. The respective maxima of $|R_n|/(n+1)^7$ were below $1.008$ and $0.834$. The two sums $\sum |b_j|/j!$ were below $40.67$ and $22.83$, so $|A_n|\le60(n+1)^7$ for every $n$. With $h=\min(j,k)$ the binomial is at least $2^h$, and $(j+1)(k+1)\le(h+1)(n+1)$. Summing over at most two ordered pairs for each $h$ proves the proposed induction for $|R_n|\le120(n+1)^7$ from $n=32$ onwards. Indeed

$$
 2\sum_{h\ge0}(h+1)^7/8^h
 \le 2\sum_{h=0}^{19}(h+1)^7/8^h +4\cdot21^7/8^{20}<230.626,
$$

since each successive ratio from index 20 is at most $(22/21)^7/8<1/2$. The normalised right-hand side is at most $1/2+60\cdot231/n^3<1$ for $n\ge32$. The factorial denominator now proves absolute uniform convergence on compact sets. On a fixed finite diamond the two input series may be multiplied and integrated termwise by uniform absolute bounds. The bounded solution is unique by iteration, since ordered chains of $m$ integration variables occupy at most $1/m!$ of the total product volume.

## Numerical checks

For $P(z)=\int_0^z r(\sqrt y)\,dy$, the monomial term at $z=Zw$, $Z=625/16$, is $Z R_n (cZ^2)^n w^{2n+1}/[(2n+1)n!]$. The stated tail majorant for derivatives in $z$ of orders zero through four works because $Z>1$ and $cZ^2<200$. I obtained a first successive ratio below $0.264$ at $N=768$, decreasing thereafter, and twice the first majorant below $7.082\times10^{-81}$ by rational arithmetic.

The shifted Chebyshev identity follows by expanding $\cos^{2j}(\theta/2)$, where $\cos\theta=2w-1$. The recurrence for returning to ordinary powers uses $T_1=2z/Z-1$ and $T_{i+1}=2T_1T_i-T_{i-1}$. For the discarded polynomials each derivative costs at most $2i^2/Z$ by Markov's inequality. The remaining local changes of variable use $h=Z/512$ in 256 touching intervals, and the factor $h^{-k}$ converts derivatives back to $z$. The following upper bounds include the Taylor and projection tails. I replayed the checks with python-flint 0.9.0 at 768 bits and repeated the projections and derivative bounds at 896 bits.

| Layers | Degree 48 error | Degree 53 error | $\sup\lvert P\rvert$ | $\sup\lvert P'\rvert$ | $\sup\lvert P''\rvert$ | $\sup\lvert P'''\rvert$ | $\sup\lvert P^{(4)}\rvert$ |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 6 | $6.933\cdot10^{-6}$ | $4.168\cdot10^{-7}$ | 0.611 | 1.025 | 1.534 | 3.009 | 5.585 |
| 8 | $7.714\cdot10^{-6}$ | $6.472\cdot10^{-7}$ | 0.545 | 0.847 | 1.173 | 2.149 | 3.718 |

The derivative bounds concern the full primitive, obtained by using degree 100 plus derivative tails. The degree 48 and 53 errors above concern function values only. A caller must propagate the chosen primitive truncation error through every subsequent linear combination, preserve the interval coefficients, and check the arguments lie in the certified range. These checks do not certify a numerical median or fit by themselves.
