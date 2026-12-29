# L-BLIND: least gravitational-wave power of a scale-free medium

D263 · 29 December 2026 · Claude Code agent, blind solver. No specialist has checked this.

> **Correction by the lead, after a [referee's report](Q-REFEREE.md).** The text below is kept as first written.
>
> - **C stands, and is stronger than claimed.** Only the tensor waves' speed has to be at most $c$. Then $P/P_{GR}\ge1+\alpha_1/8$ (with $\gamma=1$), whatever constraints the medium has.
> - **A and B are FALSE as worded.** Remove the energy law, or both laws, from Einstein's action, and the exchange between conserved sources is still Einstein's. The missing law survives in the starting conditions. So "momentum law only" does **not** force extra waves. That needs energy bounded below for every starting condition.
> - "Locality" must mean that no influence travels outside a cone. A local-looking action isn't enough.
> - The pulsar comparison is fair for B's exact exchange, not for every medium with only a momentum law.

## Answer

| Case | Least $P/P_{GR}$ | Minimiser |
|---|---|---|
| A, no constraint (or mass only) | no such medium | none |
| B, momentum constraint only | $1+\tfrac54\xi(e)$ | GR plus a speed-$c$ scalar coupled to $T_{ii}$; unique for $e>0$ |
| C, both | exactly 1, for every $e$ | GR; unique for $e>0$ |

$$\xi(e)=\frac{\langle \dddot I_{kk}^2\rangle}{\langle \dddot Q_{ij}^2\rangle}=\frac{e^2(4+e^2)}{64\,(1+\frac{73}{24}e^2+\frac{37}{96}e^4)}\le 3/170 .$$

PROVED under the assumptions below; the linear programme agrees (NUMERICAL).

## Assumptions

1. Two-source exchange, universally coupled to conserved $\rho,g_i,T_{ij}$. For a binary these totals include field stress, so $T_{ij}=\frac12\ddot I_{ij}$ at leading order. No strong-field charges, so no dipole.
2. Pole residues are positive. All speeds satisfy $0<c_a\le c=1$.
3. **Locality.** Disturbances stay inside a finite cone, and constraint fields outside it depend only on conserved charges. This is essential: without it, case C has minimum 0, because 1PN data say nothing about the helicity-2 strength.
4. "No mass constraint" means that sources enter the Hamiltonian linearly, apart from the momentum constraint. The static response to $(\rho,\tau)$ is then positive semidefinite.

## Set-up

Let $n=\omega/k$. Conservation leaves $\rho$, $\tau=P_{ij}T_{ij}$, $g_\perp$ and $\sigma=T^{TT}$, with $P_{ij}=\delta_{ij}-\hat k_i\hat k_j$. Write $S=\frac12\,8\pi G\,F/k^2$ with

$$F=F_{00}\rho^2+2F_{0\tau}\rho\tau+F_{\tau\tau}\tau^2+F_1g_\perp^2+F_2\sigma^2 .$$

GR has $F=\frac12(1-n^2)\rho^2+\rho\tau-2g_\perp^2+\sigma^2/(1-n^2)$.

**1PN conditions** ($n\to0$): $F_{00}=\frac12-\frac12n^2$, $F_{0\tau}=\frac12$, $F_1=-2$. Nothing fixes $F_2$ or $F_{\tau\tau}$.

**Locality conditions** ($n\to\infty$). Take $T_{ij}=\ddot q_{ij}$, $g_i=-\partial_j\dot q_{ij}$, $\rho=\partial_i\partial_jq_{ij}$ with $q$ compact. These sources are compact and conserved. The response then has support in a cone, so at fixed $\omega$ it is analytic in $\vec k$ at $\vec k=0$. Isotropy leaves two constants there, multiplying $T_{ij}T_{ij}$ and $T_{ii}^2$. All helicities are tied together.

Let the residues at $n^2=c_a^2$ be $z_a$ (tensor), $w_a$ (vector) and a positive matrix $R_a$ on $(\rho,\tau)$. Let $Z=\sum z_a$, and let $a_2$ be the $T_{ii}^2$ constant. Then $F_2=\sum z_a/(c_a^2-n^2)$, $F_1=-2Z+\sum w_a/(c_a^2-n^2)$, $F_{0\tau}\to a_2$, $\sum R_{\tau\tau}=Z/2-a_2$, and the $n^2$ term of $F_{00}$ is $a_2-Z$.

**Power.** Put $s_a=1/c_a$. In each scalar mode let $r_\rho,r_\tau$ be the couplings, $p=r_\rho/c_a^2-r_\tau$, and $A,B,D$ the residues for $p^2,\,pr_\tau,\,r_\tau^2$. Averaging over directions,

$$\frac{P}{P_{GR}}=\sum z s^3+\tfrac12\sum w s^5+\sum s^3\Big[\tfrac13A+\tfrac52\xi\big(\tfrac19A+\tfrac23B+D\big)\Big].$$

Every term is non-negative.

## Proof

**A.** $F_1(0)=-2$, but static response without a momentum constraint is non-negative. So A is empty. A mass constraint alone does not help.

**C.** The vector sum gives $Z=1+\zeta$, with $\zeta=\frac12\sum w s^2\ge0$. All speeds are at most 1, so $P/P_{GR}\ge\sum zs^3+\frac12\sum ws^5\ge1+2\zeta\ge1$. GR attains it. Equality forces $w=0$, $Z=1$ and tensor speed 1. The remaining sums give $\sum A=\frac32\zeta$ and $\sum B=-\frac12\zeta$, so $A=B=0$. For $e>0$ the bracket then forces $D=0$, and all of $F$ equals GR. At $e=0$, extra scalars coupled to $T_{ii}$ are silent, so the minimiser is not unique.

**B.** Static positivity with $F_{00}(0)=F_{0\tau}(0)=\frac12$ needs $F_{\tau\tau}(0)=\sum Ds^2\ge\frac12$. With $a=\frac13+\frac5{18}\xi$, each mode obeys

$$s^3\big(aA+\tfrac53\xi B+\tfrac52\xi D\big)\ge\tfrac53\xi B+\tfrac52\xi s^2D .$$

This holds if $(\frac53\xi)^2(s^3-1)^2\le10a\xi\,s^5(s-1)$. The ratio $(s^3-1)^2/[s^5(s-1)]$ is below 4 for $s>1$ (numerically at most 1.545), and $\xi\le3/170$, so it does. Summing gives $P/P_{GR}\ge1+(2-\frac56\xi)\zeta+\frac54\xi$. For $\xi>0$, equality forces $\zeta=0$, $A=B=0$, $s=1$, $D=\frac12$. The minimiser is

$$F=F_{GR}+\tfrac12\,\frac{T_{ii}^2}{1-n^2}.$$

This exchange is stable, and invisible at 1PN. I have not built a local Lagrangian for it that lacks a mass constraint. So the bound in B is proved, but whether a strict B theory reaches it is open.

## Checks (NUMERICAL)

`l_blind_power.py`:
- The covariant GR kernel, averaged over angle and orbit, reproduces the Peters-Mathews formula at $e=0,0.088,0.617,0.9$ to rounding.
- A massless scalar on $\rho$ gives $(\frac13+\frac5{18}\xi)/c^7$. A direct sum over two point masses, with no multipole expansion, tends to $\frac13$ (0.99994 of it at $v=0.01$).
- One vector on $g_i$ gives $1/(2c^5)$ from helicity 1, plus $c^2$ times the scalar value. Brute force agrees at $c=1$ and $0.6$.

`l_blind_lp.py` minimises over 36 speeds and 360 scalar couplings per speed. A is infeasible, C gives 1.0, and B gives $1+\frac54\xi$ with the minimisers above. Dropping locality gives 0. Allowing speeds up to 2 gives $1/8$, so the light-speed limit is needed.

## Pulsars

| System | Measured | C, least | B, least |
|---|---|---|---|
| Double pulsar, $e=0.088$ | 0.999963(63) | 1 | 1.000592 |
| Hulse-Taylor, $e=0.617$ | 0.9983(16) | 1 | 1.01471 |

Sources opened: Kramer et al., arXiv:2112.06795, Eq. (48), $1.3\times10^{-4}$ at 95%; Weisberg and Huang, arXiv:1606.02744. B's minimum is about 10 standard deviations high in each. This uses the published GR masses and assumes that the non-linear 1PN terms also match. C at its minimum fits both. In C, $\zeta$ and $\sum zs^3-1$ are both bounded at about $10^{-4}$ by the double pulsar.

## What it leaves open

- Does a local, stable theory with only a momentum constraint attain the B bound?
- Do strong-field charges leave the bound intact? Dipole power is positive, but such charges also change the 1PN orbit.

**Verdict:** alive. The result is a compact sum-rule argument. I made no literature search, so it may be known.
**Chance a further round gives something specialists would use:** 30 out of 100.
**Best next calculation:** test the bound against the published Einstein-aether power formula with $\alpha_1=\alpha_2=0$ and all speeds at most $c$.
**What would change my mind:** a stable, local, subluminal theory with GR's 1PN limit and $P<P_{GR}$, or a flaw in the $k\to0$ analyticity step.
