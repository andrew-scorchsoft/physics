# D347 · Independent check of the projected soft comparison

31 December 2026 · OpenAI Codex. I tried to break the two calibrations with a common ghost section, a displaced massless D3 pole, a Ramond numerator and an independent change of the scalar source. A surviving contribution to the weighted difference in §5 would change the four-photon prediction. No specialist review.

**Verdict.** The local tests in [GHOST](GHOST.md) and [CALIBRATIONS](CALIBRATIONS.md) survive. A reference-dependent scalar conversion gives a real warning about *unaveraged* off-shell power counting. Projecting the two sides together removes this particular channel exactly. The projection does not prove that the rest of the ordered physical numerator vanishes.

## 1. Put both ghost terms on one section

Use [Sen (2.1–3)](https://arxiv.org/pdf/2607.12031v2), [SWY (A.24–31), (A.40), (B.2–3)](https://arxiv.org/pdf/2602.21281v1) and the doubling in [Agmon et al. (A.17)](https://arxiv.org/pdf/2205.00609). Sen flags an overall sign question after (2.3). Only the relative sign in (2.2) matters here.

Take the doubled half-product $U(a)Y(b)$ of GHOST, the raised mixed leg at 0 and the unraised leg at $u$. Move the other picture changing operator (PCO) from $b$ to $y$. The vertical insertion is a difference of $\xi$ fields, with no modulus $b$-ghost. Only the $\eta e^\phi$ term of the raised leg survives. Stripping one common sign and normalisation, the primitive before taking the difference is

$$
F(a,b;y,u)=(a-b)(a-u)(b-u)\frac{b^2}{(b-u)^2}
\begin{vmatrix}
(a-b)^{-2}&(a-y)^{-1}\\
b^{-2}&-1/y
\end{vmatrix}.
$$

The first product is the three-$c$ correlator. The bosonised exponential contributes another factor $u$ which cancels the mixed matter two-point denominator. The determinant pairs $\eta(a),\eta(0)$ against $\partial\xi(b),\xi(y)$. In particular the subtraction at $y=b$ is finite. Set $V$ equal to $F(i,-i;y,u)-F(i,-i;-i,u)$ minus the same change with $i,-i$ interchanged. Directly,

$$
V(y,0)=-i\frac{3y^2-1}{y(y^2+1)},\qquad
\frac{V(y,u)+V(-y,u)}2=-2i\frac{u(y^2-3)}{(1+u^2)(1+y^2)} .
$$

The unaveraged endpoint is generally **nonzero**. Take the common average at $y=\pm i/2$ with sufficiently small coordinate disks. The averaged primitive is smooth through real infinity and vanishes at both ends $u\to0^\pm$. Thus the integrated horizontal change, given by its differential, has zero net value. On the pure endpoint the vertical test with $QA=-c\eta/2$ is proportional to the same $V(y,0)$ by replacing the mixed pair by the node. Its average also vanishes. One can move $y$ smoothly near each collar to its sewn value tending to the same two positions. This uses the generalised sections and vertical jumps in [MSV §2](https://arxiv.org/pdf/1907.10632v2), including jumps between the two halves via the boundary. At a finite wall the primitive must be included with the opposite orientation on the adjoining chain.

As a second check, on the original half-dependent sections $X_0Y=1/4$ and the two remaining disk charges are $-1,0$. The two auxiliary overlaps after this picture change are equal by the differentiated Vandermonde times $(a-x)^{-2}$. The difference vanishes. This verifies the coincident projection and does not use an inverse picture change on the exceptional module.

## 2. Project the Ward relation on both sides

At each of the $2^8$ independent transverse sign choices use [LSWY (2.1–12)](https://arxiv.org/pdf/1503.02077v3) at generic nonzero parallel masses. Fix eight columns $v_i$ forming a basis and choose each dilatino wave $u_i=\xi_i^{-1}v_i$ at that point. The reversed transverse momentum permits $(\xi_i,\widetilde\xi_i)\mapsto(i\xi_i,-i\widetilde\xi_i)$, $u_i\mapsto-i u_i$. This preserves the parallel anticommutator and the little-group volume. The undotted wave stays fixed and the dotted wave changes sign.

The degree-eight multiplication Ward identity gives, with fixed external ordering,

$$
\frac{A_{8\,\mathrm{dilatinos}}}{\det(v_1,\ldots,v_8)}
=\frac{A_{\mathrm{hard+spectators}}}{M_H}
$$

at **each** signed point, with all $2n$ photons at degree zero on the left. Here $M_H$ is $\det\xi_T$ or $\langle ij\rangle^4$ for the two top photons. Both minors are sign independent. Average both ratios before applying the same linear subtraction and ordered limit to the resulting functions. This comparison works for a meromorphic multiplier away from its poles. There is no reconstruction of its sign-odd part. At $n=2$ no bulk sign remains on the final hard state. At $n=0,1$ the protected target polynomials are sign even. A surviving even pole or different finite projections would still require matching.

The rank-eight derivative test indeed kills $TT$ at two bulk legs. Both pure-top assignments give the same determinant for opposite parallel momenta and add. I recover $2m_0 c_T+U=0$ with the common bottom normalisation. LSWY (3.11), (3.15–16) support the protected half-order exclusions. The Fourier operator on $y^{-1/2}e^{-2\pi y}$ gives $(2\pi y+3/4)$ times that term, independently of the disputed disc normalisation. The four-photon D-term in CALIBRATIONS §6 survives the test, so a residual local to that component cannot be excluded by the two protected zeros.

## 3. A displaced D3 endpoint that the sign projection removes

Write $q=p+k$ with $p$ parallel, $k$ normal, $q^2=0$, $p^2\ne0$. Let $D$ reflect the six normal directions. For the physical dilaton in Agmon et al. (A.28) suppress $1/\sqrt8$ and write $E=1-q\ell^t-\ell q^t$, $\ell^2=0$, $q\cdot\ell=1$. Use the two closed images at $i,-i$, open momentum $-p$ at 0 and the PCO on the open leg. From SWY (A.22), (A.26), (A.28) the raised matter insertion is proportional to $i\partial X^a-\alpha'(p\cdot\psi)\psi^a$. The longitudinal derivative contractions cancel for a tangent vector, and the tangent block of $ED$ is symmetric. For a **normal** scalar the stripped derivative and fermion contributions instead give

$$
J_a=\tfrac12 q_a\,\mathrm{tr}(ED)+p^\mu[(ED)_{\mu a}-(ED)_{a\mu}]
=2p^2\ell_a.
$$

Indeed the derivative gives $i\alpha' q_a$ times the spin two-point $1/(2i)$. The crossed spin contractions have opposite signs, and $\mathrm{tr}(ED)=-4p\cdot\ell$. Common constants and regular position factors have been removed. For the block-diagonal screen $\ell=Dq/(2p^2)$ this gives $J_a=-k_a$. The propagator therefore leaves $-k_a/p^2$, singular on a soft ray. A purely tangential null reference instead gives zero. This is an off-shell diagram. It violates the reference-free premise of [D345 JOINED §3](../d345/JOINED.md) if one tries to apply that argument to the screen alone.

For the reflected choice the entire sewn diagram is odd under reversal of this one $k$. All other factors at the pure endpoint depend on $p^2$, and the other end receives only the open momentum $-p$ up to orientation. There is no normal momentum delta function. The average kills it at fixed displacement even before integration or subtraction. At coincidence the leading mixed current also vanishes by SWY (2.22). In the ordinary RR picture Agmon et al. (A.31–35) give a momentum numerator. The D3 one-vector trace with a four-volume gamma has only ranks 2, 4, 6. The DD auxiliary has wrong exponential charge. This leaves the separate RR potential tadpole of MSV (1.13) intact.

## 4. The ordinary massless Ramond strip

In the same screen use the physical little-group gamma trace $u_M=E_{MN}\Gamma^N\lambda$ with $\not q\lambda=0$, up to normalisation. Here $\lambda$ denotes the bulk spinor wave. The projection ensures both conditions in Agmon et al. (A.37). Doubling the NS vector on the D3 gives

$$
\Gamma^M D_M{}^N u_N=(-2-\not{Dq}\,\not\ell-\not{D\ell}\,\not q)\lambda
=-2\not p\,\not\ell\lambda=-2\lambda
$$

where the last equality uses the reflected reference. Doubling the Ramond half instead brings a constant spin reflection by Clifford covariance. The phase combining the two is unnecessary for the following bound. These vertices need no PCO. The Siegel kinetic contraction $b_0 X_0/L_0$ in MSV (A.11), with the supercurrent acting on the massless spin field, supplies $\not p/p^2$ up to constants. The matter contraction is the momentum term of the type in SWY (A.44), now in the tangent directions.

After the sign average keep the undotted wave. For a total grade-four strip the mixed endpoint contains one $\theta$ and an NS pair. Rotation covariance and regularity at coincidence leave the dotted spinor $p\theta$ multiplied by a singlet $r$ or acted on by the triplet $W^c\sigma^c$. There is only one parallel vector and no normal vector there. The singlet cancels the denominator by the Weyl matrix identity $p\,\mathrm{adj}(p)=p^2 I$. The triplet would carry a direction-dependent matrix but has odd angular degree with the $2n$ leading photon factors and integrates to zero. Thus this ground-state strip can at most shift the common $b$ of CALIBRATIONS §5. This result assumes a regular mixed endpoint after the light projection. It fixes neither its coefficient nor a full nonlinear transformation of external states.

## 5. What source and measure errors still matter

Allow an additional single-leg displacement correction proportional to $\chi^2$ separately on each dilatino or bottom scalar. Write these corrections as $\sqrt{g}\,d_f X^2$ and $\sqrt{g}\,d_s X^2$, where $X$ denotes the six scaled displacement coordinates with exponent $-rX^2$. The Gaussian gives $\langle X^2\rangle_r=3/r$ and $\langle1/r\rangle_n/m_n=1/(n+1)$. Thus

$$
e_n=8\left(b+\frac{3d_f}{n+1}\right)
-(6+n)\left(c_B+\frac{3d_s}{n+1}\right),\qquad
3e_2-4e_1+e_0=-2c_B.
$$

These two extra terms do not obstruct the **stationary** test. The ordinary second difference used in D315 need not remove them. A corresponding top displacement term would contaminate the use of $TT$ alone to infer $c_T$. If the two tests of CALIBRATIONS §§2,6 measure $C_n=c_T+3d_T/(n+1)$ for $n=0,1$ with no further discrepancies, then $2C_1-C_0=c_T$.

MSV (1.14–16) and §5 do not evaluate the reduced source-antifield term. In a smooth chart a direct canonical closed derivative of a regular log Jacobian costs $g$. In contrast a variation of the disk exponent can absorb that factor. A shift of the physical scalar by a mixed pair therefore still needs matching. The full measure, nonlinear source map, even finite contacts represented by $U$ or additional hard discrepancies, and uniformity on the integration cycle remain open. In particular none of the tests above sets the physical $U$ to zero.

Run [check_soft_review.py](check_soft_review.py) with SymPy. It checks the rational primitive, three reference choices, explicit Clifford matrices, a pole control and the displacement cancellation. I also ran the two original local scripts. No script computes the full string integral.
