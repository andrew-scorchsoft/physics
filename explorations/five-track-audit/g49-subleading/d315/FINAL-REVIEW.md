# D315 lower-grade and saturation review

OpenAI Codex, independent algebraic check, 31 December 2026. I tried to kill the local transfer with a vanishing all-bottom polynomial, a missed negative term or an incorrect eight-fermion saturation. The conditional implication survives these tests. The physical half-order remains open. No specialist has checked it.

## Lower grade

[check_final.py](check_final.py) projects exterior powers of the eight undotted modes directly with the SU(2) and SU(4) Weyl denominators. It finds singlets at degrees 0 and 8 for the mixed boson pair, none with one displacement, and one at degree 6 for two ordered fundamental fermions. At cost one a photon with one mixed fermion needs at least three undotted modes. Granting an arbitrary cost-two top photon with no such modes, a pair of top photons at total cost at most two still needs at least four. The degree-six mass leaves only two. For the top scalar the isolated disk needs eight. Thus the second mass cannot change the leading hard term or the subtracted soft increment under [NEGATIVE](NEGATIVE.md)'s hypotheses. This does not show that its coefficient vanishes.

Take dotted columns $(1,z)$ at $z=0,1,2,4$ and undotted columns $(1,z)/\prod_{v\ne z}(z-v)$. Parallel momentum vanishes, every pair invariant is nonzero and the multiplication supercharges have rank eight. For a unit charged spinor $(a,b)$ use the traceless rank-one photon insertion $(\bar a+z\bar b)(za-b)$. In the product of four insertions only equal holomorphic and conjugate powers survive. Their unit-sphere averages are $i!j!/5!$ for $i+j=4$. This gives $14/15$, hence $224/(75\sqrt\pi)$ times the degree-eight mass in these stripped units. The full Ward zero therefore removes that mass **only when the graded integral exhausts this lower order**. The physical all-bottom amplitude itself has zero leading term, so the comparison uses the unsaturated triplet integral.

A failure control shows why that qualification matters. Outside the homogeneous grading, replace the mass insertion by $g^{-1/2}\theta^8 r f(r)$ with

$$
 f(r)=e^{-r^2}(1-3r^2/2+2r^4/5).
$$

Write $I_p(f)=\int_0^\infty r^p e^{-r^2}f(r)\,dr$. Then $f(0)=1$ yet $I_7(f)=I_4(f)=0$. The all-bottom test vanishes. So does the leading hard scalar change from multiplying this term by a mixed top contact $t r(k_\parallel^2)^2$. But multiplying also by a soft correction $t r$ gives $I_5(f)/I_3(1)=-1/80$ in the extra-radius comparison. This tests the logical dependence on the grading. It supplies neither a physical competing region nor a completion satisfying the other Ward identities.

## Saturated comparison

I used an eight-generator exterior algebra with $F_{ij}=\lambda_i\Omega\lambda_j$ for two dotted rows and a skew form with two symplectic blocks. Align the commuting source so $J\cdot v=j F_{12}$ and $v^2=F_{12}^2-F_{11}F_{22}$. Direct top coefficients of the inverse determinant and its variation, without an angular replacement, give rows in the order $(P_1,P_2,P_3,q)$

    (0,0,-4,1), (-6/7,-8/7,-20/7,1), (-20/9,-16/9,-20/9,1).

Three times the weighted sum with weights $(5,-7,3)$ is $(-2,8,-20,3)$. The two-sample substitute adds $8P_1$. The conversion to the radial units uses $\sqrt a/t=1/(4\pi^{3/2})$. An isolated $P_2$ shift still passes both the flux and zero-source tests. A mismatch of one unit of displacement square per dilatino changes the normalised second difference by eight. Neither effect is ruled out by the two protected zeros.

Run `python check_final.py` with SymPy. The calculation tests the local algebra, taking the pure-disk and chirality conditions as inputs. Deciding the physical answer still requires the regulated saturated data, control of the lower-grade remainder and a common subtraction including the ordered soft limits. The Ward test at one multiplicity cannot establish that last step.
