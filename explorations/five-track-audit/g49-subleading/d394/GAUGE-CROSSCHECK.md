# Independent combined tangent-gauge / metric-block check

1 January 2027. Root Dot independently checked the simultaneous null-plane and block-metric ideas while the two corresponding agents worked. This is an exact affine-metric algebra result, not a string source Ward proof.

Use complexified Lorentz tangent metric \(\eta_T\), normal Euclidean metric, and two full null momenta with independent tangent restrictions on a maximally isotropic tangent two-plane. Put the tangent momentum columns in \(P\), normal in \(N\), and tangent reference covectors in raised-vector columns \(L\), so \(P^T\eta_T L=I_2\), \(L^T\eta_T L=0\). For affine two scalar polarisation deformations \(e_i=\eta-p_i\ell_i^T-\ell_i p_i^T\), write \(D=\mathrm{diag}(s,t)\), \(c=1+s+t\). The mixed-notation tangent metric endomorphism and raised tangent-normal block are

    A = c I - P D L^T η_T - L D P^T η_T ,
    B = -L D N^T ,
    C = c I_normal.

Then \(A L=L(cI_2-D)\), and \(A^{-1}B=-L(cI_2-D)^{-1}D N^T\) when the indicated eigenvalues are nonzero. Since the image is entirely in the same isotropic plane, \(B^T\eta_T A^{-1}B=0\) **exactly**. Thus the normal metric Schur complement has no off-diagonal reference correction for any small affine parameters, not just at the mixed Hessian. The determinant on the tangent space is \(\det A=(c-s)^2(c-t)^2\): the quotient by the preserved maximal isotropic plane is dual with the same diagonal factors. This exact statement does not require any additional hard amplitude assumptions. An independent rational/complex fixture verifies every identity in [check_combined_gauge.py](check_combined_gauge.py).

**Important negative control:** the full metric volume has reference-dependent affine coordinate Jacobian relative to a uniform scale: \(\sqrt{\det G}/\sqrt{\det(c\eta)}=(1+s)(1+t)/c^2\). Its log mixed derivative at zero is 2, not zero. The reference correction to the separation mass can vanish while the measure still requires coordinate/vertex transport. This is an affine path, not the second-order solution of the Einstein/string-frame source transformation; no physical contribution is assigned to the number 2. Treat it as a warning to include the coordinate Jacobian and nonlinear metric map once, not a direct dilaton anomaly.

What remains is to establish the common physical coordinate/BRST Ward identity on all sewn regions, including retained exceptional fields, and actual source normalization. The reference trick cannot bypass either. No specialist has reviewed this.
