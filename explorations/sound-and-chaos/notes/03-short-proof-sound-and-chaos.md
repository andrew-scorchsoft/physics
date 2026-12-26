# Short proof: stability orders sound and chaos (26 December 2026)
Status: **superseded.** Steps 1 and 2 are wrong when a source is on, because C_0 stands for two different quantities. The errors cancel, so the results stand. The correct proof is in Gravity 07, Section 2. Notation as in `00-setup.md`; lambda = d ln b_h; e = b phi_b; e.e = 2n u.

**Hypothesis (S).** At fixed horizon radius and charge, the static state minimises the energy functional C_0[phi; b_h, Q] to second order among homogeneous perturbations that keep the scalar source fixed.

**Step 1. What thermodynamics gives.** eps+P = C_0/A and A eps = (n/d) C_0 up to constants fixed by the source. Move along the family at fixed s/rho and fixed source. Then d(eps)/dlambda = -n(eps+P), so
  d^2 C_0/dlambda^2 = n d C_0 (1+c_s^2).

**Step 2. What a trial family gives.** Take b_h -> (1+lambda) b_h, Q -> Q(1+lambda)^(-n), phi -> phi + lambda(zeta-1)e with zeta(0)=1.
- zeta=0 is a pure rescaling, so its second derivative is exactly d^2 C_0.
- The rescaled configuration is again static, so there is no term linear in zeta.
- The rest is the second variation at fixed b_h and Q, which is (d/n)E[zeta].
Trial value: d^2 C_0 + (d/n) E[zeta].
By (S) the true family minimises, so **n c_s^2 <= 1 + E[zeta]/(n C_0)**.

**Step 3. zeta=1 (profile unchanged), neutral.** E = -n C_0 u_h, so **n c_s^2 <= 1-u_h <= 1**. The middle expression is the Gubser-Nellore adiabatic formula, so on stable branches that approximation is an upper bound. Direct check without E: dC_0/dlambda = d U_h/(n q_h b_h^d) = -d C_h. Differentiating with phi(b) fixed, and b U_b/U = 2u_h from the horizon equation, gives d C_h(d-u_h). This agrees.

**Step 4. zeta=sqrt f, neutral.** E/(n C_0) = (n-1) + n v_B^2 - (3n-1)/2. With u >= 0:

  **c_s^2 <= v_B^2 - (n-1)/(2n) <= 1/n.**

So v_B > c_s strictly for n >= 2. This is Lucas's conjecture (1710.01005, eq. 4) and the Cherman-Cohen-Nellore bound (0905.0903) in one line, for this class only.

**Step 5. Sharper trial, any charge.** With S = (1-c_s^2)(eps+P)/(Ts) < 2,
  v_B^2 >= (n+1)/(2n) exp[2 - 2(n+1)/(n(2-S))].

**Known limits of the claim**
- It covers two-derivative gravity, neutral scalars and homogeneous states. v_B >= c_s fails with charge (Reissner-Nordstrom near extremality).
- Gauss-Bonnet and magnetic fields are outside the hypotheses.
- Finite boundary terms when chi ~ b^(d-s) need care. This is with the sound agent.
- 1705.07587 claims a proof of c_s^2 <= 1/d. Its potential appears to depend on the horizon position. Read it closely before saying so in print.
