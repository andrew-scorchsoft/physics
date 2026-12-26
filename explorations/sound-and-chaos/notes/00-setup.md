# Shared brief: scrambling speed, equilibrium and Fisher information
Setup (n>=2 planar directions, d=n+1, AdS radius 1, A=16 pi G). Action (1/A) int sqrt(-g)[R - |dphi|^2/2 - U(phi) - Z(phi)F^2/4], K=1/Z, neutral scalars.
Metric ds^2=b^-2[f(-dt^2+dz^2)+dx_n^2], b_z=q f, q(0)=f(0)=1, horizon b_h. C=-(log f)_z/b^n, C_h=4 pi T/b_h^n, C_0=C(0).
Field eqs: b q_b/q=u=b^2|phi_b|^2/(2n); f_b=-C b^n/q; C_b=-Q^2 b^(n-2)K/q; r=q f/b^d; n r_b=X/(q b^(n+2)), X=U+Q^2 b^(2n)K/2; w=-bC_b/C>=0.
Thermo: s=4 pi/(A b_h^n), rho=Q/A, Ts=C_h/A, energy density eps=n C_0/(d A), eps+P=C_0/A, H=C_0/C_h=1+mu rho/(Ts).
Butterfly velocity: delta:=2n v_B^2 = C_h b_h^d/q_h.
Constrained homogeneous scalar operator L (metric response included): L chi = -(b r chi_b)_b+[Hess X/(q b^(n+2)) - (r e e^T)_b/n]chi, e=b phi_b.
Form for chi=eta e: E[eta]=int_0^bh [eta^2 e.Le + b r|e|^2 eta_b^2]db, e.Le=-n[C(n-1+u+w)]_b.
Known (Gravity 05): E[sqrt f]/(n C_h)=(n-1)H+delta/2-(3n-1)J/2, J=int_0^1 (C/C_h)d(1-f)>=1. E>=0 (stability) gives 2n v_B^2>=(3n-1)J-2(n-1)H, hence
 v_B^2 >= (n+1)/(2n) - ((n-1)/n) mu rho/(Ts). Also u,w>=0 gives v_B^2 <= (n+1)/(2n).

NEW (found today, checked numerically at 1e-7 on one exact neutral family, n=2, four trial shapes):
Take time-symmetric homogeneous initial data phi(b) with area radius 1/b, fixed b_h and Q. The Hamiltonian constraint is linear and gives the mass explicitly:
 C_0[phi]=d{ b_h^-d + int_0^bh [X(phi(b),b)/(n q)+d] b^(-d-1) db }, q(b)=exp(int_0^b b|phi_b|^2/(2n)).   (*)
Static solutions are its critical points, and E[eta]=(n/d) d^2/deps^2 C_0[phi+eps eta e]. So E is the second variation of energy at fixed entropy and charge.
If the brane is dual to the Gibbs state sigma, relative entropy per volume D(rho||sigma)=beta*(eps-Ts-mu rho difference), so E = A T F with F the Fisher information density of the trial family, giving the candidate identity
 2n v_B^2 = (3n-1)J - 2(n-1)H + (2/n) F/s.
All of this is AI-derived and unreviewed. Treat it as a hypothesis to test.

Rules: work only in your own subfolder of this directory. Python: ../../venv/bin/python (numpy, scipy, sympy, mpmath, matplotlib). Machine has 4 cores shared by 5 agents: use 1 thread, scripts of about a minute. Do not touch the git repo, email or publish anything, or put personal/project details in web queries. Literature: curl https://arxiv.org/pdf/ID then pdftotext works, as does https://export.arxiv.org/api/query. Be adversarial and honest: separate PROVED / NUMERICAL / CONJECTURE / FALSE. Quote sources you actually read. Write a report.md in your folder and return a summary under 700 words with the exact statements, hypotheses and any errors found in this brief.
