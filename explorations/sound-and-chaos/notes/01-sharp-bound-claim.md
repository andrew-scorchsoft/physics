# Claim to referee (status unknown)
Setup and notation: see BRIEF.md "Setup" (ignore the NEW block). n>=2, d=n+1, k=n-1. Static planar black brane, neutral scalars on a flat target, one electric flux, Z>0, regular nonextremal horizon, no fixed nonzero scalar source (e=b phi_b must be an allowed UV variation), u->0 in the UV.
Claim A. If the constrained homogeneous scalar form satisfies E[eta]>=0 for all admissible eta, and a:=(k/d) mu rho/(Ts) < 1, then
   v_B^2 >= (n+1)/(2n) exp[-2a/(1-a)].
Claimed proof. x=1-f, tau=-log f, c=C/C_h>=1, H=C_0/C_h=1+mu rho/(Ts), g=u+w, R=C b^d/q.
 (i) dR/dx=d-g, R(0)=0, R(1)=2n v_B^2, R>=0, so int_0^x g<=d x.
 (ii) For eta(0)=1, eta=O(sqrt f): E>=0 reads kH >= int c[k(-(eta^2)')+gG+2w eta'^2]dtau, G=-(eta^2)'-2eta'^2, '=d/dtau.
 (iii) t1=2a/(1-a); eta=1-(1-a)tau/2 for tau<=t1, (1-a)exp[-(tau-t1)/2] after. Then int gG dtau<=k(H-1)=d a.
 (iv) W=G e^tau is nondecreasing to t1 then constant W1. By parts with (i): int gW dx >= W1(int g dx - d x1)+d int_0^{t1}G dtau, x1=1-e^{-t1}; the last integral equals a. Hence int_0^1 g dx<=d x1 and R(1)>=d e^{-t1}.
Claim B. It is the infimum: RN (u=0) to b1, then u=d,c=1,R=beta for log(1/f) growing by t, then u=0,c=1, is stable iff t<=2a/(1-a), and beta->0 reaches the bound; smooth states with u>0, Z>0 approach it.
Claim C. For a>=1 the infimum over stable states at fixed mu rho/(Ts) is 0.
