# Statement to verify (nothing here is assumed true)
G=c=1. x=ln r, v=m/r, y=4 pi r^2 p, z=4 pi r^2 eps, w=y+z, E=1/(1-2v), g=(v+y)E, k=deps/dp >= k0=1/s.
v'=z-v, y'=2y-wg, z'=2z-k w g, X'=-(g^2+(4v+2y)E)+X(3-g-wE)+k X(g-X), X->3/k at r->0.
X=c_s^2 dln(zeta)/dln r, zeta=r^2 e^{-nu} xi the zero-frequency radial displacement. Stable <=> X>0 up to and at the surface.
Density jump (rapid conversion): state moves along d=(0,0,-wg,X(g-X)) with v,y fixed.
Completion: from any interior state continue outward with k=k0 until p=0. Terminal data C_T=v, X_T, z_T, J_T=X_T z_T/(g_T-X_T).
Along a real star, dF_T/dx=(k-k0) d.grad(F_T) for every smooth F of terminal data.
Reachable interior states with X>0: v>=z/3, z>=y/s, y(1-q)<v(3q-1) with q=sqrt(1-2v), so v<4/9, and X<=max(3s,g).
Barrier: Good={zeta has a node or X_T<0} U {C_T<=c(J_T)}. M=J/(J+J0). c piecewise linear in M through the vertices for J>=0 and for J<=J_v (M>=last vertex), and for J in [J_v,0) polynomial sum p_i (J-J_v)^i, J_v=J0*M_last/(1-M_last).
 s=1:   J0=1,  vertices (M,c): (0,.35405),(1,.3272),(2.25,.3095); p=.3095,-.0036,-.1053,.1749,-.1767,.0491
 s=1/3: J0=.6, vertices (0,.27074),(.5,.2588),(1.6,.2269);      p=.2269,-.0336,.0274,-.0342,-.0066
V(C0), C0=c(0): from EVERY boundary terminal point (Sheet I: X_T=0, C0<=C<=4/9; Sheet II: C=c(J), 0<=X_T<=max(3s,g)), 0<z_T<=3C, integrating inward with k=k0,
 the trajectory leaves the reachable set at a finite t1 (t=-x), and P=-d.lambda>0 for 0<t<=t1, lambda=gradient of the outward boundary functional pulled back by the adjoint equation.
Claim: V(C0) => every strictly stable star has M/R<=C0. Reported: V holds for C0=.35405 (s=1) and .27074 (s=1/3).
