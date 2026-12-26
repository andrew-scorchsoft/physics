import sympy as S
v,w,u,B,c,cp,U,m,X,f,mu=S.symbols('v w u B c cp U m X f mu')
Up=U*(3-v-U)/(v*(U-1))
G=lambda V,UU: UU*(2*UU-V)/(UU-1)
B0=G(v,U); B0p=S.diff(B0,v)+S.diff(B0,U)*Up
N=lambda B,u:B*(6-u)-4*u*v-B**2/u
uu=U-w; beta=B0+c*w; bv=B0p+cp*w+c*Up
I=bv*v*(uu-1)-c*uu*(3-v-uu)-N(beta,uu)
L0=-v*B0p-v*c*Up+v*cp*(U-1)-c*(3+v+U)-B0-4*v+(B0/U)**2+2*c*B0/U
print('split',S.simplify(S.together(I/w-L0-w*((c+B0/U)**2/(U-w)-v*cp))))
Xp=-4*v+3*X-X**2+v*X*mu; up=u*(3-u)-u*v*mu
print('8',S.simplify(up*X+u*Xp-N(u*X,u)))
print('EL',S.simplify(m*u*u*X*f+m*up*X*f+m*u*Xp*f+m*u*X*(X-3)*f-(3*m*u*X*f-4*m*u*v*f)))
print('E',S.simplify(m*u*u*X*f**2+m*up*X*f**2+m*u*Xp*f**2+2*m*u*X*(X-3)*f**2-m*u*f**2*(X**2-4*v)))
print('B0',S.simplify(B0p*v*(U-1)-N(B0,U)))
