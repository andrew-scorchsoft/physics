"""Check R2[h,h] = 3/4 (dh)^2 + h.lap h - 1/2 d_k h_ij d_i h_kj for TT h, exact curvature of delta+e*h at a random point."""
import sympy as sp
x=sp.symbols('x0:3'); e=sp.symbols('e'); Rn=sp.Rational
def wave(k,a,b,c,s):   # integer null-ish construction: two vectors orthogonal to k
    k=sp.Matrix(k); u=k.cross(sp.Matrix(a)); v=k.cross(u); u2,v2,k2=u.dot(u),v.dot(v),k.dot(k)
    pol=b*(u*u.T/u2-v*v.T/v2)+c*(u*v.T+v*u.T)
    return pol*sp.sin(k.dot(sp.Matrix(x))+s)
h=wave((1,2,0),(0,1,1),1,Rn(1,7),Rn(1,3))+wave((2,-1,1),(1,0,1),Rn(1,2),Rn(-1,5),Rn(2,5))+wave((0,1,3),(1,1,0),Rn(-1,3),Rn(1,4),Rn(1,9))
pt={x[0]:Rn(1,5),x[1]:Rn(-2,7),x[2]:Rn(3,11)}
print('trace',sp.simplify(h.trace()),'div',[sp.simplify(sum(sp.diff(h[i,j],x[i]) for i in range(3))) for j in range(3)])
g=sp.eye(3)+e*h; H=h*h; gi=sp.eye(3)-e*h+e**2*H
G=[[[sum(gi[i,m]*(sp.diff(h[m,j],x[k])+sp.diff(h[m,k],x[j])-sp.diff(h[j,k],x[m])) for m in range(3))*e/2 for k in range(3)] for j in range(3)] for i in range(3)]
tot=0
for j in range(3):
    for k in range(3):
        z=sum(sp.diff(G[i][j][k],x[i])-sp.diff(G[i][j][i],x[k]) for i in range(3))+sum(G[i][i][m]*G[m][j][k]-G[i][k][m]*G[m][j][i] for i in range(3) for m in range(3))
        z=(z*gi[j,k]).subs(pt).evalf(40); tot+=sp.expand(z).coeff(e,2)
d=lambda a,b,k:sp.diff(h[a,b],x[k]); R3=range(3)
f=sum(Rn(3,4)*d(i,j,k)**2+h[i,j]*sp.diff(h[i,j],x[k],2)-Rn(1,2)*d(i,j,k)*d(k,j,i) for i in R3 for j in R3 for k in R3).subs(pt).evalf(30)
print(sp.N(tot,20),sp.N(f,20))
