"""Theorem C for every l: R_vAvB of an odd TT wave = -(2/mu) (d_t+d_r)^2 (r P_h')  D_(A X_B) with l symbolic, v=d_t+d_r.
h_rA=(p/r)X_A, h_AB=(2/mu)(r p)' D_(A X_B), p(t,r) with p_tt=p_rr-lam p/r^2; K_ij=h_ij,t/2 so P=p_t/2.
X_phi=sin Y_th, Y any solution of Legendre's equation (axisymmetric).  Under a minute."""
import sympy as sp, itertools
t,r,T,f=sp.symbols('t r theta phi'); lam=sp.symbols('lam'); mu=lam-2; co=(t,r,T,f); s,ct=sp.sin(T),sp.cos(T)/sp.sin(T)
y0,y1=sp.symbols('y0 y1'); a=sp.symbols('a0:9'); b=sp.symbols('b0:9')     # Y,Y_th ; d_r^k p ; d_r^k p_t
def dd(e,i):
    out=sp.diff(e,co[i])
    if i==2: out+=sp.diff(e,y0)*y1+sp.diff(e,y1)*(-ct*y1-lam*y0)
    if i==1: out+=sum(sp.diff(e,a[k])*a[k+1]+sp.diff(e,b[k])*b[k+1] for k in range(8))
    if i==0:
        out+=sum(sp.diff(e,a[k])*b[k] for k in range(9))
        for k in range(6):
            c=sp.diff(e,b[k])
            if c!=0:   # d_r^k (p_rr - lam p/r^2)
                w=a[k+2]-lam*sum(sp.binomial(k,j)*sp.diff(r**-2,r,k-j)*a[j] for j in range(k+1)); out+=c*w
    return out
g=sp.diag(-1,1,r**2,r**2*s**2); gi=g.inv(); R4=range(4)
G=[[[sum(gi[i,m]*(sp.diff(g[m,j],co[k])+sp.diff(g[m,k],co[j])-sp.diff(g[j,k],co[m])) for m in R4)/2 for k in R4] for j in R4] for i in R4]
def cov(Q,rank):
    out={}
    for idx in itertools.product(R4,repeat=rank):
        for k in R4:
            v=dd(Q[idx],k)
            for q in range(rank):
                for m in R4:
                    if G[m][idx[q]][k]!=0:
                        j=list(idx); j[q]=m; v-=G[m][idx[q]][k]*Q[tuple(j)]
            out[idx+(k,)]=sp.expand(v)
    return out
X=s*y1; DX=(dd(X,2)-2*ct*X)/2                  # X_phi, D_(theta X_phi)
h={i:sp.Integer(0) for i in itertools.product(R4,repeat=2)}
h[1,3]=h[3,1]=a[0]/r*X; h[2,3]=h[3,2]=2/mu*(a[0]+r*a[1])*DX
d2=cov(cov(h,2),3)
print('trace-free, divergence-free:',[sp.simplify(sum(gi[i,i]*cov(h,2)[i,j,i] for i in R4)) for j in R4])
print('wave equation:',sp.simplify(sum(gi[i,i]*d2[1,3,i,i] for i in R4)),sp.simplify(sum(gi[i,i]*d2[2,3,i,i] for i in R4)))
Rm=lambda a_,b_,c_,d_:(d2[a_,d_,b_,c_]+d2[b_,c_,a_,d_]-d2[b_,d_,a_,c_]-d2[a_,c_,b_,d_])/2
E=sum(Rm(i,2,j,3) for i in (0,1) for j in (0,1))
v=lambda e:dd(e,0)+dd(e,1); P=b[0]/2
print('R_vAvB + (2/mu) v^2(rP) D_(A X_B) =',sp.simplify(sp.expand(E+2/mu*v(v(r*P))*DX)))
