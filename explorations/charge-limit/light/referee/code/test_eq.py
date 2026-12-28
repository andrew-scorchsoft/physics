# independent 4D tensor check of eq.so against sympy brute force, plus exact RN-AdS and AdS2xS2-type K
import sympy as sp, numpy as np, ctypes
L=ctypes.CDLL('code/eq.so'); LD=np.longdouble; vp=ctypes.c_void_p
t,ph,x,y=sp.symbols('t ph x y'); X=[t,ph,x,y]
def jets(f,pt):
    o=[f,sp.diff(f,x),sp.diff(f,y),sp.diff(f,x,2),sp.diff(f,x,y),sp.diff(f,y,2)]
    return [LD(str(sp.N(g.subs(pt),25))) for g in o]
def raw(met,ref,A,F,q,m2,pt):
    M=np.array(sum([jets(sp.sympify(f),pt) for f in met+[A,F]],[]),dtype=LD);B=np.array(sum([jets(sp.sympify(f),pt) for f in ref],[]),dtype=LD)
    E=np.zeros(7,LD);xi=np.zeros(1,LD);K=np.zeros(1,LD)
    L.raw(M.ctypes.data_as(vp),B.ctypes.data_as(vp),ctypes.c_longdouble(q),ctypes.c_double(m2),E.ctypes.data_as(vp),xi.ctypes.data_as(vp),K.ctypes.data_as(vp)); return E.astype(float),float(xi[0]),float(K[0])
def gm(m): return sp.Matrix([[-m[0],0,0,0],[0,m[1],0,0],[0,0,m[2],m[3]],[0,0,m[3],m[4]]])
def chris(g):
    gi=g.inv(); return gi,[[[sum(gi[a,d]*(sp.diff(g[d,b],X[c])+sp.diff(g[d,c],X[b])-sp.diff(g[b,c],X[d])) for d in range(4))/2 for c in range(4)] for b in range(4)] for a in range(4)]
def brute(met,ref,A,F,q,m2,pt):
    g=gm(met);gi,G=chris(g);_,Gb=chris(gm(ref)); N=lambda e: sp.N(sp.sympify(e).subs(pt),30)
    Gn=[[[N(G[a][b][c]) for c in range(4)] for b in range(4)] for a in range(4)]
    dG=[[[[N(sp.diff(G[a][b][c],X[d])) for d in range(4)] for c in range(4)] for b in range(4)] for a in range(4)]
    R=[[[[dG[a][b][d][c]-dG[a][b][c][d]+sum(Gn[a][c][e]*Gn[e][b][d]-Gn[a][d][e]*Gn[e][b][c] for e in range(4)) for d in range(4)] for c in range(4)] for b in range(4)] for a in range(4)]
    g_=g.applyfunc(N);gi_=gi.applyfunc(N);r4=range(4)
    Rl=[[[[sum(g_[a,e]*R[e][b][c][d] for e in r4) for d in r4] for c in r4] for b in r4] for a in r4]
    import itertools
    lo=np.array(Rl,dtype=float);gif=np.array(gi_.tolist(),dtype=float);up=np.einsum('abcd,ae,bf,cg,dh->efgh',lo,gif,gif,gif,gif);K=(lo*up).sum()
    Ric=[[sum(R[c][a][c][b] for c in r4) for b in r4] for a in r4]
    xi=[sum(gi[c,d]*(G[a][c][d]-Gb[a][c][d]) for c in r4 for d in r4) for a in r4]; xl=[sum(g[a,b]*xi[b] for b in r4) for a in r4]
    Dx=[[N(sp.diff(xl[b],X[a])-sum(G[c][a][b]*xl[c] for c in r4)) for b in r4] for a in r4]
    Al=[A,0,0,0];FF=sp.Matrix(4,4,lambda a,b:N(sp.diff(Al[b],X[a])-sp.diff(Al[a],X[b])));Fu=FF*gi_ # F_a^c
    F2=sum((gi_*FF*gi_)[a,b]*FF[a,b] for a in r4 for b in r4); FF2=FF*gi_*FF.T
    D=[N(sp.diff(F,X[a]))-sp.I*q*N(Al[a])*N(F) for a in r4]
    E=sp.zeros(4,4)
    for a in r4:
        for b in r4: E[a,b]=Ric[a][b]+3*g_[a,b]-(Dx[a][b]+Dx[b][a])/2-(2*(FF2[a,b]-g_[a,b]*F2/4)+2*D[a]*sp.conjugate(D[b])+2*sp.conjugate(D[a])*D[b]+2*m2*g_[a,b]*N(F)**2)
    sg=sp.sqrt(-g.det()); box=N(sum(sp.diff(sg*sum(gi[a,b]*sp.diff(F,X[b]) for b in r4),X[a]) for a in r4)/sg)
    sc=box-q**2*N(gi[0,0]*A**2)*N(F)-m2*N(F)
    Fs=sp.Matrix(4,4,lambda a,b:sp.diff(Al[b],X[a])-sp.diff(Al[a],X[b])); FU=gi*Fs*gi.T
    mx=N(sum(sp.diff(sg*FU[a,0],X[a]) for a in r4)/sg)  # nabla_a F^{a t}
    # paper: nabla_a F^a_b = iq[...] = 2 q^2 A_b F^2 ; b=t raised
    M=mx-2*q**2*N(gi[0,0]*A)*N(F)**2
    out=[E[0,0]/N(met[0]),E[1,1]/N(met[1]),E[2,2],E[2,3],E[3,3],-M*N(met[0]),sc]
    return np.array([float(sp.re(o)) for o in out]),float(N(sum(xl[a]*xi[a] for a in r4))),K
pt={x:sp.Rational(3,10),y:sp.Rational(2,5)}
met=[1+x**2*y+y**2,x**2*(1+y*x),1+x*y**2,x*y/3+y**2/5,2+sp.sin(x)*y];ref=[1+x*y,x**2*(1+y),1+y**2/3,x**2*y/4,1+x+y];A=sp.exp(x)*y+x**2;F=sp.cos(x+2*y)
a=raw(met,ref,A,F,1.7,-2,pt);b=brute(met,ref,A,F,1.7,-2,pt)
print('kernel',a);print('brute ',b);print('max diff',np.abs(a[0]-b[0]).max())
# RN-AdS spherical, x=theta,y=r with ref=itself
mu,rp=1.3,0.7
f=y**2+1+sp.nsimplify(mu)**2*sp.nsimplify(rp)**2/y**2-sp.nsimplify(rp)/y*(sp.nsimplify(rp)**2+1+sp.nsimplify(mu)**2)
met=[f,y**2*sp.sin(x)**2,y**2,sp.Integer(0),1/f];pt={x:sp.Rational(9,10),y:sp.Rational(11,10)}
r=raw(met,met,mu*(1-sp.nsimplify(rp)/y),sp.Integer(0),2.0,-2,pt);r0=1.1
M2=rp*(rp**2+1+mu**2);Q2=mu**2*rp**2
fpp=lambda r:2+6*Q2/r**4-2*M2/r**3; fp=lambda r:2*r-2*Q2/r**3+M2/r**2; f0=lambda r:r*r+1+Q2/r**2-M2/r
print('RN-AdS resid',np.abs(r[0]).max(),'K',r[2],'exact',fpp(r0)**2+4*(fp(r0)/r0)**2+4*((1-f0(r0))/r0**2)**2)
