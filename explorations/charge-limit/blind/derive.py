# Symbolic derivation of the reduced equations from the action of 1709.07880 (L=1)
import sympy as sp, pickle
t,s,z,ph=X=sp.symbols('t s z phi',real=True)   # s = log eta
D,q=sp.symbols('Delta q',positive=True)
al,be,ep,p,psi=[sp.Function(n)(z) for n in('al','be','ep','p','psi')]
g=sp.diag(-sp.exp(2*s+al)/z**2, sp.exp(be)/z**2, 1/(z**2*(1-z**2)), (1-z**2)*sp.exp(ep)/z**2)
gi=g.inv(); n=4
S=sp.simplify
Gam=[[[S(sum(gi[a,d]*(sp.diff(g[d,b],X[c])+sp.diff(g[d,c],X[b])-sp.diff(g[b,c],X[d])) for d in range(n))/2) for c in range(n)] for b in range(n)] for a in range(n)]
def Riem(a,b,c,d):
    return sp.diff(Gam[a][b][d],X[c])-sp.diff(Gam[a][b][c],X[d])+sum(Gam[a][c][e]*Gam[e][b][d]-Gam[a][d][e]*Gam[e][b][c] for e in range(n))
R=[[[[S(Riem(a,b,c,d)) for d in range(n)] for c in range(n)] for b in range(n)] for a in range(n)]
Ric=sp.Matrix(n,n,lambda b,d:S(sum(R[a][b][a][d] for a in range(n))))
# diagonal metric: Kretschmann
K=0
for a in range(n):
  for b in range(n):
    for c in range(n):
      for d in range(n):
        if R[a][b][c][d]!=0:
          K+=(g[a,a]*R[a][b][c][d])**2*gi[a,a]*gi[b,b]*gi[c,c]*gi[d,d]
K=S(K)
A=[sp.exp(s)*p,0,0,0]
F=sp.Matrix(n,n,lambda a,b: sp.diff(A[b],X[a])-sp.diff(A[a],X[b]))
F2=S(sum(F[a,b]**2*gi[a,a]*gi[b,b] for a in range(n) for b in range(n)))
Phi=z**D*psi
DP=[sp.diff(Phi,X[a])-sp.I*q*A[a]*Phi for a in range(n)]
DPc=[sp.diff(Phi,X[a])+sp.I*q*A[a]*Phi for a in range(n)]
m2=D*(D-3)
# eq (einstein) of the paper, all components
def Ein(a,b):
    return S(Ric[a,b]+3*g[a,b]-2*(sum(F[a,c]*F[b,c]*gi[c,c] for c in range(n))-g[a,b]/4*F2)-2*(DP[a]*DPc[b]+DPc[a]*DP[b])-2*m2*g[a,b]*Phi**2)
E=sp.Matrix(n,n,lambda a,b: Ein(a,b) if a<=b else 0)
print('nonzero Einstein comps',[(a,b) for a in range(4) for b in range(a,4) if E[a,b]!=0])
sg=sp.exp(s)*sp.exp((al+be+ep)/2)/z**4   # sqrt(-g)
assert S(sg**2+g.det())==0
FU=sp.Matrix(n,n,lambda a,b:F[a,b]*gi[a,a]*gi[b,b])
Mx=[S(sum(sp.diff(sg*FU[a,b],X[a]) for a in range(n))/sg-sp.I*q*gi[b,b]*(DP[b]*Phi-DPc[b]*Phi)) for b in range(n)]
print('Maxwell nonzero',[b for b in range(4) if Mx[b]!=0])
KG=S(sum(sp.diff(sg*gi[a,a]*DP[a],X[a])/sg-sp.I*q*A[a]*gi[a,a]*DP[a] for a in range(n))-m2*Phi)
eqs=dict(tt=S(E[0,0]/g[0,0]),ss=S(E[1,1]/g[1,1]),pp=S(E[3,3]/g[3,3]),mx=S(Mx[0]*g[0,0]/sp.exp(s)/z**2),kg=S(sp.expand(KG/z**D)),
         zz=S(E[2,2]/g[2,2]),sz=S(E[1,2]),K=K,F2=F2)
# check: bare solution with constant A/B etc in own coordinates: substitute AdS
f0={al:0,be:0,ep:0,p:0,psi:0}
print('AdS check',{k:S(v.subs(f0).doit()) for k,v in eqs.items()})
# full-equation check: linear pure-AdS mode z^Delta with s-independent? handled numerically
fs=[al,be,ep,p,psi]; names=['al','be','ep','p','psi']
v0=sp.symbols('a0 b0 e0 p0 y0'); v1=sp.symbols('a1 b1 e1 p1 y1'); v2=sp.symbols('a2 b2 e2 p2 y2')
def rep(e):
    for f,s2 in zip(fs,v2): e=e.subs(sp.diff(f,z,2),s2)
    for f,s1 in zip(fs,v1): e=e.subs(sp.diff(f,z),s1)
    for f,s0 in zip(fs,v0): e=e.subs(f,s0)
    return e
out={k:sp.simplify(rep(v)) for k,v in eqs.items()}
for k in out: print(k,':',out[k])
# exact bare solution check in the paper's xi coordinate, with the same tensor equations
lam,xi=sp.symbols('lambda xi',positive=True)
def check_bare():
    Y=[t,s,xi,ph]
    f=2-xi**2+(lam-1)*(1-xi**2)**2*(2-(lam+3)*xi**2); al_=sp.sqrt((lam-1)*(lam+3))/lam**2
    w=1/(lam**2*(1-xi**2)**2)
    h=sp.diag(-w*sp.exp(2*s),w,w*4*lam**2/f,w*xi**2*f); hi=h.inv()
    G=[[[sum(hi[a,d]*(sp.diff(h[d,b],Y[c])+sp.diff(h[d,c],Y[b])-sp.diff(h[b,c],Y[d])) for d in range(4))/2 for c in range(4)] for b in range(4)] for a in range(4)]
    Rm=lambda a,b,c,d: sp.diff(G[a][b][d],Y[c])-sp.diff(G[a][b][c],Y[d])+sum(G[a][c][e]*G[e][b][d]-G[a][d][e]*G[e][b][c] for e in range(4))
    Rc=sp.Matrix(4,4,lambda b,d:sum(Rm(a,b,a,d) for a in range(4)))
    F=sp.zeros(4,4); F[1,0]=al_*sp.exp(s); F[0,1]=-F[1,0]
    F2=sum(F[a,b]**2*hi[a,a]*hi[b,b] for a in range(4) for b in range(4))
    Ee=sp.Matrix(4,4,lambda a,b: sp.simplify(Rc[a,b]+3*h[a,b]-2*(sum(F[a,c]*F[b,c]*hi[c,c] for c in range(4))-h[a,b]/4*F2)))
    return Ee
print('published bare solution satisfies Einstein:',check_bare()==sp.zeros(4,4))
pickle.dump({k:sp.srepr(v) for k,v in out.items()},open('eqs.pkl','wb'))
