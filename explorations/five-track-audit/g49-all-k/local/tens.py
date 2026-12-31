"""theta integral (3.12) and tensor simplification (3.14)->(3.15), numerically with random null momenta."""
import numpy as np, itertools
from eh_limit import EPS,tau,sig,s0,etabar,sgn
eta3=np.zeros((3,4,4)); etb3=np.zeros((3,4,4))
for a in range(3):
    for M in range(3):
        for N in range(3):
            v=(a-M)*(M-N)*(N-a)/2; eta3[a,M,N]=etb3[a,M,N]=v
    eta3[a,3,a]=1; eta3[a,a,3]=-1; etb3[a,3,a]=-1; etb3[a,a,3]=1
S=[eta3[a].astype(complex) for a in range(3)]+[1j*etb3[a] for a in range(3)]
Sb=[-eta3[a].astype(complex) for a in range(3)]+[1j*etb3[a] for a in range(3)]
print('Clifford',max(abs(S[a]@Sb[b]+S[b]@Sb[a]-2*(a==b)*np.eye(4)).max() for a in range(6) for b in range(6)))
# theta^alpha tau_alpha^beta theta_beta Sigma_AB ; theta^alpha=eps^{ab}theta_b. index 4*alpha+A
def quad(c,a):
    M=np.kron(EPS.T@tau[c],S[a]) # theta_b eps^{al b} tau_al^be theta_be
    M=(M-M.T)/2; return {(1<<i)|(1<<j):2*M[i,j] for i in range(8) for j in range(i+1,8) if abs(M[i,j])>1e-14}
def mul(x,y):
    o={}
    for m1,c1 in x.items():
        for m2,c2 in y.items():
            if not m1&m2: o[m1|m2]=o.get(m1|m2,0)+c1*c2*sgn(m1,m2)
    return o
Qd=[[quad(c,a) for a in range(6)] for c in range(3)]
T=np.zeros((3,)*4,complex); pred=np.zeros((3,)*4)
half={}
for c1,c3 in itertools.product(range(3),repeat=2):
    d={}
    for a in range(6):
        for m,v in mul(Qd[c1][a],Qd[c3][a]).items(): d[m]=d.get(m,0)+v
    half[c1,c3]=d
D=np.eye(3)
for c1,c2,c3,c4 in itertools.product(range(3),repeat=4):
    T[c1,c2,c3,c4]=mul(half[c1,c3],half[c2,c4]).get(255,0)
    pred[c1,c2,c3,c4]=3*D[c1,c2]*D[c3,c4]+3*D[c1,c4]*D[c2,c3]-2*D[c1,c3]*D[c2,c4]
print('theta integral T/pred: T1122,T1111,T1212 =',T[0,0,1,1],T[0,0,0,0],T[0,1,0,1],' resid vs 1536*pred',abs(T-1536*pred).max(),abs(T+1536*pred).max())
# tensor contraction
ET=np.array([[[etabar(c,m,n,False) for n in range(4)] for m in range(4)] for c in range(3)])
EB=np.array([[[etabar(c,m,n,True) for n in range(4)] for m in range(4)] for c in range(3)])
rng=np.random.default_rng(3)
def nullv(l,lt): # k_{a adot}=l lt ; k_mu = tr(sb_mu k)/2
    sb=[s0]+[-1j*t for t in tau]; M=np.outer(l,lt); return np.array([np.trace(s@M)/2 for s in sb])
def F(e,kk): return np.outer(e,kk)-np.outer(kk,e)
# complex momenta: k_i = l_i lt_i, sum=0
l=rng.normal(size=(4,2))+1j*rng.normal(size=(4,2)); lt=np.zeros((4,2),complex); lt[:2]=rng.normal(size=(2,2))+1j*rng.normal(size=(2,2))
rhs=-(np.outer(l[0],lt[0])+np.outer(l[1],lt[1])); lt[2:]=np.linalg.solve(np.array([l[2],l[3]]).T,rhs)
ks=[nullv(l[i],lt[i]) for i in range(4)]
print('mom cons',abs(sum(ks)).max(), 'null',max(abs(q@q) for q in ks))
es=[]
for i in range(4):
    r=rng.normal(size=2)
    # self-dual or antiselfdual polarisations: need V+ : etabar F !=0, V-: eta F !=0
    c1=nullv(l[i],r)/(lt[i]@EPS@r); c2=nullv(r,lt[i])/(l[i]@EPS@r)
    es.append((c1,c2))
def sd(c): return abs(np.einsum('cmn,mn->c',ET,c)).max(),abs(np.einsum('cmn,mn->c',EB,c)).max()
plus=0 if sd(F(es[0][0],ks[0]))[0]<1e-9 else 1
e=[es[0][plus],es[1][plus],es[2][1-plus],es[3][1-plus]]
for i in range(4): print(i,'eta.F, etabar.F',sd(F(e[i],ks[i])))
f=[F(e[i],ks[i]) for i in range(4)]
tr=lambda *x: np.trace(np.linalg.multi_dot(x))
# standard t8 F^4 (GSW/Green-Gutperle): 8(tr1234+tr1324+tr1243) -2(tr12 tr34+...) with F1..F4, and K = t8 e k e k e k e k = t8F^4/16
t8=8*(tr(f[0],f[1],f[2],f[3])+tr(f[0],f[2],f[1],f[3])+tr(f[0],f[1],f[3],f[2]))-2*(tr(f[0],f[1])*tr(f[2],f[3])+tr(f[0],f[2])*tr(f[1],f[3])+tr(f[0],f[3])*tr(f[1],f[2]))
K=t8/16
s,t,u=[-(ks[0]+ks[j])@(ks[0]+ks[j]) for j in (1,2,3)]
a1=[np.einsum('cmn,m,n->c',EB,e[i],ks[i]) for i in (0,1)]
a3=[]; g=[]
for i in (2,3):
    # eta^{c' rho sig} e_rho k_sig ; etabar^{d mu nu} eta^{c}_{lam mu} k^lam k_nu
    g.append(np.einsum('crs,r,s->c',ET,e[i],ks[i])); a3.append(np.einsum('dmn,clm,l,n->dc',EB,ET,ks[i],ks[i]))
D=np.eye(3)
d3=lambda:np.einsum('ab,cd->abcd',D,D)
A=d3()+np.einsum('ac,bd->abcd',D,D)+np.einsum('ad,bc->abcd',D,D)
B=3*np.einsum('ab,cd->abcd',D,D)+3*np.einsum('ad,bc->abcd',D,D)-2*np.einsum('ac,bd->abcd',D,D)
val=np.einsum('abcd,pqrs,a,b,cr,ds,p,q->',A,B,a1[0],a1[1],a3[0],a3[1],g[0],g[1])
print('tensor/(K(s2+t2+u2)) =',val/(K*(s*s+t*t+u*u)),' => /6 =',val/(K*(s*s+t*t+u*u))/6)
