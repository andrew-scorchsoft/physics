"""Transfer B1's trial to A2's action code. Only B1's vec() formulas (evaluated here in floats, own port) and basis used."""
import sys,json,itertools,numpy as np
from fractions import Fraction as Fr
sys.path.insert(0,'b1')
import kk, a2flag as A2
from math import sqrt
# --- algebra isomorphism phi: T^B_i -> sum_j O[j,i] T^A_j
fB=kk.f; fA=A2.f
def br(f,x,y): return np.einsum('kij,i,j->k',f,x,y)
def find():
    I=np.eye(8); sols=[]
    for perm in itertools.permutations(range(3)):
        for ch in itertools.product(range(8),repeat=3):
            O=np.zeros((8,8))
            for pl in range(3):
                t=perm[pl]; c=ch[pl]; s1=1-2*(c&1); s2=1-2*((c>>1)&1)
                if c&4: O[2*t+1,2*pl]=s1; O[2*t,2*pl+1]=s2
                else: O[2*t,2*pl]=s1; O[2*t+1,2*pl+1]=s2
            # T7,T8 of B from brackets: [T1,T2]=c T7..., solve linear
            ok=True
            R=np.array([fB[6:,1-1,1],fB[6:,2,3]]) # [T1,T2],[T3,T4] in cartan of B
            L=np.array([br(fA,O[:,0],O[:,1]),br(fA,O[:,2],O[:,3])])
            O[:,6:]=np.linalg.solve(R,L).T
            if np.abs(np.einsum('kl,lij->kij',O,fB)-np.einsum('kab,ai,bj->kij',fA,O,O)).max()<1e-12: sols.append((perm,O))
    return sols
sols=find()
def vecf(a,b,tau=(0,0,0),p=(0,0,0),s=(0,0,0),dl=0.,psi=(0,0,0)):
    """own float version of B1's parametrisation (from write-up/gram.vec), returned as tensors H,A via kk bases"""
    x=[b[i]/a[i] for i in range(3)]; nn=sum(t*t for t in a); w=[psi[i]/a[i]/nn for i in range(3)]
    Dv=[dl*a[0]+a[1]*w[2]-a[2]*w[1],dl*a[1]+a[2]*w[0]-a[0]*w[2],dl*a[2]+a[0]*w[1]-a[1]*w[0]]
    dp=[s[i]+Dv[i]/2 for i in range(3)];dm=[s[i]-Dv[i]/2 for i in range(3)]
    R=[]
    for i in range(3):
        j,k=(i+1)%3,(i+2)%3
        R.append((tau[k]-tau[j])/3+2*((p[i]-p[k])/a[j]-(p[i]-p[j])/a[k])+a[i]*(x[k]*dp[j]+x[j]*dm[k]))
    sig=[-(R[i]/2+sum(R)/6) for i in range(3)]
    v=np.zeros(28); r=[(2,-1),(-1,2),(-1,-1)];Hh=[(0,1),(6,7),(10,11)]
    for i in range(3):
        j=(i+1)%3
        X=np.linalg.solve(np.array([r[i],r[j]],float),[sig[i],(tau[i]-sig[i])/2])
        v[Hh[i][0]],v[Hh[i][1]]=a[i]*X
    v[9],v[5],v[3]=p
    for (i,j),n in {(1,3):14,(2,1):16,(3,2):26}.items(): v[n]=a[i-1]*a[j-1]*dp[i-1]
    for (i,j),n in {(1,2):12,(3,1):22,(2,3):24}.items(): v[n]=a[i-1]*a[j-1]*dm[i-1]
    v[18]=(2*psi[0]+psi[1])/3;v[19]=(psi[0]+2*psi[1])/3
    return v
def tens(v):
    return sum(v[i]*kk.SH[i] for i in range(12)),sum(v[12+i]*kk.S3[i] for i in range(16))
d=lambda v:np.array([v[(i+1)%3]-v[(i+2)%3] for i in range(3)])
def trial(name,a,b):
    a=np.array(a);b=np.array(b);x=b/a;e3=a.prod()
    if name=='triangle':
        return dict(tau=7800-11000*a,p=-250+470*a+69*e3/a**2,s=-390*d(x)+1600*d(a*b)-120*x*d(a),dl=-650*x.sum())
    return dict(tau=3500+62000*e3/a,p=-360+620*a+77*e3/a**2,s=-890*d(x)+4000*d(a*b)+970*a*d(x)+2600*b*d(a),dl=-6500*(a*b).sum()-1400*x.sum())
class Bg:
    def __init__(s,m):
        s.m=m; a=np.array(kk.roots(m)); s.a=a; s.b=kk.fluxes(a)
        perm,O=sols[0]; s.O=O
        aA=np.zeros(3)
        for pl in range(3): aA[perm[pl]]=a[pl]
        s.scale=aA[2]                       # A2 has alpha_3^2=1: metric g_A=g_B/scale
        aA=aA/aA[2]
        FB=kk.background(a,s.b)
        P=O[:6,:6]
        # coordinate comps on A basis T^A: t_A[j..]=O[j,i] t_B[i..] (O orthogonal signed perm)
        s.P=P
        FA=np.einsum('abcd,ia,jb,kc,ld->ijkl',FB,P,P,P,P)*s.scale**-1.5   # c,F scale as length^3
        al=np.repeat(np.sqrt(aA),2)
        GA=FA/np.einsum('i,j,k,l->ijkl',al,al,al,al)
        for sg in (1,-1):
            fl0=A2.Flag(1/aA[0],1/aA[1]); fl=A2.Flag(1/aA[0],1/aA[1],f1f2=(sg*fl0.f1,sg*fl0.f2))
            if np.abs(fl.G-GA).max()<1e-6: break
        else: raise Exception('flux mismatch')
        s.fluxerr=np.abs(fl.G-GA).max(); s.F=fl; s.al=al; s.Q=A2.Quad(fl)
        Q=s.Q; nP=Q.n[0]; s.nP=nP
        N=sum(Q.n);E=np.zeros((N,N-nP));E[nP:]=np.eye(N-nP);E[:nP]=-Q.tr[:,nP:]/6
        s.E=E;s.K=-(E.T@Q.Kin@E);s.W=-(E.T@Q.W@E);s.g=Q.Gauge[nP:]
    def to(s,v):
        H,A=tens(v);P,O,al=s.P,s.O,s.al
        # V index: component vector in B basis -> O v
        h=np.einsum('abr,ia,jb,qr->ijq',H,P,P,O)/s.scale/np.einsum('i,j->ij',al,al)[...,None]
        c=np.einsum('abcr,ia,jb,kc,qr->ijkq',A,P,P,P,O)*s.scale**-1.5/np.einsum('i,j,k->ijk',al,al,al)[...,None]
        ip=A2.ip;Q=s.Q
        y=np.array([ip(h,t)/ip(t,t) for t in Q.H]+[ip(c,t)/ip(t,t) for t in Q.C3])
        rh=sum(y[i]*t for i,t in enumerate(Q.H))-h; rc=sum(y[len(Q.H)+i]*t for i,t in enumerate(Q.C3))-c
        assert max(np.abs(rh).max(),np.abs(rc).max())<1e-9*np.abs(y).max()
        return y
    def quot(s,y): return (y@s.W@y)/(y@s.K@y)*s.F.L2
if __name__=='__main__':
    T=json.load(open('b1/trialq.json'))
    def ex(name,m):
        n,dn=[[Fr(c) for c in l] for l in T[name]]
        m=Fr(m); ev=lambda p:sum(c*m**i for i,c in enumerate(p)); return float(ev(n)/ev(dn))
    print('isomorphisms found',len(sols),'planes',sols[0][0])
    rng=np.random.default_rng(1)
    iv={'triangle':(18+2*sqrt(31),68),'boomerang':(2,18-2*sqrt(31))}
    for name,(lo,hi) in iv.items():
        wr=0
        for k in range(16):
            m=Fr(lo+(hi-lo)*(k+.5)/16).limit_denominator(1000); B=Bg(float(m)); y=B.to(vecf(B.a,B.b,**trial(name,B.a,B.b)))
            q=B.quot(y); e=ex(name,m)
            hor=np.abs(B.g.T@B.K@y).max()/np.abs(y).max()
            # gauge robustness: add big random gauge, then project back K-orthogonally
            y2=y+B.g@rng.normal(size=B.g.shape[1])*np.abs(y).max()
            u=np.linalg.lstsq(B.g.T@B.K@B.g,B.g.T@B.K@y2,rcond=1e-10)[0]; y3=y2-B.g@u
            num2=y2@B.W@y2/(y3@B.K@y3)*B.F.L2
            Kmin=np.linalg.eigvalsh(B.K).min()
            E2=np.abs((B.Q.W@B.E@y)[:B.nP]).max()/np.abs(y).max()
            low=B.Q.physical()[0]*B.F.L2
            wr=max(wr,abs(q/e-1))
            print(name,m,'%.12f %.12f rel %.1e horiz %.1e gaugeW %.1e Kmin %.3f E2 %.1e lowest %.6f einst %.0e'%(q,e,abs(q/e-1),hor,abs(num2/e-1),Kmin,E2,low,B.F.einst))
        print('worst rel',wr)
