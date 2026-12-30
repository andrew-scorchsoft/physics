"""Positivity of the published functionals, with exact spin-2 kinematics and exact s-u crossing. Units: graviton mass 1.

phi_h(u)=(1-u)^2 sum_k y[h,k] T_k(2u-1), u=q/q1, q1^2=T the largest |t|, h=00,10,11,20,21,22 for a_2 and h=6 for the a_3 rule of 11->11.
Sum rule: int_0^1 u du phi_h(u) a_h(-q^2) = sum over heavy states (s>=s0, J) of trace(R X), R>=0 the 25x25 spectral matrix in helicity pairs.
Block(s,T,s0).X(y) builds X for many J at one s. If every X>=0, then worst(...)<0 is a contradiction for every coupling and mass ratio."""
import os
for v in("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS"): os.environ.setdefault(v,"1")
import sys,json,time,numpy as np
from numpy.polynomial import chebyshev as Ch
from scipy.linalg import expm
from scipy.special import jv
K=11;H=['00','10','11','20','21','22'];n=7*K
ORB=[[(0,0)],[(1,0),(0,1),(-1,0),(0,-1)],[(1,1),(-1,-1)],[(2,0),(0,2),(-2,0),(0,-2)],[(2,1),(1,2),(-2,-1),(-1,-2)],[(2,2),(-2,-2)]]
def nodes(NQ):
    u,w=np.polynomial.legendre.leggauss(NQ);return (u+1)/2,w/2
def basis(U): return np.array([(1-U)**2*Ch.chebval(2*U-1,np.eye(K)[k]) for k in range(K)])
AT0=np.array([(-1.)**k for k in range(K)])
m=np.arange(2,-3,-1);Jp=np.zeros((5,5))
for i in range(1,5): Jp[i-1,i]=np.sqrt(6-m[i]*(m[i]+1))
lam,EV=np.linalg.eigh((Jp-Jp.T)/2j);h1,h2=np.repeat(m,5),np.tile(m,5);LAM=h1-h2;ip=lambda a,b:(2-a)*5+(2-b)
def d2(chi):
    """spin-2 rotation, (nq,5,5)"""
    return np.einsum('ij,qj,kj->qik',EV,np.exp(-1j*np.outer(chi,lam)),EV.conj()).real
PR=[(l,k) for l in range(-4,5) for k in range(-4,5)];PI={p:i for i,p in enumerate(PR)}
IDX=np.array([[PI[a,b] for b in LAM] for a in LAM])
from math import factorial as F
def dstart(j,l,k,c,s):
    """d^j_{lk} at j=max(|l|,|k|), c=cos(th/2), s=sin(th/2), Wigner's formula"""
    o=0
    for r in range(max(0,k-l),min(j+k,j-l)+1):
        o=o+(-1)**(l-k+r)*c**(2*j+k-l-2*r)*s**(l-k+2*r)/(F(j+k-r)*F(r)*F(l-k+r)*F(j-l-r))
    return o*np.sqrt(float(F(j+l)*F(j-l)*F(j+k)*F(j-k)))
def wig(Js,z):
    """d^J_{lk}(z) for all |l|,|k|<=4, J in Js: (nJ,81,nq). Three-term recurrence in J."""
    c,s=np.sqrt((1+z)/2),np.sqrt((1-z)/2);l=np.array([p[0] for p in PR])[:,None];k=np.array([p[1] for p in PR])[:,None];j0=np.maximum(abs(l),abs(k))[:,0]
    st=np.array([dstart(int(j),a,b,c,s) for j,(a,b) in zip(j0,PR)]);A=np.zeros((81,len(z)));B=A.copy();out=np.zeros((len(Js),81,len(z)));w={int(j):i for i,j in enumerate(Js)}
    for J in range(int(Js.max())+1):
        on=(j0==J);B=np.where(on[:,None],st,B)
        if J in w: out[w[J]]=B
        if J==0: Cn=np.where(on[:,None],z,0.)
        else:
            ok=(j0<=J)[:,None];r=np.sqrt(np.maximum((J*J-l*l)*(J*J-k*k),0.));dn=J*np.sqrt(np.maximum(((J+1)**2-l*l)*((J+1)**2-k*k),1.))
            Cn=np.where(ok,((2*J+1)*(J*(J+1)*z-l*k)*B-(J+1)*r*A)/dn,0.)
        A,B=B,Cn
    return out
GM=np.array([[float(l==k) for k in range(-4,5)] for l in LAM])
class Block:
    """everything at one s"""
    def __init__(o,s,T,s0,NQ=260,bmax=200.,dense=1.,Jall=False):
        o.s=s;q1=T**.5;o.U,o.W=nodes(NQ);q=q1*o.U;o.B=basis(o.U);z=1-2*q*q/(s-4)
        f=np.sqrt(s-4)/q1/2
        J=np.arange(0,int(bmax*f)+1) if Jall else np.unique(np.round(np.concatenate([np.arange(0,12),np.arange(0,45,.3/dense)*f,np.arange(45,100,.8/dense)*f,np.arange(100,max(bmax,100),1.5/dense)*f])))
        o.J=J;o.beta=(2*J+1)*q1/np.sqrt(s-4);o.d=wig(J,z);o.sc=(1+o.beta)**3*(s/s0)**3
        ker=(s0/(s-2-q*q/2))**3;o.k2=ker*o.U*o.W;o.k3=o.k2*s0/(s-2-q*q/2)
        chi=np.arcsin(2*q/np.sqrt((s-q*q)*(s-4)));Dp,Dm=d2(chi),d2(-chi)
        # u-channel: helicities rotate by chi on every leg, one sign for the in-state and the other for the out-state
        o.V=[];o.ok=(J[:,None]>=abs(LAM)[None])
        for orb in ORB: o.V.append([tuple(np.einsum('qi,qj->qij',D[:,:,2-a],D[:,:,2+b]).reshape(NQ,25) for D in(Dp,Dm)) for a,b in orb])
    def X(o,y):
        """(nJ,25,25) for functional y (7,K)"""
        ph=y.reshape(7,K)@o.B;nq=len(o.U);G=np.zeros((nq,25,25));Xs=np.zeros((len(o.J),25,25));dd=np.arange(25)
        for h,orb in enumerate(ORB):
            c=o.k2*ph[h]/len(orb);cu=c.copy();cs=c.copy()
            if h==2: cs=cs+o.k3*ph[6]/2;cu=cu-o.k3*ph[6]/2
            for (a,b),(V,Vp) in zip(orb,o.V[h]):
                G+=np.einsum('q,qi,qj->qij',cu,V,Vp);i=ip(a,b);Xs[:,i,i]+=o.d[:,PI[a-b,a-b]]@cs
        for i in range(25):
            for j in range(25): Xs[:,i,j]+=o.d[:,IDX[i,j]]@G[:,i,j]
        Xs=(Xs+Xs.transpose(0,2,1))/2;Xs*=(o.ok[:,:,None]&o.ok[:,None,:]);return Xs*o.sc[:,None,None]
    def row(o,j,v):
        """gradient of v^T X v with respect to y, for cutting planes"""
        r=np.zeros((7,K));v=v*o.ok[j];D9=o.d[j].reshape(9,9,-1)
        for h,orb in enumerate(ORB):
            cs=0;cu=0
            for (a,b),(V,Vp) in zip(orb,o.V[h]):
                cs=cs+v[ip(a,b)]**2*o.d[j,PI[a-b,a-b]]
                cu=cu+np.einsum('ql,qk,lkq->q',(V*v)@GM,(Vp*v)@GM,D9)
            r[h]=o.B@(o.k2*(cs+cu))/len(orb)
            if h==2: r[6]=o.B@(o.k3*(cs-cu))/2
        return r.ravel()*o.sc[j]

def low(T,y1,log,bm,s0,NQ=260):
    """low-energy side at y1=2x-1, beta_-=bm: vector v with action=v.y at beta_+=0, and the coefficient w of beta_+"""
    U,W=nodes(NQ);B=basis(U);q2=T*U*U;q1=T**.5;Q=(1-y1*y1)/4;act=lambda f:B@(W*U*f);LG=np.array([(W*(b-a)/U).sum() for b,a in zip(B,AT0)])
    A=(y1+bm)/2;C=y1/2+bm/4;D=y1        # charges of helicity 0, 1, 2 under massive exchange; the residue is a product of two
    c=[(A*A,7/18-5*bm**2/18,1/24+bm**2/24+bm*y1/36,-1/9,-1/9),(A*C,1/3-bm**2/16-bm*y1/24,1/24+bm**2/96,-1/12,-1/24),(C*C,1/4-bm**2/12,bm**2/64,-1/16,0),
       (D*A,1/6-bm*y1/6,0,0,0),(D*C,0,0,0,0),(D*D,0,0,0,0)]
    v=np.zeros(n);w=np.zeros(n)
    for h,(P,a,b,a1,b1) in enumerate(c):
        s=slice(h*K,h*K+K);v[s]=P*act(1/(1+q2))+a*act(1+0*U)-b*act(q2)+Q/T*(AT0*(log+np.log(q1/2)+np.euler_gamma)+LG);w[s]=a1*act(1+0*U)-b1*act(q2)
    v[6*K:]=-s0*bm**2/96*act(1+0*U);return v,w
def worst(y,T,s0,log):
    """largest action over every beta_- and every mass ratio. The action is an exact quadratic in (y1,beta_-), so six values fix it."""
    f=lambda y1,b:low(T,y1,log,b,s0)[0]@y;a=f(0,0);b,d=(f(1,0)-f(-1,0))/2,(f(1,0)+f(-1,0))/2-a;c,g=(f(0,1)-f(0,-1))/2,(f(0,1)+f(0,-1))/2-a;e=f(1,1)-a-b-c-d-g
    assert abs(f(.3,2.)-(a+.3*b+2*c+.09*d+.6*e+4*g))<1e-7*(abs(a)+abs(c)+abs(g)),'not quadratic'
    if g>=0: return np.inf,0,0
    ys=np.linspace(-1,1,20001);bm=-(c+e*ys)/(2*g);v=a+b*ys+d*ys**2-(c+e*ys)**2/(4*g);i=v.argmax();return float(v[i]),float((1+ys[i])/2),float(bm[i])
def load(path=os.path.join(os.path.dirname(os.path.abspath(__file__)),'functionals.json')):
    """the published functionals. The first number is reset so that beta_+ cancels to machine precision."""
    out=[]
    for d in json.load(open(path))['functionals']:
        y=np.array(d['coefficients'],float).ravel();T,s0=float(d['T']),float(d['s0']);w=low(T,0.,140.,0.,s0)[1];r=(w@y)/w[0];assert abs(r)<1e-8*abs(y).max();y[0]-=r;out.append((T,s0,y))
    return out
def least(bl,y):
    """least eigenvalue of X, times (1+b q1)^3 (s/s0)^3, over the J of one block; helicities that don't exist at that J are removed"""
    X=bl.X(y);i=np.arange(25);X[:,i,i]+=1e3*~bl.ok;e=np.linalg.eigvalsh(X)[:,0];j=e.argmin();return e[j],int(bl.J[j])
def limit(y,bs,NQ=1500):
    """s->infinity at fixed b: the kernels become Bessel functions of order |lambda-mu|"""
    U,W=nodes(NQ);ph=y.reshape(7,K)@basis(U);return min(((jv(nu,np.outer(bs,U))@(ph[h]*U*W))*(1+bs)**3)[1:].min() for h,o in enumerate(ORB) for nu in {abs(o[0][0]-o[0][1]),abs(o[0][0]+o[0][1])})
if __name__=="__main__":       # the slow, fine check: every J up to b q1=150 (all J while there are fewer than 1500), 27 values of s, 300 nodes in q
    for T,s0,y in load():
        t0=time.time();print("s0=%g |t|<=%g: largest action over all couplings and mass ratios, at x, beta_-: %.4f %.2f %.2f"%(s0,T,*worst(y,T,s0,140.)),"| s->infinity, b q1 up to 1500: least %.1e"%limit(y,np.concatenate([np.arange(0,60,.05),np.arange(60,1500,.7)])),flush=True)
        w=(9,)
        for k in 1+np.concatenate([np.linspace(0,.1,11),np.geomspace(.12,60,16)]):
            f=np.sqrt(s0*k/T)/2;e,j=least(Block(s0*k,T,s0,NQ=300,bmax=150,Jall=150*f<1500,dense=2.),y);w=min(w,(e,k,j))
        tail=min(np.linalg.eigvalsh((lambda B:B.X(y)[B.beta>140])(Block(s0*k,T,s0,NQ=500,bmax=500)))[:,0].min() for k in(1.,1.05,1.5,6.));print("   least eigenvalue for 140<b q1<500 at four values of s: %.1e"%tail)
        print("   least eigenvalue %.2e at s/s0=%.2f, J=%d   (%.0fs)"%(*w,time.time()-t0),flush=True)
