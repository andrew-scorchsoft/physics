"""Independent numerical check: general w in R^4, chi real Gaussian, fermions by numeric Pfaffians of the full 16x16 form."""
import numpy as np, sys
from coh import *
from resp import *
res=pickle.load(open('res.pkl','rb')); rng=np.random.default_rng(5)
n=400000; f=np.array([0.5,-0.3,0.6]); g=1.0
# sample M ~ N(f,1) in R^3 (absorbs rho^2 drho), then w over M with random phase. numeric map found from M_ab
# |w|^2=rho; M^i real vector with F.M=f.m. F real means F_ab= linear in f with same reality as M_ab
m=f+rng.standard_normal((n,3)); rho=np.linalg.norm(m,axis=1)
th=np.arccos(m[:,2]/rho); ph=np.arctan2(m[:,1],m[:,0]); al=rng.uniform(0,2*np.pi,n)
w0=np.sqrt(rho)*np.cos(th/2)*np.exp(1j*al); w1=np.sqrt(rho)*np.sin(th/2)*np.exp(1j*(al+ph))
b0=w1.conj(); b1=-w0.conj()
# m3=|w0|^2-|w1|^2, m1+i m2 = 2 conj(w0) w1.  M01=(b0w1+b1w0)/2=-m3/2 ; M00=b0w0=conj(w1)w0=(m1-i m2)/2 ; M11=b1w1=-(m1+i m2)/2
F00=(f[0]-1j*f[1])/2; F11=-(f[0]+1j*f[1])/2; F01=-f[2]/2
ff=f@f
assert abs(4*(F01**2-F00*F11)-ff)<1e-12
z=(rng.standard_normal((3,n))+1j*rng.standard_normal((3,n)))/np.sqrt(4*rho)  # <|z|^2>=1/(2rho)
val={'w0':w0,'w1':w1,'b0':b0,'b1':b1,'x01':z[0],'x23':z[0].conj(),'x02':z[1],'x13':-z[1].conj(),'x03':z[2],'x12':z[2].conj(),'F00':F00,'F11':F11,'F01':F01,'g':g}
# fermion form from S0 itself: S_f=1/2 psi K psi
fer=[x for x in OD if x[0] in 'mnl']; ix={x:i for i,x in enumerate(fer)}
K=np.zeros((n,16,16),complex)
for (e,o),c in S.items():
    nm=[EV[i] for i in e]; on=[OD[i] for i in o]
    if len(on)==2 and all(x in ix for x in on):
        t=complex(c)
        for x in nm: t=t*val[x]
        i,j=ix[on[0]],ix[on[1]]; K[:,i,j]+=t; K[:,j,i]-=t
G=np.linalg.inv(K)*g
pf2=np.linalg.det(K); print('Pf^2/rho^8 const:',np.ptp((pf2/rho**8).real)/abs(pf2[0]/rho[0]**8))
def pf(ids):
    if not ids: return 1
    return sum((-1)**(k-1)*G[:,ids[0],ids[k]]*pf(ids[1:k]+ids[k+1:]) for k in range(1,len(ids)))
def sample(p):
    t0=np.zeros(n,complex); t1=np.zeros(n,complex)
    for (e,o),c in p.items():
        nm=[EV[i] for i in e]; on=[OD[i] for i in o]
        if any(x not in val for x in nm): continue
        fe=[x for x in on if x in ix]; rest=[x for x in on if x not in ix]
        t=complex(c)*np.ones(n,complex)
        for x in nm: t=t*val[x]
        if rest:
            if len(rest)!=2 or rest[0]!='c' or rest[1] not in('ws0','ws1','bs0','bs1'): continue
            a=int(rest[1][2]); s=-1 if a==0 else 1   # u_0=-b1/(2N), u_1=b0/(2N);  u'_0=w1*(-1)/(2N)...
            if rest[1][0]=='w': t=t*(-b1 if a==0 else b0)/(2*rho)
            else: t=t*(-w1 if a==0 else w0)/(2*rho)
            t1+=t*pf([ix[x] for x in fe])
        else: t0+=-t/g*pf([ix[x] for x in fe])
    return t0,t1
def exact(p,N=14):
    r=response(p,N); R2=ff
    num=sum((float(x[0])+float(x[1])*np.sqrt(np.pi/2))*R2**i for i,x in enumerate(r))
    return num/(np.sqrt(np.pi/2)*np.exp(R2/2))
ok=True
def chk(lbl,p):
    global ok
    t0,t1=sample(p); t=t0+t1; se=t.real.std()/np.sqrt(n); ex=exact(p)
    print(f'{lbl}: -O0 part {t0.mean().real:.4f}, gauge part {t1.mean().real:.4f}, sum {t.mean().real:.4f}+-{se:.4f}, exact {ex:.4f}'); ok&=abs(t.mean()-ex)<5*max(se,1e-9)
chk('S0',S); chk('F.(M+L)',P['FI'])
chk('N F^2 (not closed)',mul(ac.N,ac.dot(ac.F,ac.F)))
C,D=res[12]
for (s,p),im in zip(C[-1],D[-1]):
    if density(im): chk('exact from '+str([(a,b) for a,b in zip(GR,s) if b]),im)
sys.exit(0 if ok else 1)
