# start at the hiding point, then restore the SO(10) Yukawa relations and masses
import sys; ARG=sys.argv[:]; sys.argv=[ARG[0],ARG[1],'0']
from fit import *
from hide import hidden
rng=np.random.default_rng(100+seed);import hide;hide.rng=rng
Tmax=float(ARG[2]);T0=time.time();best=None;n=0
def takagi(S):
    L,s,Rh=np.linalg.svd(S);Z=L.conj().T@Rh.T;ph=np.exp(1j*np.angle(np.diag(Z))/2);return L*ph,s
front={}
while time.time()-T0<Tmax:
    n+=1;lr=rng.uniform(-1.5,1.5);M,_,_=hidden(np.exp(lr),1.);UC,DC,EC,U,D,E,N=M
    mix=lambda A,B:(A,B)
    Y=lambda FC,m,F:FC.conj()@np.diag(m)@F.conj().T
    Mu,Md,Me=Y(UC,mu,U),Y(DC,md,D),Y(EC,me,E)
    s=rng.normal()+1j*rng.normal();r=74*(rng.normal()+1j*rng.normal())
    Sd=(Md+Md.T)/2;G=(Md-Md.T)/2;Su=(Mu+Mu.T)/2/r;Au=(Mu-Mu.T)/2/r
    F_=(Su-Sd)/(s-1);Hh=Sd-F_;Ae=(Me-Me.T)/2
    pr=lambda A:np.vdot(G,A)/np.vdot(G,G)
    Q,sv=takagi(Hh);R=Q.conj()  # R^T H R = diag? H=Q s Q^T
    T=lambda X:Q.conj().T@X@Q.conj()
    h,F_,G=T(Hh),T(F_),T(G)
    p=np.zeros(34);p[:3]=np.real(np.diag(h));cc=[F_[0,0],F_[0,1],F_[0,2],F_[1,1],F_[1,2],F_[2,2],G[0,1],G[0,2],G[1,2],r/74,s,pr(Au),pr(Ae),rng.normal()+1j*rng.normal(),0.1*(rng.normal()+1j*rng.normal())]
    for i,z in enumerate(cc):p[3+2*i]=z.real;p[4+2*i]=z.imag
    p[33]=lr
    try:
        for lam in (1000,300,100,300,1000,3000):
            s_=least_squares(lambda q:np.nan_to_num(np.asarray(f(q,lam)),nan=1e6,posinf=1e6,neginf=-1e6),p,jac=lambda q:np.nan_to_num(np.asarray(J(q,lam)),posinf=0,neginf=0),x_scale='jac',max_nfev=150);p=s_.x
            c2=float(np.sum(np.asarray(ph(p[:33]))**2));v,nk=am(p[:33],p[33]);A=float(np.linalg.norm(v))
            b=min([k for k in (1,5,10,20,40,1e9) if c2<k] or [2e9])
            if A<front.get(b,(9,))[0]:front[b]=(A,c2,float(nk),float(np.exp(p[33]/2)));np.save('h%d_%g.npy'%(seed,b),p)
            if c2>3000 or time.time()-T0>Tmax:break
    except Exception as e:pass
print('seed',seed,'starts',n)
for b in sorted(front):print('  chi2<%g: proton ampl %.2e chi2 %.2f n>K0nu %.2e MXp/MX %.2f'%((b,)+front[b]))
