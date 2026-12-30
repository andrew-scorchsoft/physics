import sys;ARG=sys.argv[:];sys.argv=[ARG[0],'1','0']
from fitall import *
import mpmath
p=np.load(ARG[1]);rng=np.random.default_rng(int(ARG[2]));Tmax=float(ARG[3]);T0=time.time()
def rep(p,lab):
    c2=float(np.sum(np.asarray(ph(p[:33]))**2));v,nk=am(p[:33],p[33]);print(lab,'chi2 %.3g proton ampl %.2e n>K0nu %.2e MXp/MX %.2f'%(c2,np.linalg.norm(v),float(nk),np.exp(p[33]/2)),flush=True);return c2,np.linalg.norm(v)
def fixed(p,lr,lam,n=300):
    g=lambda q:np.asarray(f(np.append(q,lr),lam));Jg=lambda q:np.asarray(J(np.append(q,lr),lam))[:,:33]
    s=least_squares(lambda q:np.nan_to_num(g(q),nan=1e6,posinf=1e6,neginf=-1e6),p[:33],jac=lambda q:np.nan_to_num(Jg(q),posinf=0,neginf=0),x_scale='jac',max_nfev=n,xtol=1e-14,ftol=1e-12,gtol=1e-14);return np.append(s.x,lr)
rep(p,'start')
q=p.copy()
for lr in np.linspace(p[33],float(ARG[4]),10)[1:]:
    q=fixed(q,lr,3e3,120);
    if time.time()-T0>Tmax*.6:break
    rep(q,' lr')
for lam in eval(ARG[6]):
    if time.time()-T0>Tmax:break
    q=fixed(q,q[33],lam);c=rep(q,'lam %g'%lam)
np.save(ARG[5],q)
Mu,Md,Me,Mn=map(np.array,build(q[:33]))
UC,su,U,DC,sd,D,EC,se,E,sn,N=map(np.array,obs(q[:33]))
np.set_printoptions(precision=4,suppress=False,linewidth=150)
print('masses',su,sd,se);K=np.abs(U.conj().T@D);print('CKM',K[0]);print('|UC+U|\n',np.abs(UC.conj().T@U),'\n|DC+D|\n',np.abs(DC.conj().T@D),'\n|UC+E|\n',np.abs(UC.conj().T@E),'\n|EC+U|\n',np.abs(EC.conj().T@U))
x=q;print('H',x[:3],'\nF',x[3:15],'\nG',x[15:21],'\nr,s,tu,tl,tD,kap',x[21:33])
