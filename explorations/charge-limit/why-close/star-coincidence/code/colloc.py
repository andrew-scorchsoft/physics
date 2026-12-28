import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np,json,sys
from scipy.integrate import solve_ivp
def cheb(N):
    x=np.cos(np.pi*np.arange(N+1)/N);c=np.r_[2,np.ones(N-1),2]*(-1.)**np.arange(N+1);X=np.tile(x,(N+1,1)).T;dX=X-X.T
    D=np.outer(c,1/c)/(dX+np.eye(N+1));D-=np.diag(D.sum(1));return D*2,(x+1)/2   # z in [0,1], z[0]=1 centre
def res(u,p,d,De,D,z):
    n=len(z);psi,B,H,v,chi=[u[i*n:(i+1)*n] for i in range(5)];E=u[-1];m2=De*(De-d);o=1-z*z
    gh=1-o*z**d*v; e2=np.exp(2*chi); G=De*psi+z*(D@psi); zf=z**(2*De-1-d) 
    chiz=2*z/(d-1)*(o*z**(2*De-2)*G**2+z**(2*De)*B**2*psi**2*e2/gh**2)
    r1=o*((De-d)*gh*G+z*(D@(gh*G))-z*chiz*gh*G)-d*z*z*gh*G+(z*z*B*B*e2/gh-m2)*psi
    r1[-1]=(D@psi)[-1]
    r2=D@B-z**(d-3)*H; r2[0]=B[0]-p[1]
    r3=o*(D@H+chiz*H)-d*z*H-2*E*z**(2*De+1-d)*psi**2*B/gh
    r4=o*(D@v)-d*z*v+2/(d-1)*(e2*o*z**(d-3)*H*H/(2*E)+zf*(gh*o*G**2+z*z*B*B*psi**2*e2/gh+m2*psi**2))
    r5=D@chi-chiz; r5[0]=chi[0]
    return np.concatenate([r1,r2,r3,r4,r5,[psi[0]-p[0]]])
def jac(u,p,d,De,D,z):
    n=len(u);J=np.empty((n,n));h=1e-30
    for i in range(n):
        w=u.astype(complex);w[i]+=1j*h;J[:,i]=res(w,p,d,De,D,z).imag/h
    return J
def guess(p,E,d,De,z):
    m2=De*(De-d)
    def f(r,y):
        ph,P,B,Q,M,S=y;g=1+r*r-M/r**(d-2);a=B*B*ph*ph*S*S/g;rho=.5*S*S*Q*Q/E+g*P*P+a+m2*ph*ph
        Mp=2*r**(d-1)*rho/(d-1);chi=-2*r/(d-1)*(P*P+a/g);gp=2*r-Mp/r**(d-2)+(d-2)*M/r**(d-1)
        return [P,-(d-1)/r*P-(gp/g-chi)*P-(B*B*S*S/g-m2)/g*ph,Q,-(d-1)/r*Q-chi*Q+2*E*ph*ph*B/g,Mp,S*chi]
    r=np.sqrt(np.maximum(1-z*z,0))/np.maximum(z,1e-9);Rm=min(8,10**(10/(2*De-d)))
    ri=np.clip(r,1e-3,Rm);idx=np.argsort(ri);s=solve_ivp(f,[1e-3,Rm],[p[0],0,p[1],0,0,1],t_eval=np.unique(ri),rtol=1e-11,atol=1e-14,method='DOP853')
    Y=np.array([np.interp(ri,s.t,y) for y in s.y]);zi=1/np.sqrt(1+ri**2)
    H=-Y[3]/(ri*zi**3)/zi**(d-3)
    u=[Y[0]/zi**De,Y[2],H,Y[4]/ri**d/zi**d,np.log(Y[5])]
    # beyond Rm hold constant, B extends
    B=u[1];k=r>Rm; B[k]=B[k]+H[k]*(z[k]**(d-2)-zi[k]**(d-2))/(d-2)
    return np.concatenate(u+[[E]])
def solve(u,p,d,De,D,z,tol=1e-11):
    for it in range(25):
        J=jac(u,p,d,De,D,z);F=res(u,p,d,De,D,z);du=np.linalg.solve(J,-F);u=u+du
        if abs(du[-1])<tol*abs(u[-1]) and np.max(np.abs(du))<1e-7: break
    n=len(u);J=jac(u,p,d,De,D,z)
    N=len(z);R=np.zeros((n,2));R[-1,0]=1;R[N,1]=1   # d res/dp = -e
    X=np.linalg.solve(J,R);return u,X[-1]   # gradient of E wrt (phi0,B0)
def run(d,De,p,E,N):
    D,z=cheb(N);p=np.array(p,float);u=guess(p,E,d,De,z);u,g=solve(u,p,d,De,D,z)
    for it in range(8):
        H=np.empty((2,2));hh=[1e-4*p[0],1e-4*p[1]]
        for i in range(2):
            q=p.copy();q[i]+=hh[i];_,g1=solve(u,q,d,De,D,z);q[i]-=2*hh[i];_,g2=solve(u,q,d,De,D,z);H[:,i]=(g1-g2)/(2*hh[i])
        dp=np.linalg.solve(H,-g);p=p+dp;u,g=solve(u,p,d,De,D,z)
        if np.max(np.abs(dp))<1e-8: break
    n=len(z);return p,u[-1],np.linalg.det(H),u[n*2-1]
if __name__=='__main__':
    ref={}
    for l in list(open('d3.jsonl'))+list(open('d4.jsonl')):
        r=json.loads(l);ref[(r[0],round(r[1],5))]=r
    for d,De,Ns in ((4,4.,(24,32,40,50)),(4,3.,(24,32,40)),(4,10.,(32,40,50)),(4,15.,(40,50)),(3,2.,(32,44,56)),(3,4.,(32,44)),(3,10.,(40,50)),(3,15.,(40,50))):
        r=ref[(d,De)]
        for N in Ns:
            try: p,E,det,mu=run(d,De,[r[2]*1.003,r[3]*.997],r[4],N)
            except Exception as ex: print(d,De,N,'ERR',ex);continue
            print(d,De,N,"phi0=%.9f B0=%.8f e2=%.11f  shoot=%.11f rel=%.1e detH=%.3g"%(p[0],p[1],E,r[4],E/r[4]-1,det),flush=True)
