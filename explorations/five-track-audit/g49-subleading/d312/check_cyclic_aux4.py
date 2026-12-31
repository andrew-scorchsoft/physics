import mpmath as mp
import numpy as np
from check_cyclic_vertical import mob,at,z0,scale,norm
mp.mp.dps=45

def H(z,dz,loga,logx,p,q):
 A,X,G,S=z; Z=[S,A,A,X,X,G]; ds=[dz[3],dz[0],loga,dz[1],logx,dz[2]];isd=[False,False,True,False,True,False]
 ck=[[0,1,2*w] if d else [1,w,w*w] for w,d in zip(Z,isd)]
 def bc_col(v,deriv):return [(-(2 if d else 1)/(v-w)**(3 if d else 2)) if deriv else 1/(v-w)**(2 if d else 1) for w,d in zip(Z,isd)]
 BD={(a,b):mp.det(mp.matrix([ck[j]+[bc_col(p,a)[j],bc_col(q,b)[j],ds[j]] for j in range(6)])) for a in range(2) for b in range(2)}
 def ecol(v,d):return [(-2/(v-S)**3 if d else 1/(v-S)**2),(-2/(v-G)**3 if d else 1/(v-G)**2),(-2/(v-X)**3 if d else 1/(v-X)**2)]
 ED={(a,b):mp.det(mp.matrix([ecol(A,0),ecol(p,a),ecol(q,b)]).T) for a in range(2) for b in range(2)}
 positions=[S,G,X,p,q];charges=[-2,-2,-2,2,2];phi=mp.mpf(1)
 for i in range(5):
  for j in range(i+1,5):phi*=(positions[i]-positions[j])**(-charges[i]*charges[j])
 lp=-2*sum(charges[i]/(p-positions[i]) for i in [0,1,2,4]);lq=-2*sum(charges[i]/(q-positions[i]) for i in [0,1,2,3])
 PD={(0,0):phi,(1,0):phi*lp,(0,1):phi*lq,(1,1):phi*(lp*lq-4/(p-q)**2)}
 out=0
 for a in range(3):
  for b in range(3):out+=PD[a==0,b==0]*ED[a==1,b==1]*BD[a==2,b==2]*2**((a==1)+(b==1))
 return out/16

def fixture(alpha,order_kind,N):
 c0=mob(2,0,1,2*alpha);c1=mob(1,2*alpha,-1,2*alpha);ci=mob(1,-2*alpha,2,0);glue=mob(1/alpha,-1/(2*alpha),0,1);zc=(1+mp.j*mp.sqrt(3))/2
 left=[c0*glue*c0,c0*glue*c1,c1,ci];n=norm(z0(left[0]),z0(left[2]),z0(left[3]));left=[n*c for c in left]
 e=z0(left[1]);refl=mob(-1,1,0,1);rw=mob(-1,0,0,1);right=[refl*left[i]*rw for i in [2,1,0,3]]
 pL=at(n*c0*glue,zc);qL=at(n,zc);pR=1-mp.conj(pL);qR=1-mp.conj(qL)
 base=lambda m:[m/alpha,m*(1-m)/alpha,(1-m)/alpha,-1/alpha];L=[scale(c) for c in left];R=[scale(c) for c in right];Lrat=[L[i][0]/base(e)[i] for i in range(4)];Rrat=[R[i][0]/base(1-e)[i] for i in range(4)]
 def vals(m):
  u=(m-e)/(1-2*e);ba=base(m);out=[]
  for i,z in enumerate([0,m,1,mp.inf]):
   a=ba[i]*((1-u)*Lrat[i]+u*Rrat[i]);c=(1-u)*L[i][1]+u*R[i][1];out.append(mob(z*c+a,z,c,1) if z!=mp.inf else mob(c,1,a,0))
  P=(1-u)*pL+u*pR+mp.j*mp.mpf('.4')*mp.sin(mp.pi*u);Q=(1-u)*qL+u*qR;T=mob(2,0,1,1);out=[T*c for c in out]
  if order_kind:out=[out[i] for i in [3,1,0,2]] # dummy G,X,S,A reordered to A,X,G,S
  z=[z0(c) for c in out]; la=mp.log(abs(scale(out[0])[0]));lx=mp.log(abs(scale(out[1])[0]));return z,la,lx,at(T,P),at(T,Q)
 nodes,weights=np.polynomial.legendre.leggauss(N);bounds=[e,mp.sqrt(e),mp.mpf('.5'),1-mp.sqrt(e),1-e];total=mp.mpc(0)
 for lo,hi in zip(bounds[:-1],bounds[1:]):
  mid=(lo+hi)/2;half=(hi-lo)/2
  for node,weight in zip(nodes,weights):
   m=mid+half*mp.mpf(float(node));wt=half*mp.mpf(float(weight));z,la,lx,p,q=vals(m)
   dz=[mp.diff(lambda mm:vals(mm)[0][k],m) for k in range(4)];da=mp.diff(lambda mm:vals(mm)[1],m);dx=mp.diff(lambda mm:vals(mm)[2],m);total+=wt*H(z,dz,da,dx,p,q)
 return total
if __name__=='__main__':
 for alpha in [3,6,12,24]:
  for k in [0,1]:
   v=fixture(mp.mpf(alpha),k,20);print(alpha,k,mp.nstr(v,14),flush=True)
