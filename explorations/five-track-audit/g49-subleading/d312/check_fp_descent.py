import mpmath as mp
from check_cyclic_vertical import mob,at,z0,scale,norm
mp.mp.dps=45

def H0(z,p,q):
 # physical ghost2 exact preimage is xi^1 at X; gauge Y at G; w,x and wbar,y
 X,x,y,G=z;Z=[X,X,G,x,y];isd=[False,True,False,False,False]
 ck=[[0,1,2*w] if d else [1,w,w*w] for w,d in zip(Z,isd)]
 def bc_col(v,d):return [(-(2 if i else 1)/(v-w)**(3 if i else 2)) if d else 1/(v-w)**(2 if i else 1) for w,i in zip(Z,isd)]
 BD={(a,b):mp.det(mp.matrix([ck[j]+[bc_col(p,a)[j],bc_col(q,b)[j]] for j in range(5)])) for a in range(2) for b in range(2)}
 def ecol(v,d):return [(-2/(v-X)**3 if d else 1/(v-X)**2),(-2/(v-G)**3 if d else 1/(v-G)**2)]
 ED={(a,b):mp.det(mp.matrix([ecol(p,a),ecol(q,b)]).T) for a in range(2) for b in range(2)}
 positions=[X,G,x,y,p,q];charges=[-2,-2,-1,-1,2,2];phi=mp.mpf(1)
 for i in range(6):
  for j in range(i+1,6):phi*=(positions[i]-positions[j])**(-charges[i]*charges[j])
 lp=-2*sum(charges[i]/(p-positions[i]) for i in [0,1,2,3,5]);lq=-2*sum(charges[i]/(q-positions[i]) for i in [0,1,2,3,4])
 PD={(0,0):phi,(1,0):phi*lp,(0,1):phi*lq,(1,1):phi*(lp*lq-4/(p-q)**2)}
 out=0
 for a in range(3):
  for b in range(3):out+=PD[a==0,b==0]*ED[a==1,b==1]*BD[a==2,b==2]*2**((a==1)+(b==1))
 return out/(16*(x-y))

def endpoint(alpha,k):
 c0=mob(2,0,1,2*alpha);c1=mob(1,2*alpha,-1,2*alpha);ci=mob(1,-2*alpha,2,0);glue=mob(1/alpha,-1/(2*alpha),0,1);zc=(1+mp.j*mp.sqrt(3))/2
 left=[c0*glue*c0,c0*glue*c1,c1,ci];n=norm(z0(left[0]),z0(left[2]),z0(left[3]));left=[n*c for c in left];m=z0(left[1]);pL=at(n*c0*glue,zc);qL=at(n,zc)
 T=mob(2,0,1,1); coordsL=[at(T,0),at(T,m),at(T,1),mp.mpf(2)];coordsR=[at(T,0),at(T,1-m),at(T,1),mp.mpf(2)];pR=1-mp.conj(pL);qR=1-mp.conj(qL)
 # cyclic ghost ordering: k0 [X,x,y,G], k1 [G,x,y,X], k2 [X,G,x,y] etc
 inds=[[0,1,2,3],[3,1,2,0],[0,2,3,1],[1,2,3,0],[1,0,3,2],[0,1,3,2]][k]
 return H0([coordsL[i] for i in inds],at(T,pL),at(T,qL)),H0([coordsR[i] for i in inds],at(T,pR),at(T,qR))
if __name__=='__main__':
 # calibration reference X at0,G at2,x=.4,y=1
 for d in ['1e-4','1e-6','1e-8']:
  z=[mp.mpf(0),mp.mpf('.4'),mp.mpf(1),mp.mpf(2)];print('calib',d,mp.nstr(H0(z,z[3]+mp.j*mp.mpf(d),z[1]+mp.j*mp.mpf(d)),12),mp.nstr(H0(z,z[3]+mp.j*mp.mpf(d),z[2]+mp.j*mp.mpf(d)),12))
 for a in [3,6,12,24]:
  print('alpha',a)
  for k in range(6):
   l,r=endpoint(mp.mpf(a),k);print(k,mp.nstr(l,12),mp.nstr(r,12),'difference',mp.nstr(r-l,12),flush=True)
