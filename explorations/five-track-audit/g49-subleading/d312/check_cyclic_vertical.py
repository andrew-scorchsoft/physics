import mpmath as mp
import numpy as np
mp.mp.dps=55
M=mp.matrix

def mob(a,b,c,d):return M([[a,b],[c,d]])
def at(m,z): return (m[0,0]*z+m[0,1])/(m[1,0]*z+m[1,1])
def z0(m):return m[0,1]/m[1,1] if m[1,1] else mp.inf

def scale(m):
 if m[1,1]: return mp.det(m)/m[1,1]**2,m[1,0]/m[1,1]
 return -mp.det(m)/m[0,1]**2,m[0,0]/m[0,1]

def norm(A,I,S):
 if S==mp.inf:return mob(1,-A,0,I-A)
 return mob(I-S,-A*(I-S),I-A,-S*(I-A))

# Generic codim-1 vertical with all external positions finite; normalized up to overall phase.
def V(z,dz,loga,p,q,P,Q):
 A,x,y,G,S=z
 Z=[S,G,A,A,x,y]; ds=[dz[4],dz[3],dz[0],loga,dz[1],dz[2]]; isd=[False,False,False,True,False,False]
 ck=[[0,1,2*w] if d else [1,w,w*w] for w,d in zip(Z,isd)]
 def bc_col(v,deriv):
  return [(-(2 if d else 1)/(v-w)**(3 if d else 2)) if deriv else 1/(v-w)**(2 if d else 1) for w,d in zip(Z,isd)]
 BD={(a,b):mp.det(M([ck[j]+[bc_col(p,a)[j],bc_col(q,b)[j],ds[j]] for j in range(6)])) for a in range(2) for b in range(2)}
 def ecol(v,d,R):
  return [(-2/(v-S)**3 if d else 1/(v-S)**2),(-2/(v-G)**3 if d else 1/(v-G)**2),(-1/(v-R)**2 if d else 1/(v-R))]
 a_col=ecol(A,0,P); b_col=ecol(A,0,Q)
 ED={}
 for a in range(2):
  for b in range(2):
   aa=ecol(p,a,P); bb=ecol(q,b,P); cc=ecol(p,a,Q); dd=ecol(q,b,Q)
   ED[a,b]=mp.det(M([a_col,aa,bb]).T)-mp.det(M([b_col,cc,dd]).T)
 positions=[S,G,x,y,p,q]; charges=[-2,-2,-1,-1,2,2]
 phi=mp.mpf(1)
 for i in range(6):
  for j in range(i+1,6):phi*= (positions[i]-positions[j])**(-charges[i]*charges[j])
 lp=-2*sum(charges[i]/(p-positions[i]) for i in [0,1,2,3,5]); lq=-2*sum(charges[i]/(q-positions[i]) for i in [0,1,2,3,4])
 PD={(0,0):phi,(1,0):phi*lp,(0,1):phi*lq,(1,1):phi*(lp*lq-4/(p-q)**2)}
 out=0
 for a in range(3):
  for b in range(3):out+=PD[a==0,b==0]*ED[a==1,b==1]*BD[a==2,b==2]*2**((a==1)+(b==1))
 return out/(16*(x-y))

def fixture(alpha,order_kind=0,delta=mp.mpf('1e-7'),N=12):
 c0=mob(2,0,1,2*alpha); c1=mob(1,2*alpha,-1,2*alpha); ci=mob(1,-2*alpha,2,0)
 glue=mob(1/alpha,-1/(2*alpha),0,1); zc=(1+mp.j*mp.sqrt(3))/2
 left=[c0*glue*c0,c0*glue*c1,c1,ci]
 n=norm(z0(left[0]),z0(left[2]),z0(left[3])); left=[n*c for c in left]
 e=z0(left[1]); refl=mob(-1,1,0,1); rw=mob(-1,0,0,1); right=[refl*left[i]*rw for i in [2,1,0,3]]
 pL=at(n*c0*glue,zc); qL=at(n,zc); pR=1-mp.conj(pL); qR=1-mp.conj(qL)
 base=lambda m:[m/alpha,m*(1-m)/alpha,(1-m)/alpha,-1/alpha]
 L=[scale(c) for c in left]; R=[scale(c) for c in right]; Lrat=[L[i][0]/base(e)[i] for i in range(4)]; Rrat=[R[i][0]/base(1-e)[i] for i in range(4)]
 def maps(m):
  u=(m-e)/(1-2*e); ba=base(m); out=[]
  for i,z in enumerate([0,m,1,mp.inf]):
   a=ba[i]*((1-u)*Lrat[i]+u*Rrat[i]); c=(1-u)*L[i][1]+u*R[i][1]
   out.append(mob(z*c+a,z,c,1) if z!=mp.inf else mob(c,1,a,0))
  P=(1-u)*pL+u*pR+mp.j*mp.mpf('.4')*mp.sin(mp.pi*u);Q=(1-u)*qL+u*qR
  return out,P,Q
 edges=[(('A','x'),['N','y','I','s'],-1),(('x','y'),['A','N','I','s'],1),(('y','I'),['A','x','N','s'],-1),(('I','s'),['A','x','y','N'],1),(('s','A'),['x','y','I','N'],1)]
 def values(m,pair,order):
  maps_,P,Q=maps(m);p=dict(zip(order,maps_));node=p.pop('N');p[pair[0]]=node*glue*c0;p[pair[1]]=node*glue*c1
  n=norm(z0(p['A']),z0(p['I']),z0(p['s']));n=mob(2,0,1,1)*n
  r1=at(n*node*glue,zc);r2=at(n,P);r3=at(n,Q)
  p={k:n*v for k,v in p.items()}
  if order_kind==1: # dummy order [A,x,y,I,s] = physical [G,x,y,S,A]
   p['A'],p['I'],p['s']=p['s'],p['A'],p['I']
  z=[z0(p[k]) for k in ['A','x','y','I','s']]
  a=mp.log(abs(scale(p['A'])[0]))
  return z,a,[r1,r2,r3]
 # fixed quadrature pieces concentrate nodes near endpoints
 nodes,weights=np.polynomial.legendre.leggauss(N)
 bounds=[e,mp.sqrt(e),mp.mpf('.5'),1-mp.sqrt(e),1-e]
 out=[]
 for pair,order,sgn in edges:
  tot=[mp.mpc(0)]*3
  for lo,hi in zip(bounds[:-1],bounds[1:]):
   mid=(lo+hi)/2; half=(hi-lo)/2
   for node,weight in zip(nodes,weights):
    m=mid+half*mp.mpf(float(node)); wt=half*mp.mpf(float(weight))*sgn
    z,a,Rpcs=values(m,pair,order)
    dz=[mp.diff(lambda mm:values(mm,pair,order)[0][k],m) for k in range(5)]; da=mp.diff(lambda mm:values(mm,pair,order)[1],m)
    A,x,y,G,S=z; r1,r2,r3=Rpcs
    # Pic locations near reference external insertions; vertical endpoints exactly on reference punctures are allowed (xi has regular OPE with xi etc).
    # Evaluate limits on remaining X using small complex offsets.
    Gp=G+mp.j*delta;Sp=S+mp.j*delta;Xp=x+mp.j*delta
    # Move x -> r1, then s -> r2, then G -> r3. Keep remaining two X.
    vv=[V(z,dz,da,Gp,Sp,r1,Xp),V(z,dz,da,Gp,r1,r2,Sp),V(z,dz,da,r1,r2,r3,Gp)]
    for i in range(3):tot[i]+=wt*vv[i]
  out.append(tot)
 return out

if __name__=='__main__':
 for a in [3,6]:
  for order in [0,1]:
   v=fixture(mp.mpf(a),order,N=8)
   print('alpha',a,'order',order,'edges',[[mp.nstr(t,10) for t in row] for row in v], 'total', [mp.nstr(sum(row[i] for row in v),10) for i in range(3)],flush=True)
