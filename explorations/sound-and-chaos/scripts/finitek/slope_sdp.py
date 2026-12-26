"""xi->0 limit. v_min = d/(2n) [1 - sigma xi]; sigma*d = max int U dx + d int x dm  s.t. linear pencil PSD.  Cutting planes."""
import numpy as np,sys
from scipy.optimize import linprog
from scipy.linalg import eigh
n=int(sys.argv[1]);N=int(sys.argv[2]);joint=int(sys.argv[3]);k=n-1;d=n+1;sub=3
X=.5*(1-np.cos(np.pi*np.linspace(0,1,N+1)))   # cells
x=np.unique(np.concatenate([np.linspace(X[i],X[i+1],sub+1) for i in range(N)]));Mx=len(x);cell=np.minimum(np.arange(Mx-1)//sub,N-1)
h=np.diff(x);xm=(x[1:]+x[:-1])/2
# element matrices for z: coefficient matrices, vector v=(z nodes, mu)
def quad(V):    # V: (Mx+1, ncut) -> coefficient rows for [U cells, m-density cells], const
    z=V[:-1];mu=V[-1];z0=z[:-1];z1=z[1:];hh=h[:,None]
    dz=z1-z0;i2=(z0**2+z0*z1+z1**2)/3*hh
    cu=(z1**2-z0**2)+2*(dz/hh)**2*(hh*(1-xm[:,None]))+(2*mu*dz)
    cm=k*i2+d*(x[1:,None]*z1**2-x[:-1,None]*z0**2-i2)
    A=np.zeros((2*N,V.shape[1]));np.add.at(A,cell,cu);np.add.at(A,N+cell,cm)
    A[2*N-1]+=d*(mu**2-z[-1]**2)         # W_h
    return A.T,mu**2
def assemble(U,m):
    H=np.zeros((Mx+1,Mx+1));i=np.arange(Mx-1);Uc=U[cell];mc=m[cell]
    kk=2*Uc*(1-xm)/h
    H[i,i]+=-Uc+kk+mc*((k-d)*h/3-d*x[:-1]);H[i+1,i+1]+=Uc+kk+mc*((k-d)*h/3+d*x[1:])
    H[i,i+1]+=-kk+mc*(k-d)*h/6;H[i+1,i]+=-kk+mc*(k-d)*h/6
    H[i,-1]-=Uc;H[i+1,-1]+=Uc;H[-1,i]-=Uc;H[-1,i+1]+=Uc
    H[Mx-1,Mx-1]-=d*m[-1];H[-1,-1]+=1+d*m[-1]
    return H
hc=np.diff(X);obj=-np.r_[hc,d*hc*(X[1:]+X[:-1])/2]
Aeq=np.r_[np.zeros(N),hc][None]

import scipy.sparse as sps
import clarabel
nv=2*N;M=Mx+(1 if joint else 0)
H0=assemble(np.zeros(N),np.zeros(N))[:M,:M]
tri=[(i,j) for j in range(M) for i in range(j+1)];ti=np.array([a for a,b in tri]);tj=np.array([b for a,b in tri]);sc=np.where(ti==tj,1,np.sqrt(2))
cols=[]
for v in range(nv):
    e=np.zeros(nv);e[v]=1;cols.append(sps.csc_matrix(-(((assemble(e[:N],e[N:])[:M,:M]-H0)[ti,tj]*sc)[:,None])))
A=sps.vstack([sps.csc_matrix(Aeq),-sps.identity(nv),sps.hstack(cols)]).tocsc();b=np.r_[1,np.zeros(nv),H0[ti,tj]*sc]
st=clarabel.DefaultSettings();st.verbose=False;st.max_threads=1
sol=clarabel.DefaultSolver(sps.csc_matrix((nv,nv)),obj,A,b,[clarabel.ZeroConeT(1),clarabel.NonnegativeConeT(nv),clarabel.PSDTriangleConeT(M)],st).solve()
r=np.array(sol.x);U,m=r[:N],r[N:];val=-(obj@r)
zz=np.array(sol.z)[1+nv:]/sc;Z=np.zeros((M,M));Z[ti,tj]=zz;Z[tj,ti]=zz;w,Q=np.linalg.eigh(Z)
print('n',n,'N',N,'joint',joint,sol.status,'sigma %.5f'%(val/d),'vB2 slope %.5f'%(val/(2*n)),'dual eigs',w[-5:],'dual obj',sol.obj_val_dual)
if len(sys.argv)>4:
    for i in range(0,N,max(1,N//20)):print('%.3f U=%.3f m=%.3f'%((X[i]+X[i+1])/2,U[i],m[i]))
    for q in(-1,-2):
        v=Q[:,q]*np.sqrt(max(w[q],0));print('dual vec mu',v[-1] if joint else 0,'z',np.round(v[:Mx][::max(1,Mx//20)],3),v[Mx-1])
