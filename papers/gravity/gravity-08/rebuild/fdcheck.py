# independent derivation check: adjoint gradient of terminal data (C_T,X_T,z_T) vs finite differences
import numpy as np
from scipy.integrate import solve_ivp
def f(U,k):
    v,y,z,X=U; E=1/(1-2*v); g=(v+y)*E; w=y+z
    return np.array([z-v,2*y-w*g,2*z-k*w*g,-(g*g+(4*v+2*y)*E)+X*(3-g-w*E)+k*X*(g-X)])
def A(U,k):
    v,y,z,X=U; E=1/(1-2*v); g=(v+y)*E; w=y+z; gv=E+2*g*E; gy=E; Ev=2*E*E
    M=np.zeros((4,4)); M[0]=[-1,0,1,0]
    M[1]=[-w*gv,2-g-w*gy,-g,0]; M[2]=[-k*w*gv,-k*(g+w*gy),2-k*g,0]
    M[3]=[-(2*g*gv+4*E+(4*v+2*y)*Ev)+X*(-gv-w*Ev)+k*X*gv, -(2*g*gy+2*E)+X*(-gy-E)+k*X*gy, -X*E, 3-g-w*E+k*(g-2*X)]
    return M
def out(U,k):
    ev=lambda x,u:u[1]; ev.terminal=True; ev.direction=-1
    s=solve_ivp(lambda x,u:f(u,k),(0,20),U,events=ev,rtol=1e-12,atol=1e-14,method='DOP853'); return s.y[:,-1],s.t[-1]
if __name__=="__main__":
  for k,U in ((1,[.2,.15,.45,.6]),(3,[.15,.05,.4,.5]),(1,[.25,.1,.5,1.5])):
      U=np.array(U); T,x=out(U,k); print(k,T,x)
      fT=f(T,k); L=[]
      for i in (0,3,2):
          l=np.zeros(4); l[i]=1; l[1]=-fT[i]/fT[1]; L.append(l)
      # adjoint inward in t: dU/dt=-f, dl/dt=A^T l
      def rhs(t,s):
          U=s[:4]; return np.concatenate([-f(U,k)]+[A(U,k).T@s[4+4*j:8+4*j] for j in range(3)])
      s=solve_ivp(rhs,(0,x),np.concatenate([T]+L),rtol=1e-12,atol=1e-14,method='DOP853').y[:,-1]
      G=np.array([s[4+4*j:8+4*j] for j in range(3)])
      F=np.zeros((3,4)); h=1e-5
      for i in range(4):
          e=np.zeros(4); e[i]=h; p=out(U+e,k)[0]; m=out(U-e,k)[0]; F[:,i]=((p-m)/(2*h))[[0,3,2]]
      print(abs(s[:4]-U).max(), abs(G-F).max(), abs(G).max())
  