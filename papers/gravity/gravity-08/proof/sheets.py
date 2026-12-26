# state (v=m/r, y=4 pi r^2 p, z=4 pi r^2 eps, X=c^2 dln zeta/dln r), x=ln r, k=1/c^2
# Switching functions of the "stiffest continuation": S_A (terminal compactness), S_B (terminal X)
import os; os.environ['OMP_NUM_THREADS']='1'
import numpy as np, sympy as sp, sys
from scipy.integrate import solve_ivp
v,y,z,X,k=sp.symbols('v y z X k')
E=1/(1-2*v); g=(v+y)*E; w=y+z
F=sp.Matrix([z-v, 2*y-w*g, 2*z-w*g*k, -(g**2+(4*v+2*y)*E)+X*(3-g-w*E)+X*(g-X)*k])
Jm=F.jacobian([v,y,z,X]); f_=sp.lambdify((v,y,z,X,k),list(F),'math',cse=True); j_=sp.lambdify((v,y,z,X,k),[list(Jm.row(i)) for i in range(4)],'math',cse=True)
def rhs(t,u,k):  # t=-x ; state, lamA(3), lamB(4)
    a=u[:4]; f=f_(*a,k); J=np.array(j_(*a,k)); lA=np.array([*u[4:7],0.]); lB=u[7:11]
    return np.r_[-np.array(f), (J.T@lA)[:3], J.T@lB]
def sheet(C,zs,k,Xs=0.,xmax=6,rtol=1e-9):
    E=1/(1-2*C); g=C*E; yp=-zs*g; Xp=-(g*g+4*C*E)+Xs*(3-g-zs*E)+Xs*(g-Xs)*k
    u0=np.r_[C,0,zs,Xs, 1,-(zs-C)/yp,0, 0,-Xp/yp,0,1]
    e1=lambda t,u,k:u[0]-u[2]/3; e2=lambda t,u,k:u[3]-50; e3=lambda t,u,k:u[0]-1e-4
    for e in(e1,e2,e3): e.terminal=True
    s=solve_ivp(rhs,(0,xmax),u0,args=(k,),method='DOP853',rtol=rtol,atol=1e-12,events=[e1,e2,e3])
    U=s.y; V,Y,Z,XX=U[:4]; G=(V+Y)/(1-2*V); W=Y+Z
    SA=-W*G*U[6]; SB=-W*G*U[9]+XX*(G-XX)*U[10]
    return s.t,U,SA,SB,[len(q) for q in s.t_events]
if __name__=='__main__':
    sv=float(sys.argv[1]); C0=float(sys.argv[2])
    for C in (C0,C0+.003,C0+.01,.4,.43):
        if C<C0: continue
        for zs in (.01,.03,.1,.2,.3,.4,.6,1.,2,5):
            if zs>3*C: continue
            t,U,SA,SB,ev=sheet(C,zs,1/sv)
            print('C=%.4f zs=%.2f end t=%.2f ev=%s v=%.3f y=%.3f z=%.3f X=%.2f | lam_zA min %.3g  max SA %.3g at t=%.2f | max SB %.3g at t=%.2f, X there %.3f'%(C,zs,t[-1],ev,*U[:4,-1],U[6].min(),SA[1:].max(),t[1+SA[1:].argmax()],SB[1:].max(),t[1+SB[1:].argmax()],U[3,1+SB[1:].argmax()]))
