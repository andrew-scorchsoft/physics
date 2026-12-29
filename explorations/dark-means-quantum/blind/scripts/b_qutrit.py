"""b_sdp.py for a qutrit and a qubit. Larger, so SCS and one random direction per delta."""
import numpy as np, cvxpy as cp, b_sdp as b
import cvxpy.problems.problem as P
old=cp.Problem.solve
cp.Problem.solve=lambda self,**k: old(self,solver=cp.SCS,eps=1e-6,max_iters=20000)
sm=np.array([[0,1],[0,0]],complex); a=np.array([[0,1,.4],[0,0,1.3],[0,0,0]],complex); I3,I2=np.eye(3),np.eye(2)
A=np.kron(a,I2);B=np.kron(I3,sm); m=.6
for name,Vs in (("both dark, overlap 0.6",[A+m*B,np.sqrt(1-m*m)*B]),("neither dark: A+A^T, sx",[A+A.T,B+B.T])):
    for d in (1e-2,1e-3,1e-4): print(name,"delta=%g"%d,"max|L'-L|=%.4f |L|=%.2f %s"%b.run(Vs,3,2,1,d),flush=True)
