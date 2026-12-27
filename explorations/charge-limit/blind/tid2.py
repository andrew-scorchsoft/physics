from pde import *; from t3 import ax; from ir import frame
import pickle,glob
for fn in ('sm_D2_q2_20_36_a0.800.pkl','bare_18_18.pkl'):
    d0=pickle.load(open(fn,'rb'))
    if 'bare' in fn: U,a=d0; s=S2(18,18,2,2.); nz,ny=18,18
    else: U,a,q,De,nz,ny,m,E=d0; s=S2(nz,ny,De,q,m)
    P,T,d=frame(s,U,a); P=P.reshape(ny-1,nz-1)[:,-1]; Q0,Q1=[ax(s,U[i])[1:] for i in(0,1)]
    print(fn,'R, R_kk with unit energy ( ~R^2), lambda^2 R_kk (local)'); 
    for k in range(ny//3,ny-1,2): print('  %.4g  %.5g  %.6g'%(s.R[1:][k],P[k]*s.R[1:][k]**2,P[k]*Q1[k]))
