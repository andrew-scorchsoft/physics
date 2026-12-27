# smooth profile mu=a/sqrt(1+r^2), 2D
from pde import *; from t3 import ax
import time,sys,pickle
def run_bare():
    for nz,ny in ((14,14),(18,18)):
        s=S2(nz,ny,2,2.); U=s.dirvals(.1); U[5][~s.uv]=.1*np.repeat(s.frac,nz)[~s.uv]
        for a in (.2,.4,.55,.62,.65,.67):
            t0=time.time(); r=s.solve(U,a); 
            if r is None: print('fail',a); break
            U=r[0]; i=s.info(U,a)
            ex=S2(nz,1,2,2.); E=ex.dirvals(.1)
            for b in np.linspace(.1,a,4): E=ex.solve(E,b)[0]
            ie=ex.info(E,a); print(nz,ny,'a',a,'xi2 %.1e'%i['xi2'],'max|U(ir)-U1D| %.1e'%np.abs(U.reshape(nf,ny,nz)[:,-1]-E).max(),'Kmax %.3f K_IR1D max %.3f'%(i['K'].max(),ie['K'].max()),'t %.1f'%(time.time()-t0),flush=True)
        pickle.dump((U,a),open('bare_%d_%d.pkl'%(nz,ny),'wb'))
if __name__=='__main__': run_bare()
