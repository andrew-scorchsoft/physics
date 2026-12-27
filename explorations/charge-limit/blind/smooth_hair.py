from pde import *; from t3 import ax; from ir import scale_sol,frame
import sys,time,pickle
De=int(sys.argv[1]);q=float(sys.argv[2]);aas=list(map(float,sys.argv[3].split(',')));nz=int(sys.argv[4]);ny=int(sys.argv[5])
a0=aas[0]; s1,E=scale_sol(a0,q,De,nz)
m=float(sys.argv[6]); s=S2(nz,ny,De,q,m); A=s.ads()
U=A.copy(); g=np.repeat(s.frac**2,nz); 
for f in range(nf): U[f]=A[f]+g*(np.tile(E[f],ny)-A[f])
U[5]=np.repeat(s.frac,nz)*np.tile(E[5],ny)
for a in aas:
    t=time.time(); r=s.solve(U,a,verb=0,itmax=30)
    if r is None: print('fail',a); break
    U=r[0]
    if a!=a0:
        b=a0
        while b<a-1e-9: b=min(a,b+.05); E=s1.solve(E,b)[0]
        a0=a
    i=s.info(U,a); ph=ax(s,U[6]); q6=(lag(s.zz)[0]@U[6].reshape(ny,nz).T)
    print('De',De,'q',q,'a',a,nz,ny,'xi2 %.1e'%i['xi2'],'IR row-1D %.1e'%np.abs(U.reshape(nf,ny,nz)[:,-1]-E).max(),'Kmax2D %.2f Kmax IR %.2f'%(i['K'].max(),s1.info(E,a)['K'].max()),'at R=%.2f'%s.R[np.argmax(np.where(i['K']==i['K'].max(),1,0))//(nz-1)+1],'t %.0f'%(time.time()-t))
    print('   R      :',np.round(s.R[1::max(1,ny//8)],3)); print('   Phi_ax :',np.round(ph[1::max(1,ny//8)],4),' IR(1D)',round(ph[-1],4)); print('   O*r^De :',np.round(q6[1::max(1,ny//8)],4),flush=True)
    pickle.dump((U,a,q,De),open('hair_D%d_q%g_a%g_%d_%d.pkl'%(De,q,a,nz,ny),'wb'))
