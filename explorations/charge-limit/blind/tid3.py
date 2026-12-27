from pde import *; from ir import frame
for a,sx in ((.4,None),(.5,.6787)):
  for sz in ((16,26),(20,34)):
    s=S2(*sz,2,2.,4); U=s.dirvals(.1)
    for b in np.r_[np.arange(.2,a,.15),a]: U=s.solve(U,b)[0]
    P,T,d=frame(s,U,a); sh=(sz[1]-1,sz[0]-1); P=P.reshape(sh);T=T.reshape(sh); R=s.R[1:]; j=sz[0]//2
    lr=np.log(R[:-1]); o=[]
    for k in range(sz[1]-2):
        if 20<R[k]<3e4: o.append((round(R[k],1),float('%.4g'%(P[k,j]*R[k]**2)),float('%.4g'%(T[k,j]*R[k]**2))))
    x=np.log([q[0] for q in o]); print('bare a',a,sz,'xi2 %.1e'%s.info(U,a)['xi2'],'z=%.2f'%s.zz[j+1],o); print('  fitted powers of R: R_kk %.3f  R_kphikphi %.3f'%(np.polyfit(x,np.log(np.abs([q[1] for q in o])),1)[0],np.polyfit(x,np.log(np.abs([q[2] for q in o])),1)[0]),'expected 2-2s, 2-s with s',sx,flush=True)
