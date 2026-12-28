from thr import *
def look(f):
    P,u,a,q2,z=load(f); d=P.diag(u,q2); x=np.abs(d['xi2'][:-1]); W=(P.X+1j*P.Y).reshape(P.nR,P.nc)[:-1]; zt=P.z0*(1+W)/(1-W)
    print(f,'a %.4f z0 %.4f nR %d nc %d'%(a,P.z0,P.nR,P.nc)); 
    for nm,y in (('xi2',x),('K',d['K'][:-1]),('phi',np.abs(d['phi'][:-1])),('E2',-d['F2'][:-1]/2)):
        i,j=np.unravel_index(y.argmax(),y.shape); print('  max',nm,'%.3e at R %.3f c %.3f  z %.4f r %.4f'%(y[i,j],P.R[i],P.c[j],zt[i,j].real,zt[i,j].imag))
    # last 12 R rows max xi2, spectral tails per field
    print('  xi2 by ring',' '.join('%.0e'%v for v in x.max(1)[::4])); V=lg.legvander(P.y,P.nc-1); print('  tails',' '.join('%.0e'%np.abs(np.linalg.solve(V,u[:,:,k].T))[-3:].max() for k in range(7)))
    # axis facing the boundary (c=-1) : profile
    N=-d['gtt'][:-1]*zt.real**2*0-d['gtt'][:-1]; p2=q2*d['A'][:-1]**2/N; j=0
    print('  axis c=%.4f'%P.c[j]); 
    for i in range(0,P.nR-1,max(1,P.nR//16)): print('    R %.3f z %.5f  sqrt(-gtt)*z %.3e phi %.5f E2 %.4f q2A2/h %.3f K %.2f'%(P.R[i],zt[i,j].real,np.sqrt(N[i,j])*zt[i,j].real,abs(d['phi'][i,j]),-d['F2'][i,j]/2,p2[i,j],d['K'][i,j]))
    return P,u,d
if __name__=='__main__':
    for f in sys.argv[1:]: look(f)
