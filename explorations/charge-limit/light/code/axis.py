from hair import *
for f in sys.argv[1:]:
    d=pickle.load(open(f,'rb')); g=G3(d['nt'],d['y'],d['De'],d['q'],d['al'],prof=lambda R:(1+R*R)**(-4.)); g.setref(d.get('Ur')); U=d['U']; A=g.ax(U)[1:-1]; R=g.R[1:-1]
    N=np.sqrt(A[:,0])/R; V=N-A[:,5]/R; i=A[:,6].argmax(); j=V.argmin(); L=np.trapezoid(np.where(A[:,6]>.5*A[i,6],np.sqrt(A[:,1])/R,0),R)
    ratio=A[:,5]/np.sqrt(A[:,0]); m=np.sqrt(d['De']*(d['De']-3))
    print(f,'a %.5f Phi %.4f R* %.3f lapse %.4f  Vmin(q=m) %.4f at %.3f  max A/lapse %.4f (q/m)*that %.4f proper half-width %.3f g_transverse %.2f g_radial %.3f'%(d['a'],A[i,6],R[i],N[i],V[j],R[j],ratio.max(),d['q']/m*ratio.max(),L,A[i,3+1],A[i,1]))
