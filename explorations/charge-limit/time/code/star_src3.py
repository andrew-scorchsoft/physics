from star_src import *
n=81
for f in sys.argv[1:]:
    s=Opt(f); Zz=np.linspace(1,3,2001); z0=Zz[np.argmax(s.Phi.ev(np.log(Zz),0*Zz))]; h=s.h(np.array([1e-9]),np.array([z0])); a,b=np.sqrt(h[0][0]),np.sqrt(h[1][0]); be=np.linspace(.002,np.pi-.002,n); al=np.arctan2(a*np.sin(be),b*np.cos(be))
    te=np.linspace(0,14,1401); out=[]
    for i in range(n):
        u=np.array([a*np.sin(be[i]),b*np.cos(be[i])]); p=u/np.array([a*a,b*b]); ev=lambda t,y:y[1]-2e-3; ev.terminal=True
        out.append(solve_ivp(s.rhs,(0,14),np.array([1e-8*np.sin(be[i]),z0,p[0],p[1]]),rtol=1e-8,atol=1e-10,method='DOP853',t_eval=te,events=ev))
    ax=[round(float(np.degrees(be[i])),1) for i,k in enumerate(out) if (k.y[0]<-1e-6).any()]; cr=[]
    for i in range(n-1):
        m=min(out[i].y.shape[1],out[i+1].y.shape[1]); A,B=out[i].y[:,:m],out[i+1].y[:,:m]; w=np.gradient(A[1])*(B[0]-A[0])-np.gradient(A[0])*(B[1]-A[1]); j=np.where(w[5:]<0)[0]
        if len(j): cr.append((round(float(np.degrees(be[i])),1),round(float(te[j[0]+5]),2)))
    hit=[(round(float(np.degrees(be[i])),1),round(float(k.t[-1]),2),round(float(k.y[0][-1]),2)) for i,k in enumerate(out) if k.status==1]
    print(f,'a=%.4f Z0 %.3f'%(s.a,z0),'axis returns',ax[:8],'neighbour crossings (angle,t)',cr[:8],len(cr)); print('   boundary hits %d of %d:'%(len(hit),n),hit[::5],flush=True)
