from hov import *; import time
rh,z0,a=float(sys.argv[1]),float(sys.argv[2]),float(sys.argv[3]); ny,nt=int(sys.argv[4]),int(sys.argv[5]); name=sys.argv[6]; ep=float(sys.argv[7]) if len(sys.argv)>7 else .25
g=HB(nt,ygr(ny),6,6.,rh,z0,ep=ep); U=g.ads(); mu=np.sqrt(1+3*rh**2); y=g.y[:,None]; h0=mu/rh*g.sg/np.sqrt(1+rh**2)*(np.sqrt(1+rh**2)-rh*g.c[None])
U[...,5]=(1-y**2)*h0*0+(1-y**2)*mu/rh*g.sg/np.sqrt(1+rh*rh)+y**2*a*g.mub[None]
U[-1]=g.dbc(a)[-1]; R,_=g.F(U,a); g.R0=R.copy(); g.R0[-1]=0; g.R0[0]=0; print('seed res',np.abs(R).max((0,1)),flush=True)
W=np.zeros(g.shape); W[0,:,2]=1/g.nt
dl=1.; st=.1; t0=time.time(); Up=None; dp=None
while dl>0:
    d2=max(0,dl-st); g.dl=d2; G=U if Up is None else U+(U-Up)*(d2-dl)/(dl-dp); r=None
    if G[...,[0,1,2,4]].min()>0: r=g.newton(G,a,itmax=9,cap=2.,con=(W,0.,1.))
    if r is None or r[0][...,[0,1,2,4]].min()<=0: st/=2; print('  fail',d2,flush=True); Up=None if st<.02 else Up; 
    else: Up,dp=U,dl; U=r[0]; a=r[1]; dl=d2; st*=1.4; i=g.info(U,a); print('dl %.4f a %.4f'%(dl,a),'xi2 %.1e K %.4g rh %.4f'%(i['xi2'],i['Kmax'],i['rh']),['%.3f..%.3f'%x for x in i['H']],'t %.0f'%(time.time()-t0),flush=True)
    if st<1e-4: break
if dl==0: pickle.dump(dict(U=U,a=a,rh=rh,z0=z0,ep=ep,y=g.y,nt=nt,De=6,q=6.),open(name+'.pkl','wb'))
