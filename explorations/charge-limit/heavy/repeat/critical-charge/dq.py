from ad import *
f,tq,tag,da=sys.argv[1],float(sys.argv[2]),sys.argv[3],float(sys.argv[4]); opt=opts(sys.argv[5])
P,u,a,q2=start(f); z=np.load(f); P.ref=np.ascontiguousarray(z['ref']); t=(tq*P.Dl)**2; L=LU(); L.its=(0,0); n=int(opt.pop('nq',4)); T=(np.zeros(u.size),1.)
for q in np.linspace(q2,t,n+1)[1:]:
    r=arck(P,u,a,q,T,0.,'a',L,itmax=14); print(q,r[3],flush=True); assert r[3]; u=r[0]; rep(P,u,a,q,tag); P.setref(u)
r=arck(P,u,a,t,T,0.,'a',L); u=r[0]; r1=arck(P,u,a,t,T,da,'a',L); print(r1[3]); rep(P,r1[0],r1[1],t,'step')
track(P,(a,u),(r1[1],r1[0]),t,None,tag,**opt)
