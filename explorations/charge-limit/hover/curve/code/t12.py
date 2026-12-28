from hv import *
G0,q0,a0,z0=load('y_R2_N20.pkl')
for el in (1.6,2.5,4.):
    p=auto(2.,16); p.update(dict(s2=-.35,s3=.35,psm=.4,kb=4,el2=el)); G=build(**p); q=reref(G,{nm:evalpts(G0,q0,e) for nm,e in G.els.items()},G0.par.get('el2',1.)); t=time.time()
    print('flux/2Q',G.flux(q)/2/(2*np.sqrt(13)))
    q,a,zh,ok=newton(G,q,a0,z0,verbose=0,maxit=20,cap=.5); X=G.xi(q); m=max(X,key=X.get)
    print(el,ok,a,zh,X[m],m,'t%.0f'%(time.time()-t), {nm:[float(np.round(f(q[nm][:,c]),2)) for c in (0,2,4) for f in (np.min,np.max)] for nm in ('N2','E2','O2','B0_2','B1_2')},flush=True)
    if ok: save(G,q,a,zh,f'z_R2_el{el}.pkl'); G0,q0,a0,z0=G,q,a,zh
