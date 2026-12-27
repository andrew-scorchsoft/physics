from rays import *
for f in sys.argv[1:]:
    s=Opt(f); Z=np.exp(np.linspace(np.log(.3),np.log(6),300)); q=[p.ev(np.log(Z),0*Z) for p in s.sp]; i=q[0].argmin(); ph=s.Phi.ev(np.log(Z),0*Z)
    out=[]
    for c in(.02,1.,1e3):
        k=s.trace(np.array([1e-3*min(c,1)]),c,40.,np.linspace(0,40,1601),rtol=1e-8); r,z=k.y[0],k.y[1]; j=np.where(r<0)[0]; out.append('c=%g:%s'%(c,'cross Z=%.2f'%z[j[0]] if len(j) else 'clear r/r0=%.3g'%(r[-1]/(1e-3*min(c,1)))))
    print(f,'a=%.4f Q0min %.3f at %.2f Q1/Q0 max %.1f Phi %.3f'%(s.a,q[0].min(),Z[i],(q[1]/q[0]).max(),ph.max()),out,flush=True)
