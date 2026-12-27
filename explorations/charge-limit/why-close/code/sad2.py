import sys;sys.argv=['x','4'];src=open('saddle.py').read().split("g=np.array")[0];exec(src)
for De,p,a in [(2.25,.97,2.1),(2.,1.02,2.2),(12,.46,1.21),(16,.40,1.15),(24,.33,1.10)]:
    x=fsolve(grad,np.log([p,a]),xtol=1e-8);p,a=np.exp(x);o=ev(p,a);print(De,np.hypot(*grad(x)),'p0=%.4f A0=%.4f q/D=%.6f Q=%.5f M=%.5f mu=%.5f'%(p,a,o[0]/De,*o[1:]),flush=True)
