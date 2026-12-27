import sys;sys.argv=['x','4'];src=open('saddle.py').read().split("g=np.array")[0];exec(src)
for De,p,a,s in [(2.,1.0329,2.2138,1.49),(4,.7599,1.6548,1.487),(5,.6892,1.5255,1.487),(6,.6355,1.4369,1.487),(7,.5927,1.3728,1.487),(8,.5575,1.3244,1.487)]:
    x=fsolve(grad,np.log([p,a]),xtol=1e-8);h=.01
    H=np.array([(np.array(grad(x+h*e))-np.array(grad(x-h*e)))/(2*h) for e in np.eye(2)]);H=(H+H.T)/2
    lm=lambda y:np.log(ev(*np.exp(y))[3])
    m=np.array([(lm(x+h*e)-lm(x-h*e))/(2*h) for e in np.eye(2)])
    c=1/(m@np.linalg.inv(H)@m);print(De,'mu=%.4f d2(q/D)/dlnmu2=%.2f  -> per (ln a)^2: %.1f ; a_pk/a1 pred %.4f'%(np.exp(lm(x)),c,c*s*s,np.exp(lm(x)/s)),flush=True)
