import re
src=open('bump.py').read().split("print('n")[0]; exec(src)
for n,A,c,w,eps in [(3,.3,.5,.1,.02),(3,1.,.15,.01,1e-4)]:
  for N in (10000,20000,40000,80000):
    v,cs,neg,a,mm,zm=run(n,lambda b:A*np.exp(-((b-c)/w)**2)*b/c+eps*b**2,N); print(n,A,c,N,'%.7f %.7f %.3e neg %d  margin thm %.2e'%(v,cs,v-(1+cs)/2,neg,v-(n-1)/(2*n)-cs))
