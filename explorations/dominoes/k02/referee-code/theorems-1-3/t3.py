from g import *
print("eps scaling: |remainder| e^{k0/eps} and times eps")
for nm,n in [("SYMB",3),("SpAF",3),("SYMG2",2)]:
  th=theory(nm,n)
  for eps in (.8,.4,.2,.1,.07):
    ev=Ev(th,eps*np.exp(.4j*pi),-1); u,res=ev.newton(ev.om*th.tst+0j); t=ev.terms(u); s=abs(sum(t[:4])); f=np.exp(ev.k0eps)
    d=red(ev.direct(u)-ev.P()-np.log(th.Gz))
    print(nm,n,eps,"rem %.3e direct %.3e"%(s,abs(d)),"rem*e^(k0/eps) %.4f"%(s*f),"*eps %.4f"%(s*f*eps),"T part %.3f"%(abs(t[0])*f),"others",*("%.2e"%(abs(z)*f) for z in t[1:4]),flush=True)
