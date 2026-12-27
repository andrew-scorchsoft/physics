from g import *
print("g_j against closed forms")
for T,sg in (("B",1),("C",-1),("D",1)):
  for n in (4,9):
    d,pos,cb,gam,h,rk,_,_=node(T,n); pos=np.array(pos); x=pos.sum(0)/2/(gam*h)
    g=(pos*(1/np.tan(pi*(pos@x)))[:,None]).sum(0)
    print(T,n,"x=",np.round(x[[0,-1]],3),"err off the fixed points %.0e"%max(abs(g[j]-sg/np.tan(2*pi*x[j])) for j in range(n) if abs(2*x[j]-round(2*x[j]))>1e-9),"at fixed points:",[float(round(g[j],12)) for j in range(n) if abs(2*x[j]-round(2*x[j]))<1e-9])
print("character sizes at l=P/2 (not divisible by P)")
for T,n in (("A",12),("A",24),("C",11),("C",23),("D",13),("D",25)):
    d,pos,cb,gam,h,rk,_,vec=node(T,n); x=np.array(pos).sum(0)/2/(gam*h); P=gam*h
    f=lambda W,l:abs(np.exp(2j*pi*l*(np.array(W)@x)).sum())
    print(T,n,"P",P,"vector %.1f sym2 %.1f anti2 %.1f"%(f(vec,P//2),f(sym(vec),P//2),f(anti(vec),P//2)),"max over other l<P: %.1f"%max(f(sym(vec),l) for l in range(1,P) if l!=P//2))
print("small-eps: |T| e^{k0/eps} eps at t_*, against prediction from A_1 ~ -{a}/omega")
th=theory("SYMC",4)
for eps in (.1,.05,.02,.01):
    ev=Ev(th,eps*np.exp(.4j*pi),-1); t=ev.terms(ev.om*th.tst+0j); a=min(min(c.real-c.imag/np.tan(.4*pi),1-(c.real-c.imag/np.tan(.4*pi))) for c in ev.cur)
    print(eps,"%.4f"%(abs(t[0])*np.exp(ev.k0eps)*eps),"min{a} %.4f"%a, "logdet part * e^{k0/eps}: %.3f"%(abs(t[3])*np.exp(ev.k0eps)))
