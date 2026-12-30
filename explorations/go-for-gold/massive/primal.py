"""Independent primal check of dual.py. Write mu_h(b) = b Q log(L/b) + nu_h(b). The first piece IS massless exchange (cut at b<L), so nu_h must reproduce
P/(1+q^2)+c0-c1 q^2 for 0<=q<=q1, with nu_h(b) >= -b Q log(L/b): new physics may eat into the graviton's own tail but not below zero. nu lives at b<Bmax.
eps = smallest uniform misfit max_q |residual| (absolute, units of 1/(2 M_eff^2 ...)) over d5; eps~0 means a positive measure exists."""
import numpy as np,sys;from scipy.optimize import linprog;from scipy.special import j0;from dual import rules
def misfit(q1,x,logL,c3,chs=('00','10','11'),Bmax=14.,ppo=9,weight=lambda q:0*q+1.):
    Q=x*(1-x);R=rules(c3,x);db=2*np.pi/q1/ppo;b=np.arange(db/2,Bmax,db);nb=len(b);nq=int(1.4*Bmax*q1/np.pi)+10
    q=q1*np.sin(np.pi/2*np.arange(nq)/(nq-1));J=j0(np.outer(q,b));n=len(chs)*(nb+1)+2;Au=[];bu=[];lo=[]
    for i,h in enumerate(chs):
        P,c0,c1,e0,e1=R[h];a=P/(1+q*q)+c0-c1*q*q;d=e0-e1*q*q
        for sg in(1,-1):
            M=np.zeros((nq,n));M[:,i*(nb+1)]=sg;M[:,i*(nb+1)+1:(i+1)*(nb+1)]=sg*J;M[:,-2]=-sg*d;M[:,-1]=-weight(q);Au.append(M);bu.append(sg*a)
        lo+=[(0.,None)]+[(-Q*bb*db*max(logL-np.log(bb),0),None) for bb in b]
    c=np.zeros(n);c[-1]=1;r=linprog(c,A_ub=np.vstack(Au),b_ub=np.concatenate(bu),bounds=lo+[(-10,10),(0,None)],method='highs')
    return r.fun,r.x[-2]
if __name__=="__main__":
    import multiprocessing as mp;mp.set_start_method('fork',force=True)
    for x,l in((1.,75),(.99,75),(.5,10),(.5,75),(.5,140),(.1,75)):
        print("x",x,"log",l,[(T,"%.1e"%misfit(T**.5,x,l,.25)[0]) for T in(9,16,25,36,64,100,150,225,300,400)],flush=True)
    # tolerance: allow every elastic amplitude to be wrong by a fraction delta of its natural contact size 0.4+q^2/24
    w=lambda q:.4+q*q/24
    from multiprocessing import Pool
    cs=[.05,.15,.2,.225,.25];J=[(T,x,l,c) for x,l in((1.,75),(.99,75),(.5,75),(.5,140)) for T in(100,225,400,800) for c in(cs if x>.5 and x<1 or x==.5 else cs+[.275])]
    global f
    def f(a): T,x,l,c=a;return misfit(T**.5,x,l,c,weight=w,Bmax=9.,ppo=7)[0]
    with Pool(4) as P: r=dict(zip(J,P.map(f,J,chunksize=1)))
    for x,l in((1.,75),(.99,75),(.5,75),(.5,140)):
        for T in(100,225,400,800): print("x",x,"log",l,"|t|max",T,"delta by c3:",{k[3]:round(float(v),3) for k,v in r.items() if k[:3]==(T,x,l)},flush=True)
