# descend (and climb) in q from a stored state on the same or a new plain/clustered grid; adaptive halving. args: tag start step smin qmin tmax [Nx Ny cx cy]
import sys;sys.path.insert(0,'code')
from sol import *
from ev import evalu
tag,start=sys.argv[1:3];step,smin,qmin,tmax=map(float,sys.argv[3:7])
u0,q0,a,sp=load(start);sp=tuple(sp)
if len(sys.argv)>7: ns=(int(sys.argv[7]),int(sys.argv[8]),eval(sys.argv[9]),eval(sys.argv[10]))
else: ns=sp
g=mk(*ns);u=u0 if ns==sp else interp(mk(*sp),u0,g);p=Prob(g,1);t0=time.time();H=[];f=q0/2;st=step;n=f;out=open(f'{tag}.dat','a')
while (n>=qmin-1e-9 if step>0 else n<=qmin+1e-9) and time.time()-t0<tmax:
    gs=u if len(H)<2 else H[-1][1]+(H[-1][1]-H[-2][1])*LD((n-H[-1][0])/(H[-1][0]-H[-2][0]))
    v,_,_,ok=p.newton(gs,2*n,a,tol=1e-5,maxit=12)
    if ok and np.abs(v[6]).max()>1:
        R,K,x2=g.resid(v,2*n,a,True);r=evalu(v,2*n,ns);H=(H+[(n,v)])[-2:]
        l=f'{a} {n:.5f} {r["O2"]:.5f} {r["Ktx"]:.2f} {r["K150"]:.2f} {K.max():.2f} {r["L"]:.2f} {r["L150"]:.2f} {np.abs(x2).max():.2e} {len(p.hist)} {time.time()-t0:.0f}';print(l,flush=True);out.write(l+'\n');out.flush()
        np.savez(f'{BASE}/state/{tag}_{n:.5f}.npz',u=v,q=2*n,a=a,spec=np.array(ns,dtype=object),ur=g.ur);f=n;n=round(f-st,6)
    else:
        print(f'# {tag} a {a} fail at {n} steps',[float('%.1e'%h[1]) for h in p.hist][-5:],flush=True)
        if not H: break
        st/=2
        if abs(st)<smin: break
        n=round(f-st,6)
print(f'# {tag} a {a} END last {f:.5f}',flush=True)
