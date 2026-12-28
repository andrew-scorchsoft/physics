# fixed a, lower q by steps then arclength through fold. args: state prefix ref(self|file|ads) dq0 kmax maxsteps
from sol import *
fn,pre,rf,dq0,Kmax,ms=sys.argv[1:7];dq0=float(dq0);Kmax=float(Kmax);ms=int(ms)
u,q,a,sp=load(fn);g=mk(*sp);
if rf=='self': g.setref(u)
elif rf=='same': g.setref(loadr(fn))
elif rf!='ads': g.setref(load(rf)[0])
p=Prob(g,1);t=time.time();log=[]
def rep(u,q,tag=''):
    k=Kpeak(g,u,q,a);log.append((q/2,k[0]));print(f"a {a} q/qW {q/2:.6f} K {k[0]:.2f} y {k[1]:.4f} O2 {k[3]:.4f} xi2 {k[2]:.1e} it {len(p.hist)} t {time.time()-t:.0f} {tag}",flush=True);return k
u1,_,_,ok=p.newton(u,q-2*dq0,a,tol=1e-7); assert ok
H=[(u,q),(u1,q-2*dq0)];rep(*H[-1]);w=1.
# secant arclength; norm: rms du^2 + w dq^2
ds=None;turned=0;qmin=q
for it in range(ms):
    du=(H[-1][0]-H[-2][0]);dl=H[-1][1]-H[-2][1];nm=float(np.sqrt((du**2).sum()/g.n+w*dl**2));ds=nm if ds is None else ds
    tan=(( du/LD(nm)).astype(float),dl/nm*w)
    u0,q0=H[-1];gu=u0+tan[0]*LD(ds);gq=q0+tan[1]/w*ds
    u1,q1,_,ok=p.newton(gu,gq,a,par='q',tan=tan,ref=(u0,q0),ds=ds,tol=1e-7,maxit=9)
    if not ok:
        ds/=2;print('  cut',ds,p.hist[-1],flush=True)
        if ds<1e-6: break
        continue
    H=H[-1:]+[(u1,float(q1))];k=rep(u1,float(q1),f'ds {ds:.3f}');n=len(p.hist)
    if q1<qmin: qmin=float(q1);save(pre+'_min',g,u1,float(q1),a)
    else: turned+=1
    save(pre+'_last',g,u1,float(q1),a)
    if n<=4: ds*=1.6
    if n>=7: ds/=1.5
    if k[0]>Kmax or turned>=3: break
np.savetxt(BASE+f'/state/{pre}.log',np.array(log));L_=np.array(log);i=L_[:,0].argmin()
if 0<i<len(L_)-1:
    s=np.polyfit(np.log(L_[i-1:i+2,1]),L_[i-1:i+2,0],2);lk=-s[1]/2/s[0];print('FOLD q/qW',np.polyval(s,lk),'K',np.exp(lk))
