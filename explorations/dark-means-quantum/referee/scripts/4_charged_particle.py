"""Can a LONE charged particle take in a lightlike kick? Yes, by shining: e + kick -> e + photon, at order e.
Tree-level scalar QED, <p',q,eps| h^{ab}T_ab(k) |p> with k^2=0 and h a helicity-2 polarisation. Gauge checks included."""
import numpy as np
rng=np.random.default_rng(5); eta=np.diag([-1,1,1,1.]); d=lambda a,b:a@eta@b
def amp(p,pp,q,k,ep,h,m,e=1.):
    H=lambda a,b:a@eta@h@eta@b
    vA=lambda a,b:-e*d(ep,a+b); vh=lambda a,b:2*H(b,a)
    p1=p-q;p2=p+k
    s=vA(p,p1)*vh(p1,pp)/(d(p1,p1)+m*m)+vh(p,p2)*vA(p2,pp)/(d(p2,p2)+m*m)+2*e*(H(ep,p)+H(pp,ep))
    Q=p-pp;A=-e*(p+pp)/d(Q,Q)
    s+=2*(H(Q,q)*d(A,ep)-H(Q,ep)*d(A,q)-H(A,q)*d(Q,ep)+H(A,ep)*d(Q,q)); return s
m=1.;worst=0;vals=[]
for w in(0.05,0.5,2.):
    tot=[]
    for _ in range(400):
        p=np.array([m,0,0,0.]);k=w*np.array([1,0,0,1.])
        c=rng.uniform(-1,1);f=rng.uniform(0,2*np.pi);n=np.r_[1,np.sqrt(1-c*c)*np.cos(f),np.sqrt(1-c*c)*np.sin(f),c]
        q0=w*m/(m+w*(1-c));q=q0*n;pp=p+k-q
        assert abs(d(pp,pp)+m*m)<1e-9
        a=np.cross(n[1:],[.3,.7,.2]);a/=np.linalg.norm(a);b=np.cross(n[1:],a)
        x,y=np.eye(4)[1],np.eye(4)[2]
        hs=[(np.outer(x,x)-np.outer(y,y))/np.sqrt(2),(np.outer(x,y)+np.outer(y,x))/np.sqrt(2)]
        eps=[np.r_[0,a],np.r_[0,b]]
        xi=x*rng.normal()+y*rng.normal()+k*rng.normal()
        worst=max(worst,abs(amp(p,pp,q,k,q,hs[0],m)),abs(amp(p,pp,q,k,eps[0],np.outer(k,xi)+np.outer(xi,k),m)))
        tot.append(sum(amp(p,pp,q,k,E,h,m)**2 for E in eps for h in hs)/2)
    vals.append((w,np.mean(tot)))
print("largest gauge violation: %.1e"%worst)
for w,v in vals: print(f"kick energy {w} m: mean |<e gamma|h.T|e>|^2 = {v:.4g} e^2 m^2")
