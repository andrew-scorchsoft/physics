"""D259 break: a stable local isotropic medium with an exact 1/r field and Einstein-sign frame dragging between unlike bodies.
E[sigma,A] = 1/2|grad sigma|^2 + lam/4 (sigma^2-1)^2 - delta sigma + 1/2 sum_i|grad A_i|^2 + eps rho sigma - sigma A.j
h_00 contains -2 eps sigma, h_0i = sigma A_i : both are operators of the medium, matter couples linearly.
Lattice minimisation. Spin parts by exact second-order formula E2 = -1/2 (sigma j) G (sigma j)."""
import numpy as np
n=48; k=2*np.pi*np.fft.fftfreq(n); K=np.meshgrid(k,k,k,indexing='ij')
lap=sum(2-2*np.cos(q) for q in K); inv=np.where(lap==0,0,1/np.where(lap==0,1,lap))
x=np.arange(n)-n//2; X,Y,Z=np.meshgrid(x,x,x,indexing='ij')
lam,delta,eps=2.0,0.10,0.80   # flips a ball only if its radius exceeds about 3*tension/(2(eps-delta)) = 2.9
def ball(c,R):
    r=np.sqrt((X-c[0])**2+(Y-c[1])**2+(Z-c[2])**2); return 0.5*(1-np.tanh((r-R)/0.5)),(X-c[0],Y-c[1])
def E0(s,rho):
    g=0.5*(s*np.fft.ifftn(lap*np.fft.fftn(s)).real).sum()
    return g+(lam/4*(s*s-1)**2-delta*s+eps*rho*s).sum()
def relax(s,rho,it=250,dt=1.0):
    den=1/(1+dt*(lap+2*lam))
    for _ in range(it):
        f=-lam*s*(s*s-1)+delta-eps*rho+2*lam*s
        s=np.fft.ifftn(np.fft.fftn(s+dt*f)*den).real
    return s
def ground(rho,starts):
    out=[(E0(q,rho),q) for q in (relax(s,rho) for s in starts)]
    e=[o[0] for o in out]; return out[int(np.argmin(e))][1],e
def cross(s,a,b):
    """double spin difference/4 of E2 = -(sigma j_a) G (sigma j_b)"""
    t=0
    for i in (0,1):
        t-=(s*a[i]*np.fft.ifftn(inv*np.fft.fftn(s*b[i])).real).sum()
    return t
def current(c,R):
    r,(dx,dy)=ball(c,R); return r,(-dy*r,dx*r)
def run(name,ca,Ra,cb,Rb):
    ra,ja=current(ca,Ra); rb,jb=current(cb,Rb); rho=ra+rb; one=np.ones_like(rho)
    pa,pb=one-2*ra,one-2*rb
    s,e=ground(rho,[one,pa,pb,pa*pb,-one])
    sa=s[tuple(int(v)+n//2 for v in ca)]; sb=s[tuple(int(v)+n//2 for v in cb)]
    print(f"{name}: energies minus lowest [none,a,b,both,all]={np.round(np.array(e)-min(e),2)}; sigma in a {sa:+.2f}, in b {sb:+.2f}; "
          f"E_spin/E_spin(ordinary) = {cross(s,ja,jb)/cross(one,ja,jb):+.3f}")
run("big source, small probe ",(-7,0,0),7,(9,0,0),2)
run("two small probes        ",(-7,0,0),2,(9,0,0),2)
run("two big bodies          ",(-12,0,0),7,(11,0,0),7)
