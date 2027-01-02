"""Lower chart: Moebius local maps with moduli derivative; upper chain."""
import numpy as np
AL=3.0; tA=1/6; r0=1/(4*AL**2); tL=lambda r:4*r/(1+r)**2; t0=tL(r0)
CR=(1+r0)/(AL*(1-r0)); DEL=1/(AL*(4*AL**2-1))
M0=np.array([[1,0],[1,1.3+0.9j]])      # fixed frame v->v/(v+1.3+0.9i), brings infinity to 1
def frame(region,t):
    """constant SL(2) frame, graded in the necks so that the determinants stay well conditioned"""
    c=.3+.5j; s=4*t
    if region=='left':  return np.array([[1,0],[s*c,s]])
    if region=='right': return np.array([[1,-1],[s*c,s*(1-c)]])
    return M0
H=1e-40
f1=np.array([[2,0],[1,2*AL]]); f2=np.array([[1,2*AL],[-1,2*AL]]); f3=np.array([[1,-2*AL],[2,0]])
def T(r):  return np.array([[1+r,-(1-r)],[1+r,0*r]])
def TG(r): return np.array([[0*r,4*r],[(1+r)*(r-1),(1+r)**2]])
def Mr(r): return np.array([[1+0*r,-tL(r)],[1+0*r,0*r]])
def left(r):
    return dict(z0=TG(r)@f3, zt=TG(r)@f1, z1=T(r)@f3, zi=T(r)@f1)
def right(r):
    m=Mr(r); L=left(r)
    return dict(z0=m@L['zt'], zt=m@L['z1'], z1=m@L['zi'], zi=m@L['z0'])
def compact(t, sgn=+1):
    a=[CR*t,CR*t*(1-t),CR*(1-t),CR]
    bs=[CR/2,CR*(2*t-1)/2,-CR/2,-CR/2]
    s=DEL*(1-2*t)/(1-2*t0)
    b=[bs[i]+sgn*(-1)**i*s for i in range(4)]
    z=[0*t,t,1+0*t]
    d={}
    for k,i in (('z0',0),('zt',1),('z1',2)):
        d[k]=np.array([[a[i]+z[i]*b[i],z[i]],[b[i],1+0*t]])
    d['zi']=np.array([[-b[3],-1+0*t],[a[3],0*t]])   # 1/f = -a w/(1+b w)  (orientation)
    return d
CH={'left':left,'compact':compact,'right':right}
def jet(fun,t,M0=M0):
    """matrices and t-derivative at real t (complex step), composed with the constant frame M0"""
    A=fun(t+1j*H); out={}
    for k,m in A.items():
        out[k]=(M0@m.real.astype(complex), M0@(m.imag/H).astype(complex))
    return out
def ev(mm,w):
    (A,B),(C,D)=mm[0]; (a,b),(c,d)=mm[1]
    den=C*w+D; f=(A*w+B)/den
    return f,(a*w+b-f*(c*w+d))/den,(A*D-B*C)/den**2      # f, d_t f, f'
def ld0(mm):
    (A,B),(C,D)=mm[0]; (a,b),(c,d)=mm[1]
    return (a*D+A*d-b*C-B*c)/(A*D-B*C)-2*d/D              # d_t log f'(0)
if __name__=='__main__':
    w=np.array([.3,.2j,-.4+.1j])
    def me(m,w): return (m[0,0]*w+m[0,1])/(m[1,0]*w+m[1,1])
    for s in (1,-1):
        for nm,(x,y) in {'left':(left(r0),compact(t0,s)),'right':(right(r0),compact(1-t0,s))}.items():
            e=max(np.abs(me(x[k],w)-me(y[k],w)).max() for k in x); print('b-sign',s,nm,'join mismatch',e,
              {k:round(float(np.abs(me(x[k],w)-me(y[k],w)).max()),5) for k in x})
