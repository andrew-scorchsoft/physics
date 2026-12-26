# (B) N mass shells, energy E[V]=sum dm e(v) - sum G m dm/r + Pext V_N with explicit piecewise EOS. Equilibrium by Newton; sign of
# Hessian eigenvalue; finite-amplitude energy test. Jumps are smeared to a soft layer of fractional pressure width 'sm'.
from fem import *
class EOS:
    def __init__(s,J,dh,cb,sm,Psurf0,hend):
        # knots from centre outward in rho; integrate P downward then add const so P(hend)=Psurf0
        segs=[];h=0.
        for k in range(len(dh)):
            if k and J[k]>0: segs.append([h,h+J[k],None]);h+=J[k]
            segs.append([h,h+dh[k],cb[k]]);h+=dh[k]
        # first P with c2 for smooth parts
        P=0.;rows=[]
        for a,b,c in segs[::-1]:
            ra,rb=np.exp(-a),np.exp(-b); rows.append([a,b,c,P]); P+= (c*(ra-rb) if c is not None else 0)
        s.P0=P; s.rows=rows
    def build(s,hend,Psurf,sm):
        # P at hend from raw
        def raw(h):
            for a,b,c,P in s.rows:
                if a<=h<=b: return P+(c*(np.exp(-h)-np.exp(-b)) if c is not None else 0)
        s.C=Psurf-raw(hend)
        # smear: soft layer gets c2=sm*P/(drho); shift pressures above
        out=[];shift=0
        for a,b,c,P in s.rows:
            ra,rb=np.exp(-a),np.exp(-b)
            if c is None:
                PP=P+s.C; dP=sm*max(PP,1e-3*(ra)); out.append((a,b,dP/(ra-rb),P+s.C+shift)); shift+=dP
            else: out.append((a,b,c,P+s.C+shift))
        s.t=out[::-1] # inner to outer
        s.vb=np.array([np.exp(o[1]) for o in s.t]); s.va=np.array([np.exp(o[0]) for o in s.t]); s.c=np.array([o[2] for o in s.t]);s.Pb=np.array([o[3] for o in s.t])
        # energy const per segment: de=-P dv
        s.e0=np.zeros(len(s.t)); e=0.
        for i in range(len(s.t)):
            s.e0[i]=e; e-=s._int(i,s.va[i],s.vb[i])
        return s
    def _int(s,i,v1,v2): # int P dv with P=Pb+c(1/v-1/vb)
        return (s.Pb[i]-s.c[i]/s.vb[i])*(v2-v1)+s.c[i]*np.log(v2/v1)
    def e(s,v):
        i=np.clip(np.searchsorted(s.vb,v),0,len(s.vb)-1);return s.e0[i]-s._int(i,s.va[i],v)
    def P(s,v):
        i=np.clip(np.searchsorted(s.vb,v),0,len(s.vb)-1);return s.Pb[i]+s.c[i]*(1/v-1/s.vb[i])
    def K(s,v): # -dP/dv
        i=np.clip(np.searchsorted(s.vb,v),0,len(s.vb)-1);return s.c[i]/v**2
G3=(FP/3)**(1/3)
def test(J,dh,cb,hend,N=800,sm=.01,Psurf=None,finite=True):
    Psurf=np.exp(-hend) if Psurf is None else Psurf
    eos=EOS(J,dh,cb,sm,0,hend).build(hend,Psurf,sm)
    # starting background of the smeared EOS (as layers)
    dh2=[o[1]-o[0] for o in eos.t];c2=[o[2] for o in eos.t]
    L,R,M=background([0]*len(dh2),dh2,c2,hend,N)
    ms,hs,rs=[],[],[]
    for l in L:
        h=l['h0']+(l['h1']-l['h0'])*np.linspace(0,1,6001)**(2 if l['first'] else 1);Y=l['sol'](h);ms.append(np.exp(Y[1]));rs.append(np.exp(Y[0]));hs.append(h)
    ms,hs,rs=map(np.concatenate,(ms,hs,rs));ms,ix=np.unique(ms,return_index=True);hs=hs[ix];rs=rs[ix]
    s=np.concatenate([[0],np.cumsum(np.diff(ms**(1/3))/M**(1/3)+.4*np.diff(hs)/hs[-1])])
    m=np.interp(np.linspace(0,s[-1],N+1)[1:],s,ms);r=np.interp(m,ms,rs);V=FP/3*r**3
    dm=np.diff(np.r_[0,m]); gm=G3*np.r_[ [m[0]*dm[1]/2+.6*m[0]*m[0]], m[1:-1]*(dm[1:-1]+dm[2:])/2,[m[-1]*dm[-1]/2]]
    def E(V):
        v=np.diff(np.r_[0,V])/dm
        if (v<=0).any():return np.inf
        return (dm*eos.e(v)).sum()-(gm*V**(-1/3)).sum()+Psurf*V[-1]
    def grad(V):
        v=np.diff(np.r_[0,V])/dm;P=eos.P(v); return -P+np.r_[P[1:],Psurf]+gm/3*V**(-4/3)
    def hess(V):
        v=np.diff(np.r_[0,V])/dm;k=eos.K(v)/dm; d=k+np.r_[k[1:],0]-gm*4/9*V**(-7/3);return d,-k[1:]
    def tri(d,o,b):
        from scipy.linalg import solve_banded
        return solve_banded((1,1),np.array([np.r_[0,o],d,np.r_[o,0]]),b)
    for it in range(200):
        g=grad(V);d,o=hess(V);st=-tri(d,o,g);a=1.;n0=np.abs(g*V).sum()
        while a>1e-6:
            W=V+a*st
            if (np.diff(np.r_[0,W])>0).all() and np.abs(grad(W)*W).sum()<n0*(1-1e-4*a):break
            a/=2
        if a<=1e-6:break
        V=W
    res=np.abs(grad(V)*V).sum()/(M*M/R)
    d,o=hess(V);sc=np.sqrt(dm+np.r_[dm[1:],dm[-1]])*0+ (FP/V**(-2/3)/G3**2)*0+1
    w=np.r_[(dm[:-1]+dm[1:])/2,dm[-1]/2]/( (3*V/FP)**(4/3)*16*np.pi**2) # kinetic mass
    q=1/np.sqrt(w);lam,vec=eigh_tridiagonal(d*q*q,o*q[1:]*q[:-1],select='i',select_range=(0,1))
    Rn=(3*V[-1]/FP)**(1/3);un=m[-1]/Rn;eta=vec[:,0]*q;eta=eta/np.max(np.abs(eta/V))
    fa=None
    if finite:
        E0=E(V);sca=M*M/R;fa=[max if False else '%.1e/%.1e'%((E(V+x*eta*V[-1]*0+x*eta)-E0)/sca/x/x,.5*(eta*(d*eta)).sum()/sca+ (eta[1:]*eta[:-1]*o).sum()/sca) for x in(3e-3,-3e-3)]
    return dict(layers=(dh2,c2),u=un,w2=lam[0]*Rn**3/m[-1],res=res,finite=fa)
if __name__=='__main__':
    print('isothermal')
    for h in (2.6,2.63,2.64,2.645,2.65,2.7):
        for N in (400,1600): print(h,N,test([0],[9.],[1.],h,N))
    print('jump cases; compare FEM(A) and shells(B) with smear')
    J=[0,.3];dh=[.8,9.];cb=[1,1]
    h=crit(J,dh,cb,1.2,4.,400);print('A crit',h)
    for dhh in(-.03,.03):
        print(dhh,'A',spectrum(J,dh,cb,h[0]+dhh,800,vec=True))
        for sm,N in((.1,1600),(.03,1600),(.01,1600),(.01,3200)): print('  B',sm,N,test(J,dh,cb,h[0]+dhh,N,sm))
