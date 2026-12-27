from thermo import *; from scipy.interpolate import CubicSpline as CS, PchipInterpolator as PC; import re
H='../cl-heavy/'
Lb=dict(pr_smooth(f) for f in glob.glob(H+'bare_A_n8_a*.pkl')); Lc=dict(pr_smooth(f) for f in glob.glob(H+'bare_C_n8_a*.pkl')); Lb.update({a:p for a,p in Lc.items() if a>7.6}); ab=np.array(sorted(Lb)); pb=CS(ab,[Lb[a] for a in ab]); Gb=lambda a:-pb.integrate(6.75,a)
def rows(fn):
    o=[]
    for l in open(fn):
        m=re.match(r'(\d+) a=([\d.]+) T=([\d.e-]+) rp=([\d.]+)',l)
        if m: o.append((int(m[1]),float(m[2]),float(m[3]),float(m[4])))
    return o
def TdS(T,r): r=np.array(r);T=np.array(T); x=r*r*np.pi; o=np.argsort(x); s=PC(x[o],T[o]); return s.integrate(x[0],x[-1]) if x[0]<x[-1] else -s.integrate(x[-1],x[0])
def at_const_T(name,k0,k1,kstart=None):  # change of G along constant T
    ks=range(k0,k1+1); P=[]
    for k in ks:
        g,U=load('%s_k%d.pkl'%(name,k)); d=g.info(U); P.append((d['a'],pr_hole(g,U),d['T']*np.pi*d['rp']**2))
    P=np.array(P); s=np.r_[0,np.cumsum(np.sqrt(np.diff(P[:,0])**2+0*P[1:,0])+1e-9)]; da=-np.array([CS(s,P[:,1])(s)[0]*0]+[ .5*(P[i,1]+P[i+1,1])*(P[i+1,0]-P[i,0]) for i in range(len(P)-1)]); return P[:,0],np.cumsum(da)+P[:,2]-P[0,2]
if __name__=='__main__':
    W=.0420; B=rows('B1full.log'); al=W/4/np.pi; r0,T0=B[0][3],B[0][2]; be=(T0-al/r0)/r0; print('alpha,beta',al,be,'check T',[(r,T,round(al/r+be*r,5)) for _,_,T,r in B[:9]])
    G=2*np.pi*(al*r0+be*r0**3/3); print('G-Gb at a=6.75 r=%.4f: %.6f'%(r0,G))
    # B1full up to r where A2_k1 begins (rp=.162716,a=6.74994)
    P=[(T,r) for _,_,T,r in B if r<.17]+[(.0406999,.162716)]; P=sorted(P,key=lambda t:t[1]); P=[p for p in P if p[1]<=.162716]; G+=TdS(*zip(*P)); print('G-Gb(6.75) at r=.1627: %.6f'%G)
    a,dg=at_const_T('A2',1,9); G+=dg[-1]; print('a=%.5f G-Gb(a) %.6f'%(a[-1],G-Gb(a[-1])))
    C=rows('C1.log'); g,U=load('A2_k9.pkl'); d=g.info(U); C=[(T,r) for _,_,T,r in C]; G+=TdS([d['T']]+[c[0] for c in C if c[1]<d['rp']-1e-3],[d['rp']]+[c[1] for c in C if c[1]<d['rp']-1e-3]); print('C1 end r=%.4f G-Gb(a) %.6f'%(C[-1][1],G-Gb(a[-1])))
    a,dg=at_const_T('A3',1,16); g0=C[-1]; # A3_k0 = C1_k10
    g,U=load('C1_k10.pkl'); d0=g.info(U); p0=pr_hole(g,U); g,U=load('A3_k1.pkl'); d1=g.info(U); G+=-.5*(p0+pr_hole(g,U))*(d1['a']-d0['a'])+d1['T']*np.pi*(d1['rp']**2-d0['rp']**2)
    GA=G+dg; 
    for x,y in zip(a,GA): print('  T=.01827 a %.5f G-G(6.75) %.6f  G-Gb %.6f'%(x,y,y-Gb(x) if x<=7.76 else np.nan))
    D=rows('D1.log'); GD=GA[6]+TdS([d[2] for d in D],[d[3] for d in D]); print('a=%.5f T->0 r=%.4f G-G(6.75) %.6f G-Gb %.6f'%(D[-1][1],D[-1][3],GD,GD-Gb(D[-1][1])))
    # hairy star
    aon=float(sys.argv[1]); S=[(aon,float(pb(aon)))]+[pr_smooth(H+f) for f in ('r8_k5.pkl','r8b_k5.pkl','r8b_k10.pkl','v8hi_k5.pkl','v8hi_end.pkl')]; S=np.array(S); s=PC(S[:,0],S[:,1]); 
    for x in (7.1,7.2,7.2445): print('star a %.4f G-Gb %.6f   (dG/da difference %.5f)'%(x,-s.integrate(aon,x)+pb.integrate(aon,x),s(x)-pb(x)))
