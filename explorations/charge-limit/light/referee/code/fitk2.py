from inv import *
kp=np.loadtxt(BASE+'/state/kretpub.dat')
F=(None,0.99,0.98,0.97,0.96,0.9562)
S=[]
for f in F:
    fn='mw_a8.5' if f is None else f'C8.5_q{f}'
    u,q,a,sp=load(fn);g=mk(*sp);d,x,y=invs(g,u,q,a);n=len(x);I=g.int
    M=np.zeros((7,n),LD);Ji=np.ascontiguousarray(g._J[:,:,I]);L2.metric(n,P(g.xg[I].copy()),P(g.yg[I].copy()),P(Ji),P(M));M=M.astype(float)
    S.append(dict(d=d,x=x,y=y,M=M,q=q,pub=np.interp(q/2,kp[:,0],kp[:,1])))
def Kp(s,lam,eps,pot=1.,c=1.):
    d,M=s['d'],s['M'];on=s['x']<1e-2 # near axis: Ric diag; EM: t,y:-E2 ; perp:+E2
    T=M[0];A=M[5];f2=M[6]**2;e=d['E2']*eps
    # gradient^2 of Phi from trace: R=-12+4|D|^2+8m^2f2 , |D|^2=dF^2-q^2A^2f2/T
    qa=s['q']**2*A*A*f2/T;D2=(d['Rs']+12+16*f2)/4;dF2=D2+qa
    p=-4*f2*pot
    rt=-3-e-4*lam*qa+lam*p;rp=-3+e+lam*p;ry=-3-e+4*lam*dF2+lam*p;rx=rp
    R2=rt**2+2*rp**2+ry**2;R=rt+2*rp+ry
    k=c*d['C2']+2*R2-R*R/3;return k[on].max()
pub=[s['pub'] for s in S];np.set_printoptions(precision=1,suppress=True,linewidth=150);print('pub',np.array(pub))
for l,e,p,c in((1,1,1,1),(.25,1,1,1),(.5,1,1,1),(.5,1,2,1),(.25,1,4,1),(1,1,1,0),(1,0,1,1),(1,1,0,1),(1,1,-1,1),(1,1,.5,1),(1,1,.25,1),(0,1,1,1),(1,4,1,1),(.75,1,1,1),(1/np.sqrt(2),1,1,1)):
    print((round(l,3),e,p,c),np.array([Kp(s,l,e,p,c) for s in S]))
from scipy.optimize import least_squares
r=least_squares(lambda v:np.array([Kp(s,v[0],v[1],v[2],v[3]) for s in S])/pub-1,[.7,1,1,1]);np.set_printoptions(precision=4);print(r.x,r.fun)
