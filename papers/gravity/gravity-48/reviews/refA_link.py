"""Independent check C: ties the bimetric example to the assumptions of
arXiv:2311.00022.  (1) its on-shell massive-massive-graviton vertex is the paper's
2g1=g2=2g3 one, and its massive cubic vertex vanishes (all a_i=0);
(2) full amplitude minus the paper-style graviton exchange (any normalisation) is
outside the notebook's contact span but inside the correct one."""
import numpy as np, refA_bigravity as bg, refA_rank as rk
rng=np.random.default_rng(5); C=bg.C; eta=bg.eta.astype(float)
T=bg.Theory(0.,1.); m=float(np.sqrt(T.m2)); d=lambda a,b:np.einsum('...i,ij,...j->...',a,eta,b)
rc=lambda *s:rng.normal(size=s)+1j*rng.normal(size=s)
def nulltrans(p,n):   # null vectors orthogonal to p (complex), p^2=-m^2
    out=[]
    for _ in range(n):
        a,b=rc(4),rc(4); a=a-p*d(a,p)/d(p,p); b=b-p*d(b,p)/d(p,p)
        r=np.roots([d(b,b),2*d(a,b),d(a,a)]); out.append(a+r[0]*b)
    return np.array(out)
def cubic(ps,es,kinds):
    n=len(es[0]); low=np.array([-1,1,1,1]); mom=np.zeros((16,4),C)
    for S in range(1,7): mom[S]=sum(ps[k]*low for k in range(3) if S>>k&1)
    F={'G':np.zeros((16,n,4,4),C),'H':np.zeros((16,n,4,4),C)}
    for k in range(3): q=es[k]*low; F[kinds[k]][1<<k]=q[:,:,None]*q[:,None,:]
    return T.L(F['G'],F['H'],mom)[7].astype(complex)
n=40
p1=np.array([m,0,0,0],complex); q=.8*np.array([0,1,1j,0]); p2=-p1-q
e1,e2=nulltrans(p1,n),nulltrans(p2,n); e3=np.array([[1,0,0,(-1)**k] for k in range(n)],complex)+rc(n,1)*q
v=cubic([p1,p2,q],[e1,e2,e3],'HHG')
A12,A23,A31=d(e1,p2),d(e2,q),d(e3,p1); B12,B13,B23=d(e1,e2),d(e1,e3),d(e2,e3)
G=np.array([A31**2*B12**2,A31*B12*(A12*B23+A23*B13),(A23*B13+A12*B23)**2,-A12*A23*A31**2*B12,(A12*A23*A31)**2]).T
c,res,_,_=np.linalg.lstsq(G,v,rcond=None)
print('g1..g5 (common factor removed):',np.round((c/c[0]).real,9),' fit error',f'{np.linalg.norm(G@c-v)/np.linalg.norm(v):.1e}')
# three massive legs, equal masses, complex momenta
w=np.array([-m/2,0,0,1j*m*np.sqrt(3)/2]); p2=w; p3=-p1-p2
es=[nulltrans(p,n) for p in (p1,p2,p3)]
print('|massive cubic vertex| max:',f'{abs(cubic([p1,p2,p3],es,"HHH")).max():.1e}','; same with beta_3=0:',end=' ')
T0=T; T=bg.Theory(0.,0.); s_=float(np.sqrt(T.m2))/m
print(f'{abs(cubic([p1*s_,p2*s_,p3*s_],es,"HHH")).max():.1e}'); T=T0
# (2)
for s,t in ((9.3,-1.7),(31.,-.6)):
    A=bg.amplitude(T,s,t).astype(complex)
    P,V=rk.kin(s,t); N=1000; z=rc(4,N); z/=abs(z)**.5
    e=[np.array([rk.nullvec(V[i],y) for y in z[i]]) for i in range(4)]
    E,p=P[0][0],P[0][3]; th=np.arccos(1+t/(2*p*p)); cf=[]
    for i,a in enumerate([0,np.pi,th,th-np.pi]):
        pol=np.array(bg.pol(E,p,a,1.)).astype(complex)
        cf.append(np.einsum('kab,ac,bd,nc,nd->nk',pol.conj(),eta,eta,e[i],e[i]))
    full=np.einsum('abcd,na,nb,nc,nd->n',A,*cf)
    Pi=[P[0],P[1],-P[2],-P[3]]
    def cur(i,j): return d(e[i],e[j])[:,None]*(Pi[i]-Pi[j])/2+d(e[i],Pi[j])[:,None]*e[j]-d(e[j],Pi[i])[:,None]*e[i]
    ex=0
    for i,j,k,l in ((0,1,2,3),(0,2,1,3),(0,3,1,2)):
        a,b=cur(i,j),cur(k,l); Q=Pi[i]+Pi[j]; ex=ex+(d(a,b)**2-d(a,a)*d(b,b)/2)/d(Q,Q)
    x={sg:rk.onb(rk.structures(rk.values(P,e,sg))) for sg in (-1,1)}
    out=lambda y,Q:y-(y@Q.conj().T)@Q
    for sg,nm in ((-1,'correct p4'),(1,'notebook p4')):
        a,b=out(full,x[sg]),out(ex,x[sg]); 
        c=-(b.conj()@a)/(b.conj()@b) if sg>0 else 0
        print(f's={s} t={t} {nm}: rank {len(x[sg])}; amplitude - c*exchange outside span, smallest over c: {np.linalg.norm(a+c*b)/np.linalg.norm(full):.1e}')
