"""Detector test, matrix-free. A=f^dagger phi built ONLY from free points after the interaction ball has ended, [A,A+]=1.
Clicks at order g^2: <A+A> change = sum_xy cbar_x c_y <V'_x V'_y>, c_x=g_x[A,phi_x] (retarded response), V'=:phi^2:/2 or :phi^3:/6.
eps=<A+A> before interaction (dark counts). Region scaled: fixed packet wavelength/region => N scaling separates shot noise (~N) from coherent (~N^2);
usage det.py dim m2 N seeds nx m kmode kval out   kmode=T: k=kval/T;  kmode=a: k=kval absolute"""
from lancz import *
dim=int(sys.argv[1]); m2=float(sys.argv[2]); N=int(sys.argv[3]); s0,s1=map(int,sys.argv[4].split(":")); nx=int(sys.argv[5]); m=int(sys.argv[6]); km=sys.argv[7]; kv=float(sys.argv[8]); out=sys.argv[9]
def bump(X,T,c,w):
    q=((X-np.array(c)*T)**2).sum(1)/(w*T)**2; return np.where(q<1,np.clip(1-q,0,None)**4,0)
if dim==2: ci,cd,w=(-.13,-.12),(.12,.13),.125
else: ci,cd,w=(-.13,-.07,0,0),(.12,.13,0,0),.125
for s in range(s0,s1):
    r=np.random.default_rng([dim,N,s]); t0=time.time(); X,T=diamond(dim,N,r)
    if dim==2: X=X[np.argsort(X[:,0]+X[:,1])]
    op=Sk(X,dim,m2,1); k0=kv/T if km=="T" else kv; gi=bump(X,T,ci,w); fd=bump(X,T,cd,w)
    for sg in (1,-1):
        f=fd*np.exp(1j*sg*(np.sqrt(k0**2+m2)*X[:,0]-k0*X[:,1])); Df=op.D(f.real)+1j*op.D(f.imag); nn=(f.conj()@(1j*Df)).real
        if nn>0: break
    f/=np.sqrt(nn); Df/=np.sqrt(nn); Wf=Wcol(op.D,f.real,m)-1j*Wcol(op.D,f.imag,m) # W fbar
    eps=(f@Wf).real
    c=-1j*Df.conj()*gi     # sum_y fbar_y i D_yx = -i (D fbar)_x
    # smooth part: response of the ball
    p=abs(c)**2; P=p/p.sum(); xs=r.choice(len(X),nx,p=P); a=[]
    for x in xs:
        e=np.zeros(len(X)); e[x]=1; W=Wcol(op.D,e,m).conj()   # row W_xy = conj(W_yx)
        a.append([(c[x].conj()/P[x]*((W**2)@c)).real/2,(c[x].conj()/P[x]*((W**3)@c)).real/6, p.sum()*W[x].real**2/2,p.sum()*W[x].real**3/6,W[x].real])
    a=np.array(a); rec=dict(dim=dim,m2=m2,N=N,seed=s,T=T,k0=k0,eps=eps,c2=p.sum(),nint=float((gi**2).sum()),vals=a.mean(0).tolist(),se=(a.std(0,ddof=1)/nx**.5).tolist(),sec=time.time()-t0)
    open(out,"a").write(json.dumps(rec)+"\n"); print(dim,m2,N,s,"k %.3g eps %.4f c2 %.4g nint %.4g | clk3 clk4 dia3 dia4 Wxx"%(k0,eps,p.sum(),rec["nint"]),["%.3g(%.0e)"%z for z in zip(rec["vals"],rec["se"])],"%.0fs"%rec["sec"],flush=True)
