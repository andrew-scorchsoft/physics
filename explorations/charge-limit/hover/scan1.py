from toy import *
# star branch near turning points: need the lowest root; track A0 continuously
De=8.;q=8.*float(sys.argv[1]); A0=None
def ext(Q): 
    r2=(-1+np.sqrt(1+12*Q*Q))/6; r=np.sqrt(r2); return r*(1+2*r2)
for p0 in np.r_[np.arange(.3,.8,.02)]:
    w0=1.0666 if A0 is None else A0+dA; best=None
    for ww in (.002,.005,.012,.03):
        gr=np.linspace(w0-ww,w0+ww,9); c=[cls(shoot(p0,g,De,q),De) for g in gr]; k=[i for i in range(8) if c[i]!=-1 and c[i+1]==-1]
        if k: j=min(k,key=lambda i:abs(gr[i]-w0)); best=find(p0,De,q,gr[j],gr[j+1]); break
    if best is None: print('lost',p0); break
    dA=0 if A0 is None else best-A0; A0=best; d=data(p0,A0,De,q); N=d['lapse0']
    print('phi0 %.3f mu %.6f phi_c %.5f N_c %.4e W_c %.3e M %.6f Q %.6f Mext(Q) %.6f fmin %.3f'%(p0,d['mu'],A0,N,N*(1-A0**2),d['M'],d['Q'],ext(d['Q']),d['fmin']),flush=True)
