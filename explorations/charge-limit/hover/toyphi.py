# spherical model: horizonless hairy branch. phi_c = A_t/N at the centre in static gauge, W_c = N(1-phi_c^2) with N normalised at infinity
from toy import *
De=float(sys.argv[1]); q=De*float(sys.argv[2]); m=np.sqrt(De*(De-3))
prev=None
for p0 in np.r_[.05,.1,.15,.2,.25,.3,.35,.4,.45,.5,.55,.6,.65,.7,.8,.9,1.,1.2,1.5,2.,2.5,3.]:
    gr=np.linspace(.3,1.8,70)*max(m,1)/q; c=[cls(shoot(p0,g,De,q),De) for g in gr]; k=[i for i in range(len(c)-1) if c[i]!=-1 and c[i+1]==-1]
    if not k: print(p0,'none'); continue
    A0=find(p0,De,q,gr[k[0]],gr[k[0]+1]); d=data(p0,A0,De,q); N=d['lapse0']
    print('phi0 %.2f mu %.5f phi_c %.5f N_c %.4e W_c %.4e M %.5f Q %.5f'%(p0,d['mu'],A0,N,N*(1-A0**2),d['M'],d['Q']),flush=True)
