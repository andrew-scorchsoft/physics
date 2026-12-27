import re,sys,numpy as np
for f in sys.argv[1:]:
    L=[l for l in open(f) if re.match(r'\s*\d+ a ',l)]; a=np.array([float(l.split()[2]) for l in L]); p=np.array([float(l.split()[4]) for l in L]); K=np.array([float(l.split('Kmax')[1].split()[0]) for l in L]); ta=[float(l.split(' ta ')[1].split()[0]) for l in L]
    k=np.unique(p,return_index=True)[1]; a,p,K=a[k],p[k],K[k]
    print(f,'last a %.6f phi %.5f K %.5g'%(a[-1],p[-1],K[-1]))
    for deg in (2,3):
      for m in (6,10,14):
        if len(p)>m:
            c=np.polyfit(p[-m:]-p[-1],a[-m:],deg); r=[x.real for x in np.roots(np.polyder(c)) if abs(x.imag)<1e-9 and x.real>-.02]; r=min(r) if r else np.nan; print('  deg',deg,'last',m,'fold phi %.4f a %.5f'%(p[-1]+r,np.polyval(c,r)))
    m=8; c=np.polyfit(1/K[-m:],a[-m:],2); print('  1/K->0 quad extrap a %.5f'%c[-1], 'lin', np.polyfit(1/K[-4:],a[-4:],1)[-1])
