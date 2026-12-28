from r3 import *
D=1.5+np.sqrt(102.25);m2=D*(D-3);q=13.
lo,hi=.12,.17
for i in range(20):
    f0=(lo+hi)/2; bs=np.arange(9.6,10.8,.03); cs=[cls(f0,b,q,m2) for b in bs]
    j=[k for k in range(len(bs)-1) if cs[k]=='T' and cs[k+1]!='T']
    if not j: print(f0,'none',''.join(cs)); break
    h,c,r=edge(f0,q,m2,bs[j[0]],bs[j[0]+1])
    if c=='U': lo=f0
    else: hi=f0
R=rad(r); print('%.6f b %.6f r %.5f nu2 %.4f'%(f0,h,R,nu(R,q,m2)[0]),'M(10(R+2R^3)) %.4f'%(10*(R+2*R**3)),c)
