from r3 import *
D=1.5+np.sqrt(102.25);m2=D*(D-3);q=13.
for f0 in np.arange(.12,.27,.015):
    bs=np.arange(np.sqrt(m2)*1.0003,np.sqrt(m2)+2,.03); cs=''.join(cls(f0,b,q,m2) for b in bs)
    j=[k for k in range(len(bs)-1) if cs[k]=='T' and cs[k+1]!='T'][:1]
    for k in j:
        h,c,r=edge(f0,q,m2,bs[k],bs[k+1]); print('%.3f'%f0,c,'%.4f %.4f nu2 %.4f'%(h,rad(r),nu(rad(r),q,m2)[0]),cs[:30],flush=True)
f,h,r=find(D,q/D,.17,.21,bspan=1.); print(f,h,rad(r),10*(rad(r)+2*rad(r)**3))
