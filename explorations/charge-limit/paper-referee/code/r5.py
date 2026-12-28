from r3 import *
D=1.5+np.sqrt(102.25); m2=D*(D-3)
def track(qp,fs,b0=None):
    q=20*qp
    for f0 in fs:
        bs=np.arange(12.4,30,.12); cs=''.join(cls(f0,b,q,m2) for b in bs)
        j=[k for k in range(len(bs)-1) if cs[k]=='T' and cs[k+1]!='T'][:1]; res=[]
        for k in j:
            h,c,r=edge(f0,q,m2,bs[k],bs[k+1],44); res.append('%s r=%.4f b=%.3f'%(c,rad(r),h))
        print(qp,'%.3f'%f0,res,flush=True)
for qp in (.5566,.5574,.5578,.5586): track(qp,np.arange(.48,.78,.03))
