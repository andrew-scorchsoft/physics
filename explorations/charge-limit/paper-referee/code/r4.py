from r3 import *
D=1.5+np.sqrt(102.25)
for qp,a,b in ((.58,.2,.5),(.60,.2,.4),(.65,.15,.3)):
    x=20*qp/D; f0,h,r=find(D,x,a,b); R=rad(r); print(qp,'f0 %.5f r %.5f M %.4f'%(f0,R,10*(R+2*R**3)),flush=True)
m2=D*(D-3)
def track(qp,fs):
    q=20*qp; out=[]
    for f0 in fs:
        bs=np.arange(np.sqrt(m2)*1.0005,np.sqrt(m2)+3.5,.08); cs=''.join(cls(f0,b,q,m2) for b in bs)
        j=[k for k in range(len(bs)-1) if cs[k]=='T' and cs[k+1]!='T']; res=[]
        for k in j:
            h,c,r=edge(f0,q,m2,bs[k],bs[k+1],44); res.append('%s r=%.4f b=%.3f'%(c,rad(r),h))
        print(qp,'%.3f'%f0,res,cs,flush=True)
if 1:
    for qp in (.5565,.5572,.5578,.5585): track(qp,(.42,.46,.50,.54,.58,.62,.66))
