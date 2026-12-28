from r2 import *
import time
def edge(f0,q,m2,lo,hi,n=46):
    # lo: T, hi: not T
    for i in range(n):
        mid=(lo+hi)/2
        c=cls(f0,mid,q,m2)
        if c=='T': lo=mid
        else: hi=mid; ch=c
    c,r=cls(f0,hi,q,m2,full=True)
    return hi,c,r
def rad(r):
    # throat radius: R where dR/ds smallest before the end, plus field reading
    R,P,a,b,e,f,g=r.y; i=np.argmin(np.abs(P[len(P)//4:]))+len(P)//4
    return R[i]
def find(D,x,flo,fhi,bspan=1.6,it=22):
    m2=D*(D-3);q=D*x
    b0=np.sqrt(m2)
    for i in range(it):
        f0=(flo+fhi)/2
        # locate last T->nonT edge just above sqrt(m2)
        bs=np.arange(b0*1.001,b0+bspan,.05); cs=[cls(f0,b,q,m2) for b in bs]
        j=[k for k in range(len(bs)-1) if cs[k]=='T' and cs[k+1]!='T']
        if not j: flo=f0; continue
        h,c,r=edge(f0,q,m2,bs[j[0]],bs[j[0]+1])
        if c=='U': flo=f0
        else: fhi=f0
    return f0,h,r
if __name__=="__main__":
    import sys
    for D,x,a,b in ((8,1.02,.25,.33),(8,1,.25,.4),(8,1.005,.25,.38),(8,1.01,.25,.36),(8,1.05,.2,.3),(10,1.02,.2,.4)):
        t=time.time(); f0,h,r=find(D,x,a,b)
        n2=nu(rad(r),D*x,D*(D-3))[0]
        print(D,x,'f0 %.6f b0 %.6f r %.5f nu2 %.4f len %.1f'%(f0,h,rad(r),n2,r.t[-1]),'%.0fs'%(time.time()-t),flush=True)
