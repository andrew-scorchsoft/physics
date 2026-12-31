# sector by sector: coefficient of one fermion species; all c=1, p_n*c products free -> nullspaces -> invariants
from susy import *
import susy
def sector(sp,kap,sg=(1,1,1),k=2,N=1,n1=40):
    rows=[];base=(1,)*6; cols=None
    for _ in range(n1):
        B=setup(k,N); xi=rng.normal(size=(2,4))+1j*rng.normal(size=(2,4)); f0=rf(k,N)
        f={q:(v if q==sp else 0*v) for q,v in f0.items()}; r=[];lab=[]
        for n in range(4):
            d=bosvar(n,xi,f,B); g=lambda h:V({q:B[q]+h*d[q] for q in B},kap)
            r.append((8*(g(1)-g(-1))-(g(2)-g(-2)))/12); lab.append(f'p{n+1}')
        for n in range(4,11):
            v=fervar(n,xi,B,kap,k,N)
            for ci,cn in enumerate(('cll','ctt','ca','cm','c1','c2')):
                c=[0]*6;c[ci]=1; r.append(Y(B,v,f,c,*sg)-Y(B,f,v,c,*sg)); lab.append(f'{cn}*p{n+1}')
        rows.append(r)
    M=np.array(rows); sc=np.linalg.norm(M,axis=0); keep=sc>1e-9*sc.max()
    M=M[:,keep]/sc[keep]; lab=[l for l,q in zip(lab,keep) if q]
    u,s_,v=np.linalg.svd(M); nul=[v[i].conj()/sc[keep] for i in range(len(lab)) if s_[i]<1e-10*s_[0]]
    return lab,s_,nul
if __name__=='__main__':
  for kap in (1,-1):
    for sp in ('la','th','mu','mb'):
        lab,s_,nul=sector(sp,kap); print('kappa',kap,sp,'null dim',len(nul),'sv tail',s_[-3:]/s_[0])
        for v in nul: v=v/v[np.argmax(abs(v))]; print('   ',{l:complex(np.round(x,5)) for l,x in zip(lab,v)})
