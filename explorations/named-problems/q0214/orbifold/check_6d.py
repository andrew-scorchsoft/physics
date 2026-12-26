"""6d models on Gamma^{4,4}(D4): count ALL massless states (charged ones too) of the unshifted-type orbifolds by <-1>, <i>, Q8
and test the 6d gravitational anomaly H - V + 29 T = 273."""
from q8 import *; from anomaly import *
s=Setup(0,[[1,0,0,0],[0,1,0,0],[0,0,1,0]]); s.ax.append([0]*4+[0,0,0,1])
def total(sec,a,b,axes): return np.array(s.count(sec,a,b,axes))
def run(i,j):
    S=s.secs(i,j)
    if not all(s.levelmatch(v) for v in S.values()): return None
    fx={'i':[0,3],'j':[1,3],'k':[2,3]}
    m=[total(S['-1'],1,b,[0,1,2,3]) for b in (0,1)]
    mi={x:[total(S[x],2,b,fx[x]) for b in (1,3)] for x in 'ijk'}
    tw={x:sum(total(S[x],1,b,fx[x]) for b in range(4))/4 for x in 'ijk'}
    out={}
    out['Z2']=(sum(m)/2,(5,8)); 
    out['Z4']=((sum(m)+sum(mi['i']))/4+2*tw['i'],(3,4))
    out['Q8']=((sum(m)+sum(sum(mi[x]) for x in 'ijk'))/8+sum(tw.values()),(2,2))
    r={}
    for g,(t,(T,V)) in out.items():
        H=t[0].real/4; v=t[1].real/4; T+=v/2; V+=v/2   # R-ground states split equally between tensors and vectors
        r[g]=(round(T,3),round(V,3),round(H,3),round(H-V+29*T,3))
    return r
if __name__=='__main__':
    ref=None
    for k,i,j in s.lifts():
        G=Group([i,j])
        if ref is None: ref=G; Z=cycles(G.tab)
        al=alpha(s.L,ref,G); o=max((sum(c*al(*x) for x,c in z.items())%1).denominator for z in Z)
        print(k[-4:],'rel.anomaly order',o,'(T,V,H,H-V+29T):',run(i,j),flush=True)
