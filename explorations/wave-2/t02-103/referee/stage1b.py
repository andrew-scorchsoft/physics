from stage1 import *
def rank(M):
    M=np.array(M,dtype=np.int64)%P
    return flint.nmod_mat(M.shape[0],M.shape[1],M.flatten().tolist(),P).rank()
def reduce(st,seed=3):
    """drop directions that vanish identically; return independent basis: first those carrying a-data, then pure contact"""
    rnd.seed(seed);B=st['basis'];na=st['na'];ev=[]
    N=len(B);npt=(N//4)+6
    for _ in range(npt):
        la,lt=kin5()
        for key in st['keys']:
            K,f=split(la,lt,0,rnd.randrange(2));c,sg=st['comps'][key][0]
            A,own=residue_row(c,K)
            v=[sum(int(b[t])*A[t] for t in range(na))+sum(int(b[st['off'][key]+t])*own[t] for t in range(len(own))) for b in B]
            ev.append([x%P for x in v])
    E=np.array(ev,dtype=object) # points x N
    A=flint.nmod_mat(E.shape[0],N,[int(x) for x in E.flatten()],P)
    con=[t for t in range(N) if not any(int(B[t][q]) for q in range(na))]
    hd=[t for t in range(N) if t not in con]
    order=con+hd;AA=flint.nmod_mat(E.shape[0],N,[int(x) for x in E[:,order].flatten()],P);Rm,rk=AA.rref()
    piv=[next(j for j in range(N) if int(Rm[r,j])) for r in range(rk)]
    keep=[order[j] for j in piv]
    st['contact']=[t for t in keep if t in con];st['head']=[t for t in keep if t in hd]
    print('k',st['k'],'effective: a-type',len(st['head']),'5pt contacts',len(st['contact']),flush=True)
    return st
if __name__=="__main__":
    for k in(0,1,2):
        st=reduce(stage1(k,False))
        # inspect double-pole numbers of head solutions
        for t in st['head']:
            b=st['basis'][t];print('  a:',[rat(int(x)) if 0 else int(x) for x in b[:st['na']]])
            for key in st['keys']:
                c=st['comps'][key][0][0];n=sum(2*(k+1) for d in c.dbl if d[0]==0)
                if n:
                    o=st['off'][key]+6*len(c.M5);vals=[int(x) for x in b[o:o+n]];print('    ',key,[v if v<P//2 else v-P for v in vals])
