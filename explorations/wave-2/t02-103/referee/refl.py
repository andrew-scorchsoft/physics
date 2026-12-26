from stage3 import *
import stage3
def smallrow(x_B,st,key,K):
    c,sg=st['comps'][key][0];A,own=residue_row(c,K);o=st['off'][key];na=st['na']
    return sg*(x_B[:,:na].dot(np.array(A,dtype=object))+x_B[:,o:o+len(own)].dot(np.array(own,dtype=object)))%P
def nullsp(M):
    A=flint.nmod_mat(M.shape[0],M.shape[1],[int(v)%P for v in M.flatten()],P);X,nu=A.nullspace()
    return [[int(X[i,j]) for i in range(M.shape[1])] for j in range(nu)]
def constrain(st,refl=True,tie=False):
    small=st['head']+st['contact'];B=np.array(st['basis'][small],dtype=object);rows=[]
    for _ in range(12):
        for key in st['keys']:
            la,lt=kin5()
            if refl:
                K,f=split(la,lt,0,rnd.randrange(2));K2=rotkin(K,[1,0,5,4,3,2])
                rv=lambda J:tuple(sorted(5-j for j in J));k2=(tuple(sorted(rv(J) for J in key[0])),rv(key[1]))
                rows.append((smallrow(B,st,key,K)-smallrow(B,st,k2,K2))%P)
            if tie:
                # antiMHV function = MHV function with <> and [] exchanged, same coefficients
                S5=tuple((t)%5 for t in key[1]);
                class X:pass
                x=X();x.st=st;x.B=B;x.na=st['na']
                b0=Bform(x,la,lt,S5,0);b1=Bform(x,lt,la,S5,1);rows.append((b0-b1)%P)
    N=np.array(nullsp(np.array(rows)),dtype=object)
    # new small basis = N combos ; order: those with a-data first
    nh=len(st['head']);heads=N[:,:nh]
    st2=dict(st);NB=(N.dot(B))%P
    # reduce so that a-type vectors are unit
    A=flint.nmod_mat(NB.shape[0],NB.shape[1],[int(v) for v in NB.flatten()],P);R_,rk=A.rref()
    NB=np.array([[int(R_[i,j]) for j in range(NB.shape[1])] for i in range(rk)],dtype=object)
    st2['basis']=NB;hd=[i for i in range(rk) if any(NB[i,:st['na']])]
    st2['head']=hd;st2['contact']=[i for i in range(rk) if i not in hd];return st2
if __name__=="__main__":
    st=reduce(stage1(2,False))
    for r,t in((True,False),(False,True),(True,True)):
        s2=constrain(st,r,t);print('reflection',r,'conj-tie',t,'a-type',len(s2['head']),'5pt contacts',len(s2['contact']),flush=True)
        for D in(1,2,3,4):
            S={1:(0,1,2)}.get(D,(0,1,3));ev=[p for z,p in orbit(D) if z==S];rep(s2,2,f'  drop {D} parity',S,True,ev)
