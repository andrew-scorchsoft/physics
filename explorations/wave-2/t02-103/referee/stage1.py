"""5-pt data from the s(0,1)=0 residues of my six-scalar amplitudes.
Unknowns: a-data (F_q,G_q) + for every 5pt key (pattern of scalars after the gluon) 90ish contact + double-pole numbers.
Condition: residue = 3pt x 5pt superamplitude, i.e. one function B per (tag set, 5pt momenta, branch)."""
from ref6 import *
import flint
def kin5():
    la=[[R(),R()] for _ in range(5)];lt=[[R(),R()] for _ in range(5)]
    solve2(la,lt,3,4,tot(la,lt,range(3)));return la,lt
def split(la5,lt5,m,branch):
    """5pt leg m -> legs 0,1; legs 2..5 = m+1..m+4. branch 0: [01]=0 ; 1: <01>=0. returns Kin, x*y*<01> or x*y*[01]"""
    A,B=(la5,lt5) if branch==0 else (lt5,la5)
    x,y=R(),R();l1=[R(),R()];l2=[(A[m][c]-x*l1[c])*inv(y)%P for c in range(2)]
    # lam_P = x l1 + y l2 , lt1 = x ltP, lt2 = y ltP
    a=[l1,l2]+[A[(m+t)%5] for t in range(1,5)];b=[[x*B[m][c]%P for c in range(2)],[y*B[m][c]%P for c in range(2)]]+[B[(m+t)%5] for t in range(1,5)]
    K=Kin(a,b) if branch==0 else Kin(b,a)
    f=x*y%P*(K.a[0][1] if branch==0 else K.b[0][1])%P
    return K,f
def residue_row(c,K):
    """coefficients of 1/s(0,1) at s(0,1)=0: a-data part, and own (F-type for i=0, dbl containing pair 0)"""
    k=c.k;na=c.na;A=[0]*na;s=K.S
    for ch in c.ch:
        if not ch.ok:continue
        P2=inv(s(*ch.L))
        for (side,Q,oth,oq,ot,sd) in((ch.L,ch.QL,ch.R,ch.QR,ch.tR,0),(ch.R,ch.QR,ch.L,ch.QL,ch.tL,1)):
            if 0 in side and 1 in side:
                pos=side.index(0);ss,uu=s(side[0],side[1]),s(side[1],side[2])
                if pos==0: assert ss==0;y=-Q[2]*uu
                else: assert uu==0;y=-Q[0]*ss
                so,uo=s(oth[0],oth[1]),s(oth[1],oth[2])
                for q,f in enumerate(fpolys(k,ot)):
                    if f:A[q]=(A[q]+ch.sg*y*pev(pmulQ(oq,f),so,uo)%P*P2)%P
    l=range(6);h0=c.side(0,True)
    s34,s45,s56=s(2,3),s(3,4),s(4,5)
    if h0:
        jp=(s(0,2)+s(0,3)-s(1,2)-s(1,3))*inv(2)%P
        for q,h in enumerate(h0):
            if h:A[q]=(A[q]-(pev(h,s56,s45)+pev(h,s34,s45))*inv(2)+jp*divdiff(h,s56,s34,s45))%P
    m5=evmon(c.M5,[s34,s45,s56,s(0,1,2),s(5,0,1)]);own=[]
    prs=((2,3),(2,4),(3,4))
    for a,b in prs:
        e=(s(1,a)*s(0,b)-s(0,a)*s(1,b))%P;own+=[e*m%P for m in m5]
    for a,b in prs:
        e=K.eps(0,1,a,b);own+=[e*m%P for m in m5]
    for (i,j) in c.dbl:
        if i!=0:continue
        own+=dblrow(K,i,j,k,pole=True)
    return A,own
def dblrow(K,i,j,k,pole):
    s=K.S;a1,a2,b1,b2=i,(i+1)%6,j,(j+1)%6
    rest=[t for t in range(6) if t not in(a1,a2,b1,b2)];r,r_=rest;h2=inv(2)
    pre=inv(s(b1,b2)) if pole else inv(s(a1,a2)*s(b1,b2))
    z=lambda x1,y1:(K.a[x1][r]*K.b[r][y1]-K.a[x1][r_]*K.b[r_][y1])*h2%P
    N1=K.b[a1][a2]*K.a[b1][b2]%P*(z(a1,b1)*z(a2,b2)+z(a1,b2)*z(a2,b1))%P
    z2=lambda x1,y1:(K.b[x1][r]*K.a[r][y1]-K.b[x1][r_]*K.a[r_][y1])*h2%P
    N2=K.a[a1][a2]*K.b[b1][b2]%P*(z2(a1,b1)*z2(a2,b2)+z2(a1,b2)*z2(a2,b1))%P
    cl=[(a1,a2),(b1,b2)]+[(t,) for t in rest];cl.sort(key=lambda c:((c[0]-i)%6))
    ss=s(*(cl[0]+cl[1]));uu=s(*(cl[1]+cl[2]))
    return [N*pre%P*pow(ss,k-q,P)%P*pow(uu,q,P)%P for N in(N1,N2) for q in range(k+1)]
def keyof(c,i):
    """(sorted J1..J3, J4) positions 1..4 after pair (i,i+1); and the sign to go from sorted-leg coefficient to 'pair first' order"""
    J=[];sg=1
    for I in c.I:
        a=[x for x in I if (x-i)%6 in(0,1)];assert len(a)==1
        j=sorted([(x-i)%6-1 for x in I if x not in a]);J.append(tuple(j))
        seq=[a[0]]+[(i+1+t)%6 for t in j];sg*=psign(seq)
    return (tuple(sorted(J[:3])),J[3]),sg
def factor(key,K,branch):
    v=1
    for J in list(key[0])+[key[1]]:
        if branch==0: v=v*K.a[J[0]+1][J[1]+1]%P
        else:
            Jc=[t for t in(1,2,3,4) if t not in J]
            v=v*psign(list(J)+Jc)*K.b[Jc[0]+1][Jc[1]+1]%P
    return v
def allcomps(k):
    out={}
    for S in itertools.combinations(range(6),3):
        if (0 in S)==(1 in S):continue
        for pi in PIS:
            c=Comp(S,pi,k,False)
            if 0 in c.neu:
                key,sg=keyof(c,0);out.setdefault(key,[]).append((c,sg))
    return out
def stage1(k,verbose=True,nq=None,seed=11):
    rnd.seed(seed);comps=allcomps(k);keys=sorted(comps);na=comps[keys[0]][0][0].na
    # universality of the known part
    for key in keys:
        K,f=split(*kin5(),0,0);r=set()
        for c,sg in comps[key]:
            A,own=residue_row(c,K);r.add(tuple(sg*v%P for v in A+own[:0]))
        # locals of F type use same orientation, so only the known part must agree
        assert len(r)==1,(key,len(r))
    off={};o=na;sizes={}
    for key in keys:
        c=comps[key][0][0];n=6*len(c.M5)+sum(2*(k+1) for d in c.dbl if d[0]==0);off[key]=o;sizes[key]=n;o+=n
    n=o;rows=[];nq=nq or (n//24+8)
    for _ in range(nq):
        la,lt=kin5()
        for br in(0,1):
            # branch 0: MHV 5pt, tag set = J4 (2 legs). branch 1: antiMHV: tag set complement of (P+J4) = Jc
            for cls in((0,1),(0,2)):
                forms=[]
                for m in range(5):
                    for key in keys:
                        J4=key[1] if br==0 else tuple(t for t in(1,2,3,4) if t not in key[1])
                        S5=tuple(sorted((m+t)%5 for t in J4))
                        if S5!=cls:continue
                        K,f=split(la,lt,m,br);c,sg=comps[key][0]
                        A,own=residue_row(c,K);w=sg*inv(f*factor(key,K,br))
                        r=np.zeros(n,dtype=np.int64)
                        # label factors <J_A>: orientation relative to 5pt cyclic order is a sign for wrapped pairs
                        wr=1
                        for J in list(key[0])+[key[1]]:
                            JJ=J if br==0 else tuple(t for t in(1,2,3,4) if t not in J)
                        r[:na]=[v*w%P for v in A];r[off[key]:off[key]+sizes[key]]=[v*w%P for v in own]
                        forms.append(r)
                # B itself may carry a sign under rotation of the 5pt labels: none (four labels, even)
                for r in forms[1:]:rows.append((r-forms[0])%P)
    M=np.array(rows);M=np.hstack([M[:,na:],M[:,:na]])
    A=flint.nmod_mat(M.shape[0],M.shape[1],M.flatten().tolist(),P);Rm,rk=A.rref()
    # nullspace basis: free columns
    piv=[];r=0
    for r in range(rk):
        j=next(j for j in range(n) if int(Rm[r,j]));piv.append(j)
    free=[j for j in range(n) if j not in set(piv)]
    B=np.zeros((len(free),n),dtype=object)
    for t,fj in enumerate(free):
        B[t,fj]=1
        for r,pj in enumerate(piv):B[t,pj]=(-int(Rm[r,fj]))%P
    B=np.hstack([B[:,n-na:],B[:,:n-na]])
    if verbose:print('5pt k',k,'unknown',n,'rank',rk,'solutions',len(free),'free a-data columns',[j-(n-na) for j in free if j>=n-na],flush=True)
    return dict(k=k,na=na,keys=keys,off=off,sizes=sizes,basis=B,comps=comps)
if __name__=="__main__":
    for k in(0,1,2):stage1(k)
