"""Independent six-scalar check for 12 supercharges (labels A=1..3 kept, 4 is a tag).
Kinematics: random spinors modulo a prime.  s_ij = <ij>[ij].  No code shared with the author."""
import numpy as np, itertools, sys, random
P=4194301  # the small prime used by the saved solutions
def isprime(n):
    d=n-1;r=0
    while d%2==0:d//=2;r+=1
    for a in (2,3,5,7,11,13,17):
        x=pow(a,d,n)
        if x in(1,n-1):continue
        for _ in range(r-1):
            x=x*x%n
            if x==n-1:break
        else:return False
    return True
assert isprime(P)
inv=lambda x,p=None:pow(int(x)%P,P-2,P)
rnd=random.Random(5)
def R():return rnd.randrange(1,P)
class Kin:
    def __init__(k,la,lt):
        k.la=la;k.lt=lt;n=len(la)
        k.a=[[(la[i][0]*la[j][1]-la[i][1]*la[j][0])%P for j in range(n)] for i in range(n)]
        k.b=[[(lt[i][0]*lt[j][1]-lt[i][1]*lt[j][0])%P for j in range(n)] for i in range(n)]
        k.s=[[k.a[i][j]*k.b[i][j]%P for j in range(n)] for i in range(n)]
    def S(k,*I):
        return sum(k.s[i][j] for i,j in itertools.combinations(I,2))%P
    def eps(k,i,j,l,m): # tr5-like: [ij]<jl>[lm]<mi> - conj
        a,b=k.a,k.b
        return (b[i][j]*a[j][l]%P*b[l][m]%P*a[m][i]-a[i][j]*b[j][l]%P*a[l][m]%P*b[m][i])%P
def solve2(la,lt,i,j,rhs):
    # find lt[i],lt[j] with la_i lt_i+la_j lt_j = -rhs (2x2)
    d=inv(la[i][0]*la[j][1]-la[i][1]*la[j][0])
    for c in range(2):
        r0=-rhs[0][c];r1=-rhs[1][c]
        x=(r0*la[j][1]-r1*la[j][0])*d%P; y=(la[i][0]*r1-la[i][1]*r0)*d%P
        lt[i][c]=x;lt[j][c]=y
def tot(la,lt,I,sg=1):
    return [[sg*sum(la[i][a]*lt[i][c] for i in I)%P for c in range(2)] for a in range(2)]
def genkin():
    la=[[R(),R()] for _ in range(6)];lt=[[R(),R()] for _ in range(6)]
    solve2(la,lt,4,5,tot(la,lt,range(4)));return Kin(la,lt)
def polekin(ch): # ch = 3 consecutive legs with P^2=0; leg index 6 = P (P = -(sum L)), P outgoing from L
    L=list(ch);Rr=[i for i in range(6) if i not in L]
    la=[[R(),R()] for _ in range(7)];lt=[[R(),R()] for _ in range(7)]
    solve2(la,lt,L[0],L[1],tot(la,lt,[L[2],6]))
    r=tot(la,lt,[Rr[0]]);q=tot(la,lt,[6]);rhs=[[(r[a][c]-q[a][c])%P for c in range(2)] for a in range(2)]
    solve2(la,lt,Rr[1],Rr[2],rhs);return Kin(la,lt)
def psign(seq):
    s=1
    for i in range(len(seq)):
        for j in range(i):
            if seq[j]>seq[i]:s=-s
    return s
def omega(k,I,L,Rr): # 3-form coefficient
    l=[i for i in L if i in I];r=[i for i in Rr if i in I]
    if len(l)==1 and len(r)==2: return -psign(l+r)*k.a[l[0]][6]*k.a[r[0]][r[1]]%P
    if len(l)==2 and len(r)==1: return psign(l+r)*k.a[r[0]][6]*k.a[l[0]][l[1]]%P
    return 0
# ---- symbolic pieces: 4pt scalar function Q(s,u) by label graph
def Qtype(edges): # edges on 0..3 (cyclic order of the 4pt amplitude) -> coeff (s^2,su,u^2) up to sign
    c={}
    for e in edges:
        e=tuple(sorted(e));c[e]=c.get(e,0)+1
    g=lambda *x:all(c.get(y,0)>0 for y in x)
    if len(c)==2:
        if g((0,1)):return (1,0,0)
        if g((0,3)):return (0,0,1)
        return (1,2,1)
    if not g((0,2)):return (0,1,0)      # s u
    if not g((1,2)):return (1,1,0)      # s t ~ s(s+u): edges 01,23,02,13
    return (0,1,1)                      # u t
def states(S,pi):
    """S: legs carrying label 4 (tuple of 3). pi: pairing: S[i] has labels {i+1,4}, Sc[t] lacks label.
    returns I_A sets for A=1,2,3 and I_4=S"""
    Sc=[i for i in range(6) if i not in S]
    I=[tuple(sorted([S[A]]+[Sc[t] for t in range(3) if t!=pi[A]])) for A in range(3)]
    return I+[tuple(S)]
def ym(c,s,u): # -Q/(su), written so that cancelled poles are harmless
    r=c[1]
    if c[0]:assert u;r+=c[0]*s*inv(u)
    if c[2]:assert s;r+=c[2]*u*inv(s)
    return -r%P
def ev2(c,s,u): return (c[0]*s*s+c[1]*s*u+c[2]*u*u)%P
class Chan:
    """three-particle channel for component I; Q-polys and sign"""
    def __init__(x,I,start):
        x.L=[(start+i)%6 for i in range(3)];x.R=[(start+3+i)%6 for i in range(3)]
        x.ok=all(sum(i in x.L for i in J) in(1,2) for J in I)
        if not x.ok:return
        # L cyclic order: L0 L1 L2 P ; R: R0 R1 R2 P
        def pairs(side):
            out=[]
            for J in I:
                e=[side.index(i) for i in J if i in side]
                if len(e)==1:e.append(3)
                out.append(tuple(e))
            return out
        eL,eR=pairs(x.L),pairs(x.R);x.QL,x.QR=Qtype(eL),Qtype(eR)
        # tag: legs with label 4: adjacent (which orientation) or alternate
        def tag(e):
            e=tuple(sorted(e)); return {(0,1):'F',(2,3):'F',(1,2):'Fr',(0,3):'Fr',(0,2):'G',(1,3):'G'}[e]
        x.tL,x.tR=tag(eL[3]),tag(eR[3]);x.sg=None
        for _ in range(3):
            k=polekin(x.L);v=1
            for J in I:v=v*omega(k,J,x.L,x.R)%P
            KL=k.b[x.L[0]][x.L[1]]*inv(k.a[x.L[2]][6]);KR=k.b[x.R[0]][x.R[1]]*inv(k.a[x.R[2]][6])
            v=v*pow(KL*KR%P,2,P)%P
            sL,uL=k.S(x.L[0],x.L[1]),k.S(x.L[1],x.L[2]);sR,uR=k.S(x.R[0],x.R[1]),k.S(x.R[1],x.R[2])
            w=ev2(x.QL,sL,uL)*ev2(x.QR,sR,uR)%P
            g=1 if v==w else -1 if (v+w)%P==0 else None
            assert g is not None and x.sg in(None,g);x.sg=g
def fpolys(k,tagv):
    """list over unknown index -> coeff poly {(i,j):c} in s^i u^j. unknown: F_0..F_k (F=sum F_q s^(k-q)u^q), G_0..floor(k/2)"""
    n=k+1;m=k//2+1;out=[dict() for _ in range(n+m)]
    if tagv=='F':
        for q in range(n):out[q]={(k-q,q):1}
    elif tagv=='Fr':
        for q in range(n):out[q]={(q,k-q):1}
    else:
        for q in range(m):out[n+q]={(k-q,q):1,(q,k-q):1}
    return out
def pmulQ(Q,f):
    r={}
    for (i,j),c in f.items():
        for t,(a,b) in zip(Q,((2,0),(1,1),(0,2))):
            if t:r[(i+a,j+b)]=r.get((i+a,j+b),0)+c*t
    return r
def pev(p,s,u):
    return sum(c*pow(s,i,P)*pow(u,j,P) for (i,j),c in p.items())%P
def divdiff(p,x,y,z): # p(x,z)-p(y,z) over x-y ; first arg divided
    r=0
    for (i,j),c in p.items():
        r+=c*sum(pow(x,a,P)*pow(y,i-1-a,P) for a in range(i))*pow(z,j,P)
    return r%P
def monos(n,d):
    if n==1:return [(d,)]
    return [(i,)+m for i in range(d+1) for m in monos(n-1,d-i)]
def evmon(M,vals):
    dm=max([max(m) for m in M] or [0]);pw=[[1] for _ in vals]
    for a,v in enumerate(vals):
        for _ in range(dm):pw[a].append(pw[a][-1]*v%P)
    out=[]
    for m in M:
        r=1
        for a,e in enumerate(m):
            if e:r=r*pw[a][e]%P
        out.append(r)
    return out
class Comp:
    """scalar component; row(kin) = coefficients: [a-data][quad data][own params]"""
    def __init__(x,S,pi,k,quad):
        x.S=S;x.pi=pi;x.k=k;x.I=states(S,pi);I=x.I;x.quad=quad
        x.lab=[frozenset(A for A in range(4) if i in I[A]) for i in range(6)]
        x.ch=[Chan(I,st) for st in range(3)]
        x.neu=[i for i in range(6) if not(x.lab[i]&x.lab[(i+1)%6])]   # neutral adjacent pairs (i,i+1)
        x.na=(k+1)+(k//2+1)
        x.Ml=monos(9,k+1);x.Mo=monos(9,k-1) if k>=1 else []
        x.M5=monos(5,k)
        x.Mo2=monos(9,k-1) if k>=1 else []
        x.dbl=[]
        for a in range(len(x.neu)):
            for b in range(a+1,len(x.neu)):
                i,j=x.neu[a],x.neu[b]
                d=(j-i)%6
                if d in(1,5):continue
                x.dbl.append((i,j))
        x.names=[]
        x.names+=[('loc',m) for m in x.Ml]+[('odd',e,m) for e in range(5) for m in x.Mo]
        for i in x.neu:x.names+=[('Fe',i,c,m) for c in range(3) for m in x.M5]+[('Fo',i,c,m) for c in range(3) for m in x.M5]
        for d in x.dbl:x.names+=[('dbl',d,h,(k-q,q)) for h in(0,1) for q in range(k+1)]
        x.nown=len(x.names)
        # universality check done in row via alpha
    def alpha(x,ch,i):
        pass
    def row(x,K):
        k=x.k;na=x.na;A=[0]*na;quad=[0]*(3 if x.quad else 0);s=K.S
        # YM function -1/(su)
        def tri(c):
            if not c.ok:return
            P2=inv(s(*c.L));L,Rr=c.L,c.R
            sL,uL=s(L[0],L[1]),s(L[1],L[2]);sR,uR=s(Rr[0],Rr[1]),s(Rr[1],Rr[2])
            yL=ym(c.QL,sL,uL);yR=ym(c.QR,sR,uR)
            fl=fpolys(k,c.tL);fr=fpolys(k,c.tR)
            for q in range(na):
                v=0
                if fl[q]:v+=pev(pmulQ(c.QL,fl[q]),sL,uL)*yR
                if fr[q]:v+=pev(pmulQ(c.QR,fr[q]),sR,uR)*yL
                A[q]=(A[q]+c.sg*v%P*P2)%P
            if x.quad:
                idx={(0,0):0,(0,1):1,(1,0):1,(1,1):2}[(int(c.tL=='G'),int(c.tR=='G'))]
                quad[idx]=(quad[idx]+c.sg*ev2(c.QL,sL,uL)*ev2(c.QR,sR,uR)%P*P2)%P
        for c in x.ch:tri(c)
        # gauge completion for each neutral pair (i,i+1)
        for i in x.neu:
            l=[(i+t)%6 for t in range(6)]
            # channel (l0,l1,l2): l3 l4 l5 with intermediate P; other channel (l5,l0,l1)
            A0=x.side(l[0],first=True);
            if A0 is None:continue
            s12=inv(s(l[0],l[1]));jp=(s(l[0],l[2])+s(l[0],l[3])-s(l[1],l[2])-s(l[1],l[3]))*inv(2)%P
            s34,s45,s56=s(l[2],l[3]),s(l[3],l[4]),s(l[4],l[5])
            for q in range(na):
                h=A0[q]
                if not h:continue
                v=(-(pev(h,s56,s45)+pev(h,s34,s45))*inv(2)+jp*divdiff(h,s56,s34,s45))%P
                A[q]=(A[q]+v*s12)%P
        X9=[s(0,1),s(1,2),s(2,3),s(3,4),s(4,5),s(5,0),s(0,1,2),s(1,2,3),s(2,3,4)]
        own=evmon(x.Ml,X9)
        if x.Mo:
            mo=evmon(x.Mo,X9)
            for e in ((0,1,2,3),(0,1,2,4),(0,1,3,4),(0,2,3,4),(1,2,3,4)):
                ee=K.eps(*e);own+=[ee*m%P for m in mo]
        for i in x.neu:
            l=[(i+t)%6 for t in range(6)];s12=inv(s(l[0],l[1]))
            m5=evmon(x.M5,[s(l[2],l[3]),s(l[3],l[4]),s(l[4],l[5]),s(*l[0:3]),s(l[5],l[0],l[1])])
            prs=((l[2],l[3]),(l[2],l[4]),(l[3],l[4]))
            for a,b in prs:
                e=(s(l[1],a)*s(l[0],b)-s(l[0],a)*s(l[1],b))*s12%P;own+=[e*m%P for m in m5]
            for a,b in prs:
                e=K.eps(l[0],l[1],a,b)*s12%P;own+=[e*m%P for m in m5]
        for (i,j) in x.dbl:
            a1,a2,b1,b2=i,(i+1)%6,j,(j+1)%6
            rest=[t for t in range(6) if t not in(a1,a2,b1,b2)];r=rest[0]
            pre=inv(s(a1,a2)*s(b1,b2))
            z=lambda x1,y1:K.a[x1][r]*K.b[r][y1]%P
            N1=K.b[a1][a2]*K.a[b1][b2]%P*(z(a1,b1)*z(a2,b2)+z(a1,b2)*z(a2,b1))%P
            z2=lambda x1,y1:K.b[x1][r]*K.a[r][y1]%P
            N2=K.a[a1][a2]*K.b[b1][b2]%P*(z2(a1,b1)*z2(a2,b2)+z2(a1,b2)*z2(a2,b1))%P
            # 4pt variables: cyclic order of the four clusters
            cl=[(a1,a2),(b1,b2)]+[(t,) for t in rest];cl.sort(key=lambda c:((c[0]-i)%6))
            ss=s(*(cl[0]+cl[1]));uu=s(*(cl[1]+cl[2]))
            for N in(N1,N2):
                own+=[N*pre%P*pow(ss,k-q,P)%P*pow(uu,q,P)%P for q in range(k+1)]
        return A,quad,own
    def side(x,i,first):
        """alpha*h polys for neutral pair (i,i+1), from channel (i,i+1,i+2); checked against (i-1,i,i+1)"""
        if not hasattr(x,'_s'):x._s={}
        if i in x._s:return x._s[i]
        res=[]
        for start,mode in((i,0),((i-1)%6,1)):
            st=start%3;c=x.ch[st]
            if not c.ok:res.append(None);continue
            if st==start:QL,QR,tR,L=c.QL,c.QR,c.tR,c.L
            else:QL,QR,tR,L=c.QR,c.QL,c.tL,c.R
            # YM: -QL(sL,uL)/(sL uL)/s123 ; residue at s(i,i+1)=0
            # mode0: pair is sL -> -QL[2]*uL ; mode1: pair is uL -> -QL[0]*sL
            al=-(QL[2] if mode==0 else QL[0])*c.sg
            hp=[pmulQ(QR,f) for f in fpolys(x.k,tR)]
            # express h with first arg = opposite var that changes, second = s45 (l3 l4)
            # mode0: R = l3,l4,l5 : sR=s(l3 l4)=s45, uR=s(l4 l5)=s56 -> swap ; mode1: R=(l2,l3,l4): sR=s34,uR=s45
            if mode==0:hp=[{(b,a):v for (a,b),v in h.items()} for h in hp]
            res.append([{e:v*al for e,v in h.items() if v*al} for h in hp])
        z=lambda r:None if (r is None or not any(r)) else r
        r0,r1=z(res[0]),z(res[1])
        assert r0==r1,(x.S,x.pi,i,r0,r1)
        x._s[i]=r0;return r0
def Mmat(K,S,comp=False):
    """6x4 matrix: component pi <- symmetric cubic on V=(lt^perp)/la"""
    # basis of V: v in lt^perp ; pick v1,v2 supported on legs (0,1,2),(0,1,3): v.lt=0
    B=K.b
    p,q=next((p,q) for p,q in itertools.combinations(range(6),2) if B[p][q]%P)
    c,d=[t for t in range(6) if t not in(p,q)][:2]
    if any(B[p][c]*B[q][d]%P==0 for _ in(0,)): pass
    v1=[0]*6;v1[p],v1[q],v1[c]=B[q][c],B[c][p],B[p][q];v2=[0]*6;v2[p],v2[q],v2[d]=B[q][d],B[d][p],B[p][q]
    def w(I,v):
        i,j,l=I;return (v[i]*K.a[j][l]-v[j]*K.a[i][l]+v[l]*K.a[i][j])%P
    rows=[]
    for pi in itertools.permutations(range(3)):
        I=states(S,pi)
        if comp:I=[tuple(t for t in range(6) if t not in J) for J in I]
        x=[(w(J,v1),w(J,v2)) for J in I[:3]]
        c=[0]*4
        for b in itertools.product((0,1),repeat=3):
            t=1
            for a in range(3):t=t*x[a][b[a]]%P
            c[sum(b)]=(c[sum(b)]+t)%P
        rows.append(c)
    return rows
def leftnull(M): # basis of vectors n with n.M=0, M 6x4
    n=len(M);A=[list(r)+[int(i==j) for j in range(n)] for i,r in enumerate(M)];r=0;w=len(M[0])
    for c in range(w):
        p=next((i for i in range(r,n) if A[i][c]%P),None)
        if p is None:continue
        A[r],A[p]=A[p],A[r];iv=inv(A[r][c]);A[r]=[v*iv%P for v in A[r]]
        for i in range(n):
            if i!=r and A[i][c]:
                f=A[i][c];A[i]=[(v-f*u)%P for v,u in zip(A[i],A[r])]
        r+=1
    return [a[w:] for a in A[r:]],r
PIS=list(itertools.permutations(range(3)))
