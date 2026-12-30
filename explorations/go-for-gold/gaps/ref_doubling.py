"""Shapes whose string lift doubles the order of g: is N*Q still light?  Sector g^N is then Gamma+c, c in I(x)Q, so N*Q (whose fixed part lies in I)
needs p_perp in the C*-coset glued to c.  Find c, the shortest p_perp^2 in that coset (light iff <=2) and the g-orbit lengths (length N => every phase).
usage: ref_doubling.py reps.npz"""
import sys
from ref_leech import *
from cypari import pari
pari.allocatemem(10**9);R=np.load(sys.argv[1]);G=R['G']
for f in ('2^12','4^6','2^3.6^3','6^4','2^2.10^2'):
    A=R[f];N=lcm(*[int(t.split('^')[0]) for t in f.split('.')]);P=np.linalg.matrix_power(A.astype(object),N//2)
    chi=np.array([int(x)%2 for x in np.diag(P@G)])            # chi on the basis of Gamma
    I=ker(A-np.eye(24,dtype=int));C=ker(G@I.T);GC=C@G@C.T
    # want u in (1/2)I*..: try c = i/m, i in I with c.x = chi(x)/2 mod 1 for all x in Gamma. m=2N suffices (N I* in I)
    # equivalently: vector t=2c with t.x = chi mod 2, t in I(x)Q.  Gamma unimodular => t in Gamma+2Gamma => t in I + 2*(..) ; search t in I
    IG=I@G;sol=[c for c in itertools.product(range(2),repeat=len(I)) if ((np.array(c)@IG-chi)%2==0).all()]
    print(f,'N',N,'c=t/2 with t in I: solutions mod 2I',len(sol),end='  ')
    if not sol: print();continue
    t=np.array(sol[0])@I
    # p = x + t/2 with p_I in I  <=> 2x_I + t in 2I.  p_perp = x_perp.  Enumerate short vectors of C*: x_perp^2<=2
    GI=I@G@I.T;GCi=pari.matrix(len(C),len(C),[int(v) for r in GC for v in r])**-1;den=int(GCi.denominator())
    W=[];  # map z (dual coords, z_i=x.C_i) -> a Gamma vector x with those pairings
    M=fmpz_mat([[int(v) for v in r] for r in (G@C.T)]);           # x*M=z ; unimodular image
    Hh=(M.table() if hasattr(M,'table') else M.tolist())
    U=fmpz_mat([list(map(int,list(r)))+[int(i==j) for j in range(24)] for i,r in enumerate(Hh)]).hnf().tolist()
    r=len(C);assert all(int(U[i][j])==(i==j) for i in range(r) for j in range(r));X=np.array([[int(v) for v in row[r:]] for row in U[:r]],dtype=object)
    Q=pari.qfminim(GCi*den,2*den,10**7,2)[2];Z=np.array([[int(Q[i,j]) for i in range(r)] for j in range(len(Q))],dtype=object)
    Gd=np.array([[int(v) for v in (GCi*den)[i]] for i in range(r)],dtype=object)
    # x_I modulo I: x determined mod C+I.  condition: (2x+t)_I in 2I i.e. pairing with I* ...: solve y=x_I coords = x.G.I^T GI^-1
    GIi=fmpq_mat(fmpz_mat([[int(v) for v in q] for q in GI])).inv().tolist()
    GIi=np.array([[F(int(v.p),int(v.q)) for v in q] for q in GIi],dtype=object)
    tI=np.array(sol[0],dtype=object);hits=[];zero=((np.zeros(24,dtype=object)@G@I.T@GIi+F(1,2)*tI));zero_ok=all(F(v).denominator==1 for v in zero)
    best={}
    TC=np.array([[int(v) for v in row] for row in (X@A@G@C.T)],dtype=object)
    S={}
    for z in list(Z)+[-z for z in Z]:
        y=(z@X)@G@I.T@GIi+F(1,2)*tI
        if all(F(v).denominator==1 for v in y): S[tuple(z)]=F(int(z@Gd@z),den)
    orb={}
    for z in S:
        w=tuple(np.array(z,dtype=object)@TC);l=1
        while w!=z: w=tuple(np.array(w,dtype=object)@TC);l+=1
        orb[(str(S[z]),l)]=orb.get((str(S[z]),l),0)+1
    print('p_perp=0 allowed',zero_ok,' vectors with p_perp^2<=2 by (norm, orbit length):',orb)
