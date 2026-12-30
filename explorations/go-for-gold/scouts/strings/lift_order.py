"""Does the lift of g to the full string Hilbert space double its order?  Yes iff p.g^{N/2}p is odd for some lattice p (linear mod 2, so test a basis)."""
exec(open('k24_glue.py').read())
Pm=np.eye(28,dtype=object)
for _ in range(12): Pm=Pm@TT
odd=[int((BB[i]@Pm@form@BB[i])//(D*D))%2 for i in range(24)]
print('k=24 model: order doubles on momentum states?',any(odd))
tg=((1,4),(4,2),(8,4));M=np.eye(24)
n=0
while n<20:
    M=np.round(M@G[random.randrange(len(G))]*8)/8
    if content(M)==tg:
        n+=1;T8=np.rint(LB@M.T@np.linalg.inv(LB)).astype(int);P=np.linalg.matrix_power(T8,4)
        o=any(int(I[i]@P@Gr@I[i])%2 for i in range(24))
        T1=intker(T8-np.eye(24,dtype=int));gf=T1@Gr@T1.T
        if n<4: print('k=8 model: doubles?',o,'fixed lattice det',round(np.linalg.det(gf.astype(float))),'= D4(2) has det',4*16)
        # level matching: vacuum energy in g-twisted sector, E=-1+sum r(1-r)/4 over left phases
from fractions import Fraction as F
u=lambda q:[F(i,q) for i in range(q) if gcd(i,q)==1]
ph=u(4)*2+u(8)*4
print('k=8 twisted sector left energy*N mod 1 (0 = level matched):',(8*(-1+sum(r*(1-r)/4 for r in ph)))%1, 'E=',-1+sum(r*(1-r)/4 for r in ph))
