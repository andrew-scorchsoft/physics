"""Independent check of the k=24 heterotic model: build Gamma^{4,20} by gluing W-perp to -W with h, test everything directly."""
src=open('k24_lattice.py').read()
exec(src)
from fractions import Fraction as F
# proj of Leech basis vector e_i to W, in dual coords y_j = <e_i, W_j>
Y=(Gr@W.T)
# coordinates of W-part in basis W: y GW^-1.  u-part = e_i - (y GW^-1) W  (Leech coords)
GWi=np.array(Matrix(GW.tolist()).inv().tolist(),dtype=object)
rowsn=[]
def vec(wdual,ei,y):   # (new W-part in W basis ; u part in Leech coords) as rationals
    wp=[sum(F(int(wdual[a]))*F(int(GWi[a,b].p),int(GWi[a,b].q)) for a in range(4)) for b in range(4)]
    pr=[sum(F(int(y[a]))*F(int(GWi[a,b].p),int(GWi[a,b].q)) for a in range(4)) for b in range(4)]
    u=[F(int(ei[j]))-sum(pr[a]*int(W[a,j]) for a in range(4)) for j in range(24)]
    return wp+u
I=np.eye(24,dtype=int)
gen=[vec(mp[red(Y[i],H)],I[i],Y[i]) for i in range(24)]
gen+=[[F(int(a==b)) for b in range(4)]+[F(0)]*24 for a in range(4)]            # W itself (new part)
Wp=intker(np.rint((Gr@W.T)).astype(int))                                         # W-perp in Leech
gen+=[[F(0)]*4+[F(int(t)) for t in r] for r in Wp]
D=1
for r in gen:
    for t in r: D=lcm(D,t.denominator)
Ai=[[int(t*D) for t in r] for r in gen]
bas=hnf(Ai);print('rank',len(bas))
BB=np.array(bas,dtype=object)
form=np.zeros((28,28),dtype=object);form[:4,:4]=-GW;form[4:,4:]=Gr
Gam=BB@form@BB.T
assert all(x%(D*D)==0 for x in Gam.flatten());Gam=np.array(Gam//(D*D),dtype=object)
ev=np.linalg.eigvalsh(Gam.astype(float));print('det',Matrix(Gam.tolist()).det(),'even',all(Gam[i,i]%2==0 for i in range(24)),'signature +',(ev>0).sum(),'-',(ev<0).sum())
TT=np.zeros((28,28),dtype=object);TT[:4,:4]=TW;TT[4:,4:]=T
img=BB@TT
r2=hnf([list(map(int,r)) for r in bas]+[list(map(int,r)) for r in img])
same=abs(np.prod([next(x for x in r if x) for r in r2]))==abs(np.prod([next(x for x in r if x) for r in bas]))
print('g preserves the lattice:',bool(same))
GP=np.rint(Wp@Gr@Wp.T).astype(int);print('det W-perp',round(np.linalg.det(GP.astype(float))))
print('no roots in W-perp: automatic, since it lies inside Leech')
