# Semirelative NSR dual gh3 and Spin-center ledger.
NS={0:'a',1:'v',2:'b'}
ledger=sorted((c0,n,rep) for c0 in (0,1) for n in range(9) for gh,rep in NS.items() if c0+1-n+gh==3)
assert ledger==[(0,0,'b'),(1,0,'v'),(1,1,'b')]
Splus={(2,1,1),(1,2,3)}; Sminus={(2,1,3),(1,2,1)}; V={(2,2,0),(1,1,2)}
def tensor(a,b): return range(abs(a-b)+1,a+b,2)
prod={(d1,d2,(q+qq)%4) for a,b,q in Sminus for aa,bb,qq in V for d1 in tensor(a,aa) for d2 in tensor(b,bb)}
assert not prod&Sminus and not Splus&Sminus
for p in (-1,3): assert -(-1)**(p*(p+1)//2)==-1 and (-1)*(-1)==1
for ghost,dual in ((1,1),(-1,-1)): assert (ghost+dual)%4==2
assert (-1j)**8==1 and (-1j)**16==1
# Exact neutral cubic assignments for external (3,1), U two inputs + anti.
rows=[]
for no in range(4):
 nc=3-no
 for fo,fc in ((1,0),(0,1)):
  if no<fo or nc<fc: continue
  oo,oc=no-fo,nc-fc
  if oo>3 or oc>1: continue
  mi,mj=3-oo,1-oc
  assert mi+mj==2
  uo,uc=mi+fo,mj+fc
  r=2*uo; n=2*no+4*nc-4; Emax=4-n-r
  rows.append(((no,nc),'O' if fo else 'C',(mi,mj),(uo,uc),r,n,Emax,n<=4))
  if n<=4: assert Emax<=-2
  else: assert 8+n>12
assert rows==[((1,2),'C',(2,0),(2,1),4,6,-6,False),((2,1),'O',(2,0),(3,0),6,4,-6,True),((2,1),'C',(1,1),(1,2),2,4,-2,True),((3,0),'O',(1,1),(2,1),4,2,-2,True)]
assert min(row[5]+4 for row in rows)>=6
from fractions import Fraction as F
for t in (F(1,5),F(1,2),F(7,4)):
 for e in (F(1,9),F(2,3),F(3,4)):
  short=(1-e)/t; long=e/t
  assert t*short==1-e and t*long==e and t*(short+long)==1
print('zero-mode, parity, four cubic rows, and stub split:',ledger,rows)
