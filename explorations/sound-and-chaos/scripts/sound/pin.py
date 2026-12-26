# QCD-like model row nearest cs2=.15-.16, and crossing the sharp extremal at the same cs2
from models import *;from extq import go
M=MOD['n3 Critelli']
for p in (2.,2.5,3.,3.5,4.):
    o=row(M,p);print(p,round(o['cs2'],4),round(o['vB2'],4),round(o['U'],4),round(o['ratio'],4),o['neg'])
M=CH['n3 DGR']
for Q,p in ((1.,3.),(2.,3.),(3.,3.),(3.4,2.)):
    o=row(M,p,Q);print('DGR',Q,p,'H %.3f cs2 %.4f vB2 %.4f S %.3f U %.4f neg%d'%(o['H'],o['cs2'],o['vB2'],o['S'],o['U'],o['neg']))
go(3,3.,.08,.985,.56,1.,.015)
go(3,3.5,.08,.99,.56,1.,.01)
