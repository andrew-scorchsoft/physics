"""Unit-normalised duals and matter functions shared by the checks (all O fields commuting, J and Mu anticommuting)."""
from engine import *
neg=lambda op:[(-c,i) for c,i in op]
D=lambda x,v,L=():neg(VD(x,v,L))              # fixed by <Y D>=<D Y>=1, see check_engine.py
Ws=VWs                                       # already <W W*>=<W* W>=1
TRIV=Matter(dict(odd=[],f=lambda p:m.mpf(1)))
def two(a,b,odd=0): return Matter(dict(odd=[a,b] if odd else [],f=lambda p:1/(p[a]-p[b])**2))
# J mu O : fixed by J(z)Mu(r) ~ O(r)/(z-r) and <O O>=+1/x^2
def JMO(mu,o): return Matter(dict(odd=['J',mu],f=lambda p:1/((p['J']-p[mu])*(p['J']-p[o])*(p[mu]-p[o]))))
