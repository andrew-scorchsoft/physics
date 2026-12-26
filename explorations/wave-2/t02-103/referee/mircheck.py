"""Test a solution saved by mirror6.py (reflection symmetry imposed) with the tests of claim2.py.
usage: mircheck.py file.npz AUTHOR_SCRIPTS"""
import sys
src=open(__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'claim2.py')).read()
head,body=src.split("rnd.seed(77)")
exec(head)
import numpy as np
MIR=int(np.load(sys.argv[1])['mir'])
if MIR:
    # the twelve-supercharge terms were symmetrised: replace the author's `local` by local(k) + s*mirror
    T3,Sm=cert.drop(o.lab);RHO=[2,1,0,5,4,3]
    from n4 import order_sign
    T2=[tuple(sorted(RHO[i-1]+1 for i in J)) for J in T3]
    s=order_sign(tuple(T3)+(tuple(Sm),))*order_sign(tuple(T2)+(tuple(Sm),))
    for J in list(T3)+[Sm]:s*=psign([RHO[i-1] for i in J])
    def one(k,T):
        d=cert.dterm(k,Sm,[T])[0];v=[k.s(*I) for I in cert.PLANAR];sd=cert.monos(v,o.K-2);sd+=[k.eps(*e)*x%P for e in cert.EPS5 for x in cert.monos(v,o.K-4)]
        n=len(sd);return sum(c*d[i//n]%P*sd[i%n] for c,i in zip(o.w,o.sel))%P
    pk=lambda k:cert.Kin([k.la[g] for g in RHO],[k.lt[g] for g in RHO])
    o.local=lambda k:(one(k,T3)+s*one(pk(k),T2))%P
exec("rnd.seed(77)"+body)
# reflection symmetry of the sixteen-supercharge part
def compN4(K,I):
    M=M4(K,[c[0] for c in comps]);T=[comps[r][1]*Z(rot(K,[(i+r)%6 for i in range(6)]))%P for r in range(6)]
    m=M4(K,[I])[0];N,_=leftnull(M+[m]);n=next(v for v in N if v[6]%P);return -sum(x*y for x,y in zip(n[:6],T))*inv(n[6])%P
I=[tuple(sorted(5-i for i in J)) for J in I0];sg=1
for J in I0:sg*=psign([5-i for i in J])
print('sixteen-supercharge part is reflection symmetric:',all((sg*compN4(K,I)-Z(rot(K,[5,4,3,2,1,0])))%P==0 for K in (genkin() for _ in range(6))))
