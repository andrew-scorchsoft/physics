"""Even tides on an electric hole with l left as a SYMBOL: the residue of K is computed in the field Q(l).
Same formulas as static_check.py (its source is reused with fractions replaced by rational functions of l).
Prints the residues and every denominator met, so that exceptional integer l can be ruled out."""
import os,sys,time
from fractions import Fraction
from sympy import QQ, symbols, factor_list, Poly
from sympy.polys.fields import field
F,ell=field('l',QQ); sym=symbols('l')
def Fr(a,b=1):
    if isinstance(a,type(ell)): return a/F(QQ(b)) if b!=1 else a
    return F(QQ(a)/QQ(b))
def Int(a):
    if isinstance(a,type(ell)): n=a.numer.as_expr()/a.denom.as_expr(); assert n.is_Integer; return int(n)
    return int(a)
src=open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'static_check.py')).read().split("if __name__")[0]
src=src.replace('from fractions import Fraction as Fr\n','').replace('int(-1-er-es)','Int(-1-er-es)')
G={'Fr':Fr,'Int':Int,'__name__':'sym'}; exec(compile(src,'static_check(symbolic)','exec'),G)
t=time.time(); f=G['OPS']['tower n=2']; g=G['background'](f); l=ell; poles=set(); ok=True
M={}
for k,e in (('Ur',l-1),('Us',-l),('Vr',l+1),('Vs',-l-2)):
    M[k]=(G['mode'](l,e),e); print(k,'mode found, leading',{n:str(v[0].as_expr().factor()) for n,v in M[k][0].items()},round(time.time()-t),'s',flush=True)
    for v in M[k][0].values():
        for q in v[:3]:
            for h,_ in factor_list(q.denom.as_expr(),sym)[1]: poles.add(h)
for a,b in (('Ur','Us'),('Vr','Vs'),('Ur','Vs')):
    r=G['residue'](l,f,g,M[a][0],M[b][0],M[a][1],M[b][1]); ok&=(r==0); print(a,b,'residue in Q(l) =',r,round(time.time()-t),'s',flush=True)
ctl=G['OPS']['FWWF']; r=G['residue'](l,ctl,G['background'](ctl),M['Ur'][0],M['Vs'][0],l-1,-l-2); ok&=(r!=0)
print('control FWWF residue nonzero:',r.as_expr().factor())
print('mode denominators vanish only at the roots of',poles,'; ok:',ok); sys.exit(not ok)
