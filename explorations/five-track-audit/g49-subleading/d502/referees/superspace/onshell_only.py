"""k=1: the classes closed only to first order in gamma: count, explicit pieces N(D.F+F^2+...) and their integrated F^4 response."""
import sys; sys.path.append(__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'..','..')); sys.dont_write_bytecode=True
import io,contextlib
with contextlib.redirect_stdout(io.StringIO()):
    from check_bv_complex import *
r0=rank(img)
def surv(n):
    vs=[x for x,c in zip(Bv,cv) if dict(c).get(g_,0)<=n]
    ker=kernel_cols([{k:v for k,v in delta(x).items() if gd(k)<=n} for x in vs])
    return [x for x in (trunc(lincomb(vs,v)) for v in ker) if x]
S1=surv(1); S2=surv(2); base=list(img); reps=[]
for x in S1:
    if rank(base+[x])>rank(base): base.append(x); reps.append(x)
print('closed to first order, mod trivial:',len(reps),' to second order:',rank(img+S2)-r0)
for x in reps: print('  response/leading at F^0,F^2,F^4:',[rat(Z1(x,o)*inv(Z0(o))%P) for o in(0,2,4)])
assert len(reps)==3 and rank(img+S2)==r0 and any(Z1(x,4) for x in reps)
