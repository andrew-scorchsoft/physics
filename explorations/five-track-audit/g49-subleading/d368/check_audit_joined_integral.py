import sympy as sp
import mpmath as mp
Q,P,z,w,al,ar=sp.symbols("Q P z w al ar", positive=True)
A=(4*P-Q)/(4*P+Q)
x=1-A*A
assert sp.simplify(x-16*P*Q/(4*P+Q)**2)==0
assert sp.simplify(sp.diff(x,Q).subs(Q,0)-1/P)==0
# Left z=0, final t=∞, use local inverse t coordinate.
fl=2*w/(2*al+w)
assert sp.simplify(sp.diff(fl/(fl-A),w).subs(w,0)+1/(A*al))==0
# Right z'=∞, use coordinate 1/z' supplied by B.1.
f3inv=2*w/(w-2*ar)
Z=(4*P*(1-f3inv)-Q*(1+f3inv))/(4*P*(1-f3inv)+Q*(1+f3inv))
tr=1-A/Z
assert sp.simplify(sp.diff(tr,w).subs(w,0)-x/(A*ar))==0
mp.mp.dps=45
# Independent odd series derivatives.
assert abs(-4*(1-mp.mpf(1)/4)*mp.zeta(2)+mp.pi**2/2)<mp.mpf("1e-40")
assert abs(8*(1-mp.mpf(1)/8)*mp.zeta(3)-7*mp.zeta(3))<mp.mpf("1e-40")
# Exact regulated radius factor on mixed collar; use subtracted expression to
# avoid catastrophic cancellation at very small h. At s=0 compact term is -log b.
for k in [mp.mpf(".13"),mp.mpf(".7"),mp.mpf("2")]:
    for b in [mp.mpf(".07"),mp.mpf(".52")]:
        h=mp.mpf("1e-10")
        extra=mp.quad(lambda x:x**(h-1)*mp.expm1(-h*mp.log1p(-x)),[0,b/2,b])
        fin=(k**h*b**h-k**(2*h))/h+k**h*extra-mp.log(b)
        assert abs(fin+mp.log(k))<mp.mpf("1e-8")
        # Unweighted whole subtraction gives the opposite constant.
        wrong=fin+(k**(2*h)-1)/h
        assert abs(wrong-mp.log(k))<mp.mpf("1e-8")
print("PASS: mixed collar map and exact radius-weight finite subtraction; derivative constants")
