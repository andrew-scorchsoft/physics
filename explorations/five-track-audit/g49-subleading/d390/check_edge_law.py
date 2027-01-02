"""Does the edge test's closed form, fitted at S=1, match data it never saw?

Edge test (edge_test/REPORT.md): four-theta dressed minus bare, lambda order A, is
d/dX[X H exp(-hX) (X^3-hX^4)]/(2 pi^4) at S=1.  The obvious extension is 1/S^2.
The data are the referee's recorded means at S=3 (review_check_cylinder_eight.py).
Same engine in both, so this tests the formula, not the engine."""
import ast,os,numpy as np
s=open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'review_check_cylinder_eight.py')).read()
def grab(n):
    i=s.index(n+' = {')+len(n)+3; d=0
    for j in range(i,len(s)):
        d+=(s[j]=='{')-(s[j]=='}')
        if d==0: return ast.literal_eval(s[i:j+1])
F=grab('FOUR'); T=grab('TT'); pi=np.pi
X=np.array(list(F)); b=np.log([-F[x][0] for x in X]); g=b+6*pi**2/X-np.log(X); p=np.polyfit(X,g,4)
dl=np.polyval(np.polyder(p),X)+6*pi**2/X**2+1/X
print('  X    D2 rec/law(1/S^2)  D0 rec/law  D1 rec/law')
worst=0
for x,d in zip(X,dl):
    f=x**3/(2*pi**4*9); fp=f*(3/x+d); m=lambda k:np.mean(F[x][k])
    print('%.1f  %.5f  %.5f  %.5f'%(x,m(3)/(x*f),m(1)/fp,m(2)/(-2*f-x*fp)))
    worst=max(worst,*[abs(q-1) for q in (m(3)/(x*f),m(1)/fp,m(2)/(-2*f-x*fp))])
print('worst mismatch %.4f'%worst)
assert worst<0.012
print('PASS')
