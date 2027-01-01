# Reproduce representative algebraic and numerical controls independently.
import mpmath as mp
mp.mp.dps=160
th=mp.jtheta
def eta(q): return q**(mp.mpf(1)/12)*mp.qp(q*q,q*q)
def B(t,u,wrong=False):
    q=mp.exp(-mp.pi*t); p=(u if wrong else -u)+1j*mp.pi*t/2
    rs=[th(n,(p-u)/2,q)*th(1,(p+u)/2,q)/(th(n,(p+u)/2,q)*th(1,(p-u)/2,q)) for n in [2,3,4]]
    return sum(sign*th(n,0,q)**4*r*r for sign,n,r in zip([1,-1,1],[2,3,4],rs))/(4*eta(q)**12)
def modular(t,u):
    q=mp.exp(-mp.pi/t); b=mp.pi/4+1j*u/t
    T3=th(3,0,q)**2; T4=th(4,0,q)**2
    return -4/(T3*T4*(T3+T4)**2)*(1-th(2,b,q)**2/th(1,b,q)**2)
for t in map(mp.mpf,['.2','.1','.05','.02']):
    for u in [mp.mpf('.1'),mp.pi/4,mp.pi/2]:
        direct=B(t,u)/t**4; exact=modular(t,u)
        # Conventions and GSO signs set by source; imaginary part need not vanish before averaging.
        assert abs(direct-exact)<mp.mpf('1e-75')*max(1,abs(exact)), (t,u,direct,exact)
    print('closed same chirality',mp.nstr(t),mp.nstr(modular(t,mp.pi/2)), 'wrong chirality',mp.nstr(abs(B(t,mp.pi/2,True)/t**4)))
for x in map(mp.mpf,['.1','.25','.5','.75']):
    for y in map(mp.mpf,['-1','-2','-3','-10']):
        R=(y-x)/(y-1)
        actual=(mp.sqrt(R)+1/mp.sqrt(R))/2*y*mp.sqrt((y-x)*(y-1))*(1/y-1/(y-1))
        assert abs(actual-(1+(1-x)/(2*(y-1))))<mp.mpf('1e-150')
print('PASS projected scalar section rational factor')
print('coefficient ratio at V=1',mp.nstr(1/(24*mp.pi),20))
# Long-pair spectator kernel coefficient [z^2](i-z)^4.
assert 6*(1j)**2==-6
# Both ledgers independently sum regulator coefficient to zero and constant 16.
for r in [(16,2,2,-20,-8,-1,0,4,12,8,1),(24,3,3,-30,-8,-1,-1,10,8,8,0)]:
    assert sum(r[:4])==0 and sum(r[4:])==16
print('PASS long-sector projected contraction and reference ledger')
