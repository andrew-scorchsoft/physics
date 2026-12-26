from flow import *
def pot(f):  # from sympy expr string
    import sympy as sp
    p=sp.Symbol('p');x=sp.sympify(f,locals={'p':p});return tuple(sp.lambdify(p,sp.diff(x,p,i),'math') if sp.diff(x,p,i).has(p) else (lambda c:(lambda v:c))(float(sp.diff(x,p,i))) for i in range(3))
def mk(n,U,K=None):
    P=pot(U);m2=P[2](0.);d=n+1;s=(d-np.sqrt(d*d+4*m2))/2
    return dict(n=n,s=s,U=P,K=pot(K) if K else one)
MOD={
'n2 cosh(p/r3)':mk(2,'-6*cosh(p/sqrt(3))'),
'n2 quartic-':mk(2,'-6-p**2+p**4/10'),
'n2 g1.4 D2':mk(2,'-6*cosh(1.4*p)+(6*1.4**2-2)/2*p**2'),
'n2 g1.7 D2.4':mk(2,'-6*cosh(1.7*p)+(6*1.7**2-1.44)/2*p**2'),
'n3 GN .606':mk(3,'-12*cosh(.606*p)+2.057*p**2'),
'n3 GN r2 crit':mk(3,'-12*cosh(p/sqrt(2))+1.942*p**2'),
'n3 GN r2 1st':mk(3,'-12*cosh(p/sqrt(2))+2.1*p**2'),
'n3 Critelli':mk(3,'-12*cosh(.63*p)+.65*p**2-.05*p**4+.003*p**6'),
'n3 g.8 D3':mk(3,'-12*cosh(.8*p)+(12*.64-3)/2*p**2'),
'n3 g1.4 D3':mk(3,'-12*cosh(1.4*p)+(12*1.96-3)/2*p**2'),
'n3 g1.6 D3.5':mk(3,'-12*cosh(1.6*p)+(12*2.56-1.75)/2*p**2'),
}
def ch(nm,K):
    M=dict(MOD[nm]);M['K']=pot(K);return M
CH={
'n2 cosh K=e^.6p':ch('n2 cosh(p/r3)','exp(.6*p)'),
'n2 cosh K=e^-p':ch('n2 cosh(p/r3)','exp(-p)'),
'n2 cosh K=e^2p':ch('n2 cosh(p/r3)','exp(2*p)'),
'n2 g1.4 K=e^-1.4p':ch('n2 g1.4 D2','exp(-1.4*p)'),
'n3 DGR':ch('n3 GN .606','cosh(1.2*(p-2))/cosh(2.4)'),
'n3 g.8 K=e^p':ch('n3 g.8 D3','exp(p)'),
'n3 g1.4 K=e^-p':ch('n3 g1.4 D3','exp(-p)'),
'n3 g1.4 K=e^3p':ch('n3 g1.4 D3','exp(3*p)'),
}
