import sympy as sp, mpmath as mp
"""Item 3a. BPZ/homotopy sign of auxiliary exchange, SWY normalisation Q = c0 L0 -1/2(g- G+ + g+ G-) -1/2 b0 g- g+ ."""
h,k=sp.symbols('h kappa'); sg=sp.symbols('sg') # sg=[gamma_+,beta_-]=+-1
# basis: x,b,g (times c1|-1>), x',b',g' = c0 * ; matter: G+ psi|h>=kap, G-|h>=kap psi, kap^2=2h
K=sp.sqrt(2*h)
B=['x','b','g','xp','bp','gp']; Q=sp.zeros(6); idx={s:i for i,s in enumerate(B)}
def set_(src,dst,v): Q[idx[dst],idx[src]]+=v
for s in 'xbg': set_(s,s+'p',h)                       # c0 L0
eta=sp.symbols('eta')                                  # ordering sign of c0 past the odd G gamma term; fixed by Q^2=0
for p,sgn in(('',1),('p',eta)):
    set_('b'+p,'x'+p,-sp.Rational(1,2)*sg*K*sgn)       # g+ G- on beta_- : -> psi
    set_('x'+p,'g'+p,-sp.Rational(1,2)*K*sgn)          # g- G+ on psi
set_('bp','g',-sp.Rational(1,2)*sg)                    # b0 g- g+ on c0 beta_-
Q2=(Q*Q).applyfunc(sp.expand); sols=sp.solve([e for e in Q2 if e!=0],[eta],dict=True); print("Q^2=0 needs",sols)
Q=Q.subs(sols[0]); Q0=Q.subs(h,0)
kk=Q0[idx['g'],idx['bp']]; print("exceptional: Q0 b' =",kk,"g  => K_aux g = b' *",sp.simplify(1/kk).subs(sg,1),"(|2| = SWY |P_xi1| C)")
# closed degree-2 source J=j x' + m g ; compare b0/L0 with K_aux through an arbitrary closed dual source
j,m=sp.symbols('j m'); cl=sp.solve((Q*sp.Matrix([0,0,m,j,0,0]))[idx['gp']],j)[0]
Sie=sp.zeros(6); 
for s in 'xbg': Sie[idx[s],idx[s+'p']]=1/h
J=sp.Matrix([0,0,m,cl,0,0]); 
Kaux=sp.zeros(6); Kaux[idx['bp'],idx['g']]=1/kk.subs(sg,sg)
diff=(Sie-Kaux)*J
# difference must be Q-exact: = Q(beta_- state)*coef
coef=sp.simplify(diff[idx['bp']]/Q[idx['bp'],idx['b']]); print("Siegel - aux on closed source is Q-exact:",(diff-Q[:,idx['b']]*coef).applyfunc(lambda e:sp.simplify(e.subs(sg,1))).T, " flipped sign:",((Sie+Kaux)*J-Q[:,idx['b']]*sp.simplify(((Sie+Kaux)*J)[idx['bp']]/Q[idx['bp'],idx['b']])).applyfunc(lambda e:sp.simplify(e.subs(sg,1))).T)
assert (diff-Q[:,idx["b"]]*coef).applyfunc(sp.simplify)==sp.zeros(6,1)
# action form check: C[h x^2/2 - xi^2/4 + nu sqrt(h) xi x] gauge invariant iff nu^2=-1/2; both gauges give the same exchange
C,nu,Jx,Jxi,z=sp.symbols('C nu Jx Jxi z')
Jx_=-2*nu*sp.sqrt(h)*Jxi
print("exchange Siegel",sp.simplify((Jx_**2/(2*C*h)).subs(nu,sp.I/sp.sqrt(2))),"exchange aux",Jxi**2/(2*(-C/2)))
# sew on DD side: vertex G=-1/(2y), y=a u/(1-B u); SWY -1/4, -2/C
a,Bb,u=sp.symbols('a B u'); y=a*u/(1-Bb*u); sew=sp.expand(sp.Rational(-1,4)*(-2)*(-1/(2*y))); print("aux sew*C =",sp.simplify(sew),"contour const",sew.coeff(u,0))
"""3b joined tube: hard phase K, virtuality P, numerator n0+n1(q^2+P^2)+v.q, instanton factor exp(-r chi^2)."""
mp.mp.dps=25
def G(L,r,K2,P2,n0,n1,vK,contact=True):
    A=L+1/(4*r); qb2=K2/(4*r*A)**2
    g=(mp.pi/r)**3*(4*mp.pi*A)**-3*mp.exp(-K2/(4*r)+K2/(16*r*r*A)-L*P2)
    return g,g*(n0+n1*(qb2+3/A+P2)-vK/(4*r*A))
def win(a,b,r,p): return mp.quad(lambda L:G(L,r,*p)[1],[a,2*a+1,20,b] if b==mp.inf else [a,b])
p=(mp.mpf('1.3'),mp.mpf('.7'),mp.mpf('.9'),mp.mpf('1.7'),mp.mpf('.4')); T0=mp.mpf('.5')
for r in (2,9):
    ref=win(T0,mp.inf,r,p)
    print("r",r,"direct",mp.nstr(ref,14))
    for T in (1,4):
        lg=win(T,mp.inf,r,p); sh=win(T0,T,r,p)
        nocon=(p[0],p[1],p[2],0,p[4]); lpole=win(T,mp.inf,r,nocon); con=p[3]*G(T,r,*p)[0]
        assert abs(lg+sh-ref)<1e-15 and abs(lpole+con+sh-ref)<1e-15 and abs(lpole+sh-ref)>1e-9
        print("  T",T,"long+short",mp.nstr(lg+sh,14),"pole+contact(T)",mp.nstr(lpole+con+sh,14),"pole only long",mp.nstr(lpole+sh,14))
    s=lambda L:1/(1+mp.exp(-3*(L-2)))
    print("  smooth",mp.nstr(mp.quad(lambda L:G(L,r,*p)[1]*s(L),[T0,2,5,20,mp.inf])+mp.quad(lambda L:G(L,r,*p)[1]*(1-s(L)),[T0,2,5,20,mp.inf]),14))
# effect on the target: normalised by local measure, second difference of moments in rescaled r (unscaled r0=rho/t)
def D2(t,contactpart,T):
    def yn(n):
        W=lambda x:x**(2*n+2)*mp.exp(-x*x)
        num=lambda x:W(x)*(contactpart(x/t,T)/(mp.pi/(x/t))**3)
        return mp.quad(num,[0,.5,1,2,4,8])/mp.quad(W,[0,.5,1,2,4,8])/ (mp.gamma(n+2)/mp.gamma(n+mp.mpf(3)/2))
    return yn(2)-2*yn(1)+yn(0)
full=lambda r,T: win(T,mp.inf,r,p)+win(T0,T,r,p)
drop=lambda r,T: win(T,mp.inf,r,(p[0],p[1],p[2],0,p[4]))+win(T0,T,r,p)
for t in (mp.mpf('.1'),):
    mp.mp.dps=12
    print("D2 full T=1,4:",mp.nstr(D2(t,full,1),8),mp.nstr(D2(t,full,4),8)," contact dropped:",mp.nstr(D2(t,drop,1),8),mp.nstr(D2(t,drop,4),8))
