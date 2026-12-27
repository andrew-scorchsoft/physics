from track import *
g,U=load('s675_seed.pkl'); g.set(T=g.p['T']); g.setref(U); t=Track(g,U,'a','junk'); t.tangent(); print(t.tan[1:],np.abs(t.tan[0]).max((0,1))); 
T,tp,tz=t.tan
for h in (.02,.1): 
    val=(T*t.U).sum()/t.nn+t.wP*tp*g.p[t.par]+h; p0=dict(g.p); g.set(**{t.par:g.p[t.par]+h*tp,'z0':g.p['z0']+h*tz}); r=newton2(g,U+h*T,['z0','a'],[(t.w,{},t.val),(T/t.nn,{t.par:t.wP*tp},val)],verb=1); g.set(**p0)
