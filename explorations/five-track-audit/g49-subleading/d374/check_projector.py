#!/usr/bin/env python3
"""Fixed pure DD exceptional raw BV one-ghost vertical face, not a gauge-quotient trace."""
import mpmath as m
m.mp.dps=45
x,u,v,t,a,b=map(m.mpf,range(6))
z=m.mpc('.3','.7'); yp=m.conj(z)
# Labels carry derivatives in the operator, ordered before Wick grouping.
def op(s,p,d=0):return (s,p,d)
def bc(seq):
    for i,(s,p,d) in enumerate(seq):
        if s=='b':
            ans=0
            for j,(s2,q,e) in enumerate(seq):
                if s2=='c':
                    # <b(p)∂^e c(q)> = e!/(p-q)^(e+1); reverse also with Wick order
                    pair=m.factorial(e)/(p-q)**(e+1)
                    if j<i:pair=-pair
                    ans+=(-1)**(abs(i-j)-1)*pair*bc([r for l,r in enumerate(seq) if l not in (i,j)])
            return ans
    assert len(seq)==3
    # fixed global c-zero-mode convention
    return m.det(m.matrix([[1 if d==0 else 0 for _,p,d in seq],
                  [p if d==0 else 1 for _,p,d in seq],
                  [p*p if d==0 else 2*p for _,p,d in seq]]))
def et(seq):
    if not seq:return m.mpf(1)
    s,p,d=seq[0]
    ans=0
    for j,(s2,q,e) in enumerate(seq[1:],1):
        if s==s2:continue
        if s=='e':
            pair=m.factorial(e)/(p-q)**(e+1)
        else:
            pair=-m.factorial(d)/(q-p)**(d+1)
        ans+=(-1)**(j-1)*pair*et(seq[1:j]+seq[j+1:])
    return ans
def wk(seq):
    bcs=[r for r in seq if r[0] in ('b','c')]
    ex=[r for r in seq if r[0] not in ('b','c')]
    sg=(-1)**sum(l<j and s[0] not in ('b','c') and q[0] in ('b','c') for l,s in enumerate(seq) for j,q in enumerate(seq))
    return sg*bc(bcs)*et(ex)
def state(label,p):
    if label=='E':return [op('c',p),op('c',p,1),op('x',p,1)]
    if label=='Z':return [op('c',p),op('e',p)]
    if label=='Y':return [op('c',p),op('x',p,1)]
    if label=='H':return [op('c',p),op('c',p,1),op('e',p)]
    raise ValueError(label)
pair=[('E','Z'),('Z','E'),('Y','H'),('H','Y')]
norm={p:wk(state(p[0],u)+state(p[1],v)) for p in pair}
assert norm=={('E','Z'):1,('Z','E'):1,('Y','H'):-1,('H','Y'):-1}
par={'E':-1,'Z':1,'Y':1,'H':-1}
weight={p:par[p[0]]/norm[p] for p in pair}
assert list(weight.values())==[-1,1,-1,1]
def ph(ps):return m.fprod((p-q)**(-r*s) for i,(p,r) in enumerate(ps) for q,s in ps[i+1:])
def val(pair,c,vertical=True,jpos=z):
    y=m.conj(jpos)
    p,q=pair
    ps=[(x,-1),(u,-2 if p in ('E','Y') else 0),(v,-2 if q in ('E','Y') else 0),(t,m.mpf('-.5')),(jpos,m.mpf('-.5')),(y,-2)]
    assert sum(v for _,v in ps)==-6
    # vertical: restore cχ, retain ∂ξ Yclosed, replace moving X→ξ
    def fn(e,f):
        aa,bb=a+e,b+f
        seq=([op('c',x)] if vertical else [])+state(p,u)+state(q,v)+[op('c',t),op('x',y,1),op('e',a+2*e),op('b',aa),op('e',b+2*f),op('b',bb)]
        if vertical:seq.append(op('x',c,0 if vertical==1 else 1))
        else:seq.extend([op('c',c),op('x',c,1)])
        return ph(ps+[(aa,2),(bb,2)])*wk(seq)
    return m.diff(lambda e:m.diff(lambda f:fn(e,f),0),0)/16
# common spin factor J,λ,χ: exponents −1/2 from each normal ψ/current,
# and normal λ/J dot −1/4 plus dotted −1/2 => −3/4.
def spin(jpos=z):return (x-t)**m.mpf('-.5')*(x-jpos)**m.mpf('-.5')*(t-jpos)**m.mpf('-.75')
c0,c1=m.mpf(6),m.mpf(7)
for p in pair:
    edge=(val(p,c1)-val(p,c0))*spin()
    print(p,'BPZ',norm[p],'signed trace weight',weight[p],'vertical',m.nstr(edge,16))
    assert abs(m.diff(lambda c:val(p,c),m.mpf('6.5'))-val(p,m.mpf('6.5'),2))<m.mpf('1e-30')*max(1,abs(val(p,m.mpf('6.5'),2)))
total=lambda j:sum(weight[p]*(val(p,c1,True,j)-val(p,c0,True,j)) for p in pair)*spin(j)
print('raw quartet',m.nstr(total(z),16),'reflected',m.nstr(total(yp),16))
assert abs(total(z))>m.mpf('1e-10')
# Compact finite base-box vertical face with same orientation convention.
def box(n):
    xx,ww=m.gauss_quadrature(n,'legendre'); h=m.mpf('.002')
    def f(q):return total(q)-total(m.conj(q))
    return h*h*sum(ww[i]*ww[j]*f(z+h*(xx[i]+1j*xx[j])) for i in range(n) for j in range(n))
B3=box(3);B5=box(5)
assert abs(B3-B5)<m.mpf('1e-11')*abs(B5)
print('finite reflected-difference raw quartet box',m.nstr(B5,16))
