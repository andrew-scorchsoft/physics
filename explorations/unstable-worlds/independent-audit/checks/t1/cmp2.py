from transfer import *
o=np.ones(3)
def simp(name,a,b):
    a=np.array(a);b=np.array(b);x=b/a;e3=a.prod()
    if name=='triangle': return dict(tau=74-100*a,p=-1+3*a*a,s=-5*d(x)-11*x*d(a)+12*d(b)-24*a*d(b),dl=-7*x.sum())
    return dict(tau=40+605*e3/a,p=-4+7*a+e3/a**2,s=-9*d(x)+40*d(a*b)+10*a*d(x)+26*b*d(a),dl=-51*(a*b).sum()-12*x.sum())
for f,tr in (('b1/trialq.json',trial),('simpleq.json',simp)):
    T=json.load(open(f))
    for name,(lo,hi) in {'triangle':(29.14,67.99),'boomerang':(2.001,6.864)}.items():
        n,dn=[[Fr(c) for c in l] for l in T[name]];w=[]
        for m in np.linspace(lo,hi,60):
            m=Fr(float(m)).limit_denominator(5000);ev=lambda p:sum(c*m**i for i,c in enumerate(p));B=Bg(float(m))
            w.append(abs(B.quot(B.to(vecf(B.a,B.b,**tr(name,B.a,B.b))))/float(ev(n)/ev(dn))-1))
        print(f,name,'60 points, worst rel diff %.1e median %.1e'%(max(w),np.median(w)))
