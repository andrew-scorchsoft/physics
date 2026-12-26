from layered import *
def Cst(s):
    def fin(th):
        x,u,w=linear(th*s,s); return u[3]/s if w==0 else -1e-3
    lo=.5
    th=brentq(fin,.5,.985,xtol=1e-13); x,u,w=linear((th-1e-11)*s,s); return math.exp(2*x)*u[0]/s,th
L=[(s,)+Cst(s) for s in (4e-4,2e-4,1e-4)]
for s,c,t in L: print(s,c,t,1/(1-t))
(c4,c2,c1)=[l[1] for l in L]; e1=2*c1-c2; e2=2*c2-c4; print('C0',(4*e1-e2)/3 if 0 else e1+(e1-e2)/3, 'slope',(c2-c1)/1e-4,(c4-c2)/2e-4)
