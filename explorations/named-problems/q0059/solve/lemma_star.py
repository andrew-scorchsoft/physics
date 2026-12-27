"""The most dangerous patterns found: one 'spare' bottom sits below every middle of c-1 clean groups of size u. Margin must fall below 0 for large s."""
from lemma_ineq import *
for c in (2,3,4):
    for s in (8,12,16,24,32,48):
        r=[]
        for be in (0.35,0.41,0.45,0.53):
            z,f=setup(be,c,0); h=lambda u:abs(sum(comb(u,t)*z**t*(f[min(t,4)]-1) for t in range(4))+(1+z)**u)
            mu=(log(h(s+1))-log(h(s-1)))/2; ll=max(log(max(h(u),1e-300))-mu*u for u in range(40*s))
            r.append(max(margin({(1<<(c-1))|(1<<y):u for y in range(c-1)},z,f,c,s,ll,mu) for u in range(s//2,2*s+1,1+(c>3)*2)))
        print("c=%d s=%d margins at beta/pi .35 .41 .45 .53:"%(c,s),*["%.3f"%x for x in r],flush=True)
