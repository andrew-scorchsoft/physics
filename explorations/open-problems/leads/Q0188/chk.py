import numpy as np, itertools
H=np.array([0,.5])
def th(a,b,O,N=9):
    n=np.arange(-N,N+1); X,Y=np.meshgrid(n+a[0],n+a[1],indexing='ij')
    e=1j*np.pi*(X*X*O[0,0]+2*X*Y*O[0,1]+Y*Y*O[1,1])+2j*np.pi*(X*b[0]+Y*b[1])
    return np.exp(e).sum()
ch=[np.array(c) for c in itertools.product([0,1],repeat=4)]   # (a1,a2,b1,b2) in halves
par=lambda c:(c[0]*c[2]+c[1]*c[3])%2
even=[c for c in ch if par(c)==0]; odd=[c for c in ch if par(c)==1]
sig=lambda k,l:(-1)**int((k[0]*l[2]+k[1]*l[3]-k[2]*l[0]-k[3]*l[1])%2)
key=lambda c:tuple(int(x)%2 for x in c)
def allth(O): return {key(c):th(c[:2]/2,c[2:]/2,O) for c in even}
# even delta = nu1+nu2+nu3 (two complementary triples)
def triples(d):
    return [t for t in itertools.combinations(range(6),3) if key(sum(odd[i] for i in t))==key(d)]
def Xi(T):
    out={}
    for d in even:
        vals=[]
        for t in triples(d):
            r=[k for k in range(6) if k not in t]; s=0
            for i,j in itertools.combinations(t,2):
                p=1
                for k in r:
                    # integer-shift sign irrelevant at 4th power
                    p*=T[key(odd[i]+odd[j]+odd[k])]**4
                s+=sig(odd[i],odd[j])*p
            vals.append(s)
        out[key(d)]=vals[0]; assert abs(vals[0]-vals[1])<1e-8*abs(vals[0])+1e-10
    return out
def block(eps,al,O):
    T=allth(O); X=Xi(T); s=0; m=0
    for d in even:
        e=key(d+eps)
        if par(np.array(e))==1: continue
        t=X[key(d)]*T[key(d)]**2*T[e]**2
        s+=sig(al,d)*t; m+=abs(t)
    return s,m
if __name__=='__main__':
    O=np.array([[.13+1.1j,.21+.17j],[.21+.17j,-.2+1.3j]])
    T=allth(O);X=Xi(T); print('sum Xi th^4',sum(X[k]*T[k]**4 for k in X), 'scale',sum(abs(X[k]*T[k]**4) for k in X))
    eps=np.array([0,0,0,1])
    for a in ch:
        s,m=block(eps,a,O); print(a,'sigma(eps,al)=',sig(eps,a),abs(s)/m)
    for name,a in (('O+ (1,1;g,f)',np.array([0,0,1,0])),('O-',np.array([0,1,0,0]))):
        prev=None
        for t in (.08,.04,.02,.01):
            O=np.array([[1.1j,t*(1+.3j)],[t*(1+.3j),1.3j]]); s,m=block(eps,a,O)
            print(name,t,abs(s),'' if prev is None else np.log2(prev/abs(s)));prev=abs(s)
