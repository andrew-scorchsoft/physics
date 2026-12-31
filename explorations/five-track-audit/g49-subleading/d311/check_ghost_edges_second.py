import mpmath as mp
mp.mp.dps=40
M=mp.matrix

def mob(a,b,c,d): return M([[a,b],[c,d]])
def z0(m): return m[0,1]/m[1,1] if m[1,1] else mp.inf

def scale(m):
    if m[1,1]:
        a=mp.det(m)/m[1,1]**2
        c=m[1,0]/m[1,1]
    else:
        a=-mp.det(m)/m[0,1]**2
        c=m[0,0]/m[0,1]
    return a,c

def norm(A,I,S):
    if S==mp.inf:return mob(1,-A,0,I-A)
    if A==mp.inf:return mob(0,I-S,1,-S)
    if I==mp.inf:return mob(1,-A,1,-S)
    return mob(I-S,-A*(I-S),I-A,-S*(I-A))

def fixture(alpha):
    c0=mob(2,0,1,2*alpha); c1=mob(1,2*alpha,-1,2*alpha); ci=mob(1,-2*alpha,2,0)
    glue=mob(1/alpha,-1/(2*alpha),0,1)
    left=[c0*glue*c0,c0*glue*c1,c1,ci]
    n=norm(z0(left[0]),z0(left[2]),z0(left[3])); left=[n*c for c in left]
    e=z0(left[1]); r=mob(-1,1,0,1); rw=mob(-1,0,0,1)
    right=[r*left[i]*rw for i in [2,1,0,3]]
    base=lambda m:[m/alpha,m*(1-m)/alpha,(1-m)/alpha,-1/alpha]
    L=[scale(c) for c in left]; R=[scale(c) for c in right]
    Lrat=[L[i][0]/base(e)[i] for i in range(4)]; Rrat=[R[i][0]/base(1-e)[i] for i in range(4)]
    def maps(m):
        u=(m-e)/(1-2*e); ba=base(m); out=[]
        for i,z in enumerate([0,m,1,mp.inf]):
            a=ba[i]*((1-u)*Lrat[i]+u*Rrat[i]); c=(1-u)*L[i][1]+u*R[i][1]
            out.append(mob(z*c+a,z,c,1) if z!=mp.inf else mob(c,1,a,0))
        return out
    # pair of adjacent punctures, and cyclic order for outer vertex's four fixed positions
    edges=[(('A','x'),['N','y','I','s'],-1),(('x','y'),['A','N','I','s'],1),
           (('y','I'),['A','x','N','s'],-1),(('I','s'),['A','x','y','N'],1),
           (('s','A'),['x','y','I','N'],1)]
    def values(m,pair,order):
        p=dict(zip(order,maps(m))); node=p.pop('N'); p[pair[0]]=node*glue*c0; p[pair[1]]=node*glue*c1
        n=norm(z0(p['A']),z0(p['I']),z0(p['s'])); p={k:n*v for k,v in p.items()}
        return z0(p['x']),z0(p['y']),mp.log(abs(-mp.det(p['s'])/p['s'][0,1]**2))
    vals=[]
    for pair,order,sgn in edges:
        def jf(m):
            x,y,loga=values(m,pair,order)
            # use finite mpmath differentiation of each component
            dy=mp.diff(lambda mm:values(mm,pair,order)[1],m)
            da=mp.diff(lambda mm:values(mm,pair,order)[2],m)
            return ((1-y)*da-dy)/(x-y)
        v=sgn*mp.quad(jf,[e,mp.sqrt(e),mp.mpf('.5'),1-mp.sqrt(e),1-e])
        vals.append(v)
    return e,vals

if __name__=='__main__':
    for A in [mp.mpf(3),mp.mpf(6),mp.mpf(12)]:
        e,v=fixture(A)
        print('alpha',A,'epsilon',mp.nstr(e,12),'edges',*[mp.nstr(x,12) for x in v],'sum',mp.nstr(sum(v),12),'sum+0.5log eps',mp.nstr(sum(v)+mp.log(e)/2,12),flush=True)
