from layered import *
s=1/3; rng=np.random.default_rng(5); best=(0,);b2=(0,)
thc=0.7922139175609004
def vend(th): x,u,w=linear(th,s); return math.exp(2*x)*u[0],w
for i in range(4000):
    # one soft layer in a shell: eps(p) with 3 layers
    e=np.sort(rng.random(2)); edges=np.array([0,e[0],e[1],1.]); k=np.array([3.,3*(1+rng.exponential(1)*(rng.random()<.8)),3.]); jump=np.zeros(3); 
    if rng.random()<.5: jump[1]=rng.exponential(1.)
    es=rng.uniform(.3,3)
    r=run((edges,k,jump,es),s)
    if r is None or r[2]!='y': continue
    C=math.exp(2*r[1][0])*r[1][1][0]; v,w=vend(r[3])
    d=C-v
    if d>best[0]: best=(d,C,v,'surface' if w==0 else 'X=0 inside',r[3]/s,edges,k,jump,es)
print('stable star more compact than the endpoint of the linear star with the same central ratio:',best)
