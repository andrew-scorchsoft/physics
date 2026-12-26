from flow import *
for g,b in [(2**-.5,1.93),(2**-.5,1.942),(2**-.5,1.955),(.606,2.057)]:
    s=2-np.sqrt(4-(12*g*g-2*b));M=dict(n=3,s=s,U=coshU(3,g,s),K=one)
    r=[(row(M,p),p) for p in np.linspace(1,9,41)]
    o,p=min(r,key=lambda x:x[0]['cs2']);print(g,b,s,'min cs2',o['cs2'],'at',p,o['vB2'],o['U'],'maxneg',max(x[0]['neg'] for x in r))
