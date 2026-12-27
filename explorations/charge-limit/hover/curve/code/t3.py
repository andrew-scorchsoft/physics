from hv import *
np.set_printoptions(linewidth=170,precision=3,suppress=True)
R=.3
for zh in (.3,.47,.7):
  for N in (10,14):
    G=build(R,N,N); q=guess(G,7.2,muz(zh)); dq,da,_=G.step(q,7.2,muz(zh),R*np.sqrt(1+3*R*R))
    print(zh,N,'da',da)
    for nm in G.names: 
        i=np.abs(dq[nm]).argmax(0); print(nm,dq[nm][i,range(6)], G.els[nm].Y1[i][:3])
