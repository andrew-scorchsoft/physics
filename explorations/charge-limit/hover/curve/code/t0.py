from hv import *
G=build(.5,10,10); print(G.ntot,G.nb,G.kap,G.s1)
q=G.init(); print('flux ref',G.flux(q))
rb,ri=G.residual(q,7.,mu8)
for nm in G.names: print(nm,np.abs(ri[nm]).max(0), G.els[nm].D1.shape)
