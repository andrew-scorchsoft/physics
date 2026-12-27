from track import *
np.set_printoptions(linewidth=200,precision=5)
g,U=load('B1_last.pkl'); rg=lambda g,U: np.tensordot(g.w0,(U[:4,:,0]-U[:4,:,1]),1)
print('b',g.p); print('U',rg(g,U)); print('Ur',rg(g,g.Ur)); print(U[:5,3,:2],g.y[:5])
h,V=rechart(g,U,rh=g.p['rh']*1.15); print('V',rg(h,V)); h,V=rechart(g,g.Ur,rh=g.p['rh']*1.15); print('Vr',rg(h,V))
