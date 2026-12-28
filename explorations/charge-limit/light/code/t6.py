from remap import *
from res import err
np.set_printoptions(precision=1,linewidth=160)
for ny,nt,al,par in [(104,32,6.5,(.30,.12,1.6)),(104,38,6.5,(.30,.12,1.6)),(104,38,7.3,(.30,.12,1.6)),(130,38,6.5,(.28,.12,1.6))]:
    b=Br.load('sol/q_a17_k004.pkl','tu%d%d%g'%(ny,nt,al),'q'); print(ny,nt,al,orth(b,ny=ny,nt=nt,al=al,par=par)); d=b.rec('a'); b.save('o'); print('Phi %.7f'%d['Phimax'],err(b)[:2]); print(b.reref()); b.rec('b')
