from remap import *
from res import err
np.set_printoptions(precision=1,linewidth=160)
for fac,nt,al in [(.3,34,None),(.6,34,None),(.6,34,5.),(.8,34,5.)]:
    b=Br.load('sol/q_a17_k004.pkl','tv%g'%(fac),'q'); print(fac,nt,al)
    if al: # force al by monkeypatching
        import remap,light; remap.alfor=lambda b,al=al:al
    ok=orth(b,ny=104,nt=nt,fac=fac); d=b.rec('a'); b.save('o'); print('Phi %.7f shear %.3f'%(d['Phimax'],shear(b)),err(b)[:2],flush=True)
