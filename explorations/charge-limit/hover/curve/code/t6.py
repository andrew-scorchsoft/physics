from hv import *
np.set_printoptions(linewidth=200,precision=4)
for N in (14,18):
    G,q,a,z=load(f'R0.3_N{N}.pkl')
    e=G.els['F2']; w=(1-e.x)/2; j=e.ny-1
    U=q['F2'].reshape(e.nx,e.ny,6)
    print('w',w[-9:]); print('P/w',(U[:,j,5]/w)[-9:]); print('n/w',(U[:,j,0]/w)[-9:]); print('t/w',(U[:,j,1]/w)[-9:])
    e=G.els['T1']; x=(e.x+1)/2; U=q['T1'].reshape(e.nx,e.ny,6); V=q['T2'].reshape(e.nx,e.ny,6)
    print('x',x[:9]); print('t0',U[:9,0,1]); print('tpi',V[:9,-1,1]);print('n',U[:9,0,0]);print('P',U[:9,0,5]);print('Hpp mid',U[:9,-1,1])
