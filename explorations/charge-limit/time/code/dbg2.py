import sys; sys.argv=['x','v8lo_last.pkl','6','0']
exec(open('star_evo.py').read().split("for a in sys.argv[4:]")[0])
ns,nt=60,24
def go(rt,A,e=.02,dtf=1.,ghost=True):
    W=Wave(ns,nt,bg,Rmin=.1,Rmax=20.,fine=(np.log(1.88),.25,3.),al=3.2); W.rt=rt; X=np.broadcast_to(W.X[:,None],(ns,nt)); TT=np.broadcast_to(W.th,X.shape); c8=np.cos(W.th)**8; W.dt*=dtf
    if not A: W.A=0*W.A
    if not ghost: W.gh*=0
    u=us.ev(X,TT)+0j; p=-1j*W.q*W.A*u
    for k in range(int(1.2/W.dt)): u,p=W.step(u,p,e)
    b=np.abs(u); j=np.unravel_index(b.argmax(),b.shape); print('rt',rt,'A',A,'e',e,'dtf',dtf,'gh',ghost,'max u %.2e at R %.3f th %.3f idx'%(b.max(),W.R[j[0],0],W.th[0,j[1]]),j,'cot-adv: ',W.c['t'][j],flush=True)
go(True,True); go(False,True); go(True,False); go(True,True,e=.1); go(True,True,dtf=.5); go(True,True,ghost=False)
