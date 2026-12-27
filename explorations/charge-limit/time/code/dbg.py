import sys; sys.argv=['x','v8lo_last.pkl','6','0']
exec(open('star_evo.py').read().split("for a in sys.argv[4:]")[0])
for ns,nt in((60,24),(120,48)):
    W=Wave(ns,nt,bg,Rmin=.4,Rmax=20.,fine=(np.log(1.88),.25,3.),al=3.2); W.rt=True; X=np.broadcast_to(W.X[:,None],(ns,nt)); TT=np.broadcast_to(W.th,X.shape); c8=np.cos(W.th)**8
    u=us.ev(X,TT); r=(W.L(u)+(W.q*W.A)**2*u)*c8; b=np.abs(r).copy(); print('worst',b.max(),np.unravel_index(b.argmax(),b.shape)); 
    for i in range(0,ns,ns//12): print('R %.3f'%W.R[i,0],' '.join('%8.1e'%v for v in r[i,::nt//8]),'| phi',' '.join('%7.1e'%v for v in (u*c8)[i,::nt//8]))
