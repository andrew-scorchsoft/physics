from sv import *
P,u,a,q2=load(sys.argv[1]) if 0 else load(__import__('sys').argv[1]); z=np.load(__import__('sys').argv[1]); 
if len(z['ref']): P.ref=z['ref']
d=rep(P,u,a,q2); D=P.diag(u,q2); K=D['K']; i=K[2:-2,-1].argmax()+2; im=np.abs(D['phi'][:,-1]).argmax()
x=D['xi2'][2:-2]; ii,jj=np.unravel_index(x.argmax(),x.shape); print('xi2 max at s',P.s[ii+2],'w',D['W'][jj])
print('axis table: s, Q1 Q2 Q3 Q4 h phi K sqrt(-gtt) dl')
for k in range(0,P.ns,1):
    if -2.5<P.s[k]<3.5: print('%.3f | %s | phi %.4f K %.5g lapse %.4f gll %.4f F2 %.3f xi2 %.1e'%(P.s[k],' '.join('%8.4f'%v for v in u[k,-1,:6]),D['phi'][k,-1],K[k,-1],np.sqrt(-D['gtt'][k,-1]),np.sqrt(D['gss'][k,-1]),D['F2'][k,-1],D['xi2'][k].max()))
th=np.sqrt(2*(1-D['W'][:-1])); print('theta nodes',np.round(th[::-1][:12],3)); print('phi(theta) at peak',np.round(D['phi'][im][::-1][1:13],4)); print('K(theta) at Kpeak',np.round(K[i][::-1][1:13],0)); 
V=np.polynomial.chebyshev.chebvander(2*P.x-1,P.nw-1)
for f in range(7): c=np.abs(np.linalg.solve(V,u[:,:,f].T)); print('cheb tail f%d'%f,'%.1e'%(c[-3:].max()/c.max()),'at s',P.s[c[-3:].max(0).argmax()])
