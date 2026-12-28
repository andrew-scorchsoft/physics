from light import *
np.set_printoptions(precision=2,linewidth=170)
b=Br.load('sol/q_a14_k006.pkl','x','q'); 
if len(sys.argv)>2: b.reref()
b.tangent(-1); g=b.g; tU,tl=b.tan; nn=b.nn(); h=float(sys.argv[1]); val=(ip(tU,b.U)/nn+tl*b.lam())+h
U=pred(b.U,tU,None,h); lam=b.lam()+h*tl
for it in range(6):
    g.q=lam*2/SQ; R,X=g.lin(U,b.a); dl=(val-ip(tU,U)/nn-tl*lam-ip(tU,X[0])/nn)/(ip(tU,X[1])/nn+tl); dU=X[0]+dl*X[1]
    from light import rel as RR; rel=np.abs(dU)/(1+np.abs(U)); lr=np.abs(dU[...,LG]/U[...,LG]); st=max(RR(dU,U),.5*lr.max()); i,j,f=np.unravel_index(rel.argmax(),rel.shape); i2,j2,f2=np.unravel_index(lr.argmax(),lr.shape)
    print('it',it,'st %.2e lam %.4f'%(st,lam),'worst y %.3f th %.4f f %d'%(g.y[i],g.th[j],f),'log y %.3f th %.4f f%d %.2e'%(g.y[i2],g.th[j2],LG[f2],lr.max())); print('   U ',U[i,-1],'\n   dU',dU[i,-1],'\n   dU mid',dU[i,-8],flush=True)
    s=min(1,.5/st); U=ladd(U,s*dU); lam+=s*dl
    if st<1e-6: break
