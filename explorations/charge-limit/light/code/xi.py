from light import *; from res import err
f,ny,nt,al,wf,A,lp=sys.argv[1],*map(float,sys.argv[2:8]); import hair
b=Br.load(f,'x','q'); y0,w,A0=kpar(b); b.regrid(int(ny),int(nt),al,(y0,w*wf,A or A0)); g=b.g
for it in range(3):
    _,d=g.F(b.U,b.a); x=np.abs(d['xi2']).reshape(g.ny-2,g.nt-1); K=kret(d).reshape(x.shape); m=x.max(1); print('Phi',b.d,'K',K.max(),'xi2',x.max()); I=np.argsort(-m)[:1]; 
    for i in list(I)+list(range(8,g.ny-2,12)): print('  y %.3f th %.4f xi2 %.1e'%(g.y[i+1],g.th[1+x[i].argmax()],m[i]))
    b.reref()
