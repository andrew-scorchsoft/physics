# homo.py src n0 n1 a1 name : carry a hairy solution at q_W from edge field n0 to n1 (NPROF must equal n0), ending at amplitude a1
import light; from light import *
from remap import orth,shear
src,n0,n1,a1,name=sys.argv[1],float(sys.argv[2]),float(sys.argv[3]),float(sys.argv[4]),sys.argv[5]
NY=int(os.environ.get('NY',104)); NT=int(os.environ.get('NT',40)); b=Br.load(src,name); b.name=name; aa=b.a; n=n0; dn=.25*np.sign(n1-n0); Up=None
while abs(n-n1)>1e-12:
    m=n+np.sign(n1-n)*min(abs(dn),abs(n1-n)); a=aa+(a1-aa)*(m-n0)/(n1-n0); light.NN=m; g=b.g; h=mk(g.ny,g.nt,g.al,g.par,g.De,g.q); h.mode=g.mode; h.a0=g.a0; h.setref(g.Ur)
    V=b.U.copy(); D=h.dbc(a)-g.dbc(b.a); A=V[...,5].copy()
    r=None
    # predictor: linear response to the change of boundary data
    s=np.where(np.abs(g.dbc(b.a)[1:-1,0,5])>1e-13,h.dbc(a)[1:-1,0,5]/np.maximum(np.abs(g.dbc(b.a)[1:-1,0,5]),1e-300),1.); W=V.copy(); W[1:-1,0,5]=h.dbc(a)[1:-1,0,5]; 
    for guess in ('scaled','plain'):
        W2=V.copy() if guess=='plain' else W.copy()
        if guess=='scaled': f=np.exp(-np.linspace(0,1,g.nt)[None,:]*3); W2[1:-1,:,5]=V[1:-1,:,5]*(1+(np.clip(s,.2,5)[:,None]-1)*f)
        W2[:,0]=h.dbc(a)[:,0]; W2[0]=h.dbc(a)[0]; W2[-1]=h.dbc(a)[-1]; r=h.solve(W2,a,itmax=14)
        if r is not None: break
    if r is None: dn/=2; light.NN=n; print('halve',n,dn,flush=True); assert abs(dn)>.01; continue
    b.g=h; b.U,b.a=r[0],a; n=m; b.d=None; d=b.rec('n %.3f'%n)
    ok=orth(b,ny=NY,nt=NT,fac=FAC) if shear(b)>SHM else fitgrid(b,NY,NT)
    if ok is None: b.reref()
    if abs(dn)<.5: dn*=1.3
b.tangent(); b.rec('done'); b.save('k000')
