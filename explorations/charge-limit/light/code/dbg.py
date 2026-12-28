from light import *
b=Br.load('sol/p12b_k002.pkl','x','q'); b.tangent(-1); g=b.g; tU,tl=b.tan; nn=b.nn()
for h in (.12,.25):
    q0=g.q; l0=b.lam(); val=(ip(tU,b.U)/nn+tl*l0)+h; print('h',h); r=g.solve(ladd(b.U,h*tU),l0+h*tl,con=(tU*WF/nn,tl,val),verb=1,itmax=10); print(r is None); g.q=q0
