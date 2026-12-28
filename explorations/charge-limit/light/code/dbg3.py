import light; from light import *
wf=float(sys.argv[1]); WF[6]=wf
b=Br.load('sol/p12b_k002.pkl','x','q'); b.tangent(-1); g=b.g; tU,tl=b.tan; nn=b.nn(); P0=b.g.ax(b.U)[:,6].max(); dP=g.ax(tU)[:,6].max(); print('tl',tl,'dPhimax/h',dP)
for d in map(float,sys.argv[2:]):
    h=d/dP; q0=g.q; l0=b.lam(); val=(ip(tU,b.U)/nn+tl*l0)+h; print('dPhi',d,'h',h); r=g.solve(ladd(b.U,h*tU),l0+h*tl,con=(tU*WF/nn,tl,val),verb=1,itmax=7); print(r is None, r and g.ax(r[0])[:,6].max()-P0); g.q=q0
