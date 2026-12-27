import sys; sys.path.insert(0,'../x')
from sv import *
from scipy.interpolate import make_interp_spline
def chk(f,verb=True):
    """peak K on the axis by spline, location z; true-solution, node and source checks"""
    P,u,a,q2=load(f); z=np.load(f); P.ref=np.ascontiguousarray(z['ref']); d=P.diag(u,q2); I=slice(3,-3); K=d['K']; sp=make_interp_spline(P.s[I],np.log(K[I][:,-1]),k=5); x=np.linspace(P.s[I][0],P.s[I][-1],60001); y=sp(x); j=y.argmax(); Kp,zp=np.exp(y[j]),np.exp(x[j]); offax=K[I][:,:-1].max()
    # residual of the full equation set on the grid with the DeTurck term
    R,_,_=P.pt(u,q2); res=np.abs(R[2:-2,1:]).max()
    # trace of Einstein equations with the true Ricci scalar: Ric +12 -4|Dphi|^2 - 8 m2 phi^2 =0
    m2=P.Dl*(P.Dl-3); ph=u[...,6]*np.exp(lnP(P,P.s))[:,None]*P.w[None]**P.Dl; ps=P.D1@ph; pw=ph@P.Dw.T; W=d['W'][:-1]
    # metric components in (s,w) from diag: gss,gsw,gww
    g=[d[k][:,:-1] for k in ('gss','gsw','gww')]; det=g[0]*g[2]-g[1]**2; ps,pw,p=ps[:,1:],pw[:,1:],ph[:,1:]; grad=(g[2]*ps**2-2*g[1]*ps*pw+g[0]*pw**2)/det; D2=grad+q2*d['A'][:,:-1]**2*p**2/d['gtt'][:,:-1]
    dif=np.abs(p)-np.abs(d['phi'][:,:-1]); tr=(d['Ric'][:,:-1]+12-4*D2-8*m2*p**2); trr=np.abs(tr[I])/(np.sqrt(K[I][:,:-1]))
    # scalar: nodes and source. phi/z^2 regular at the boundary; fit phi=J z+O z^2 in the first few w-nodes at each s near the core
    sg=u[2:-2,:,6]; V=np.polynomial.chebyshev.chebvander(2*P.x-1,P.nw-1); tail=np.abs(np.linalg.solve(V,u[:,:,6].T))[-3:].max()/np.abs(u[...,6]).max()
    k=np.abs(P.s-np.log(zp)).argmin(); w=P.w[1:8]; zz=w*np.exp(P.s[k]); c=np.linalg.lstsq(np.stack([zz**n for n in range(1,6)],1)/zz[:,None],ph[k,1:8]/zz,rcond=None)[0]
    o=dict(a=a,q=np.sqrt(q2)/P.Dl,K=Kp,z=zp,offax=offax,xi2=np.abs(d['xi2'][I]).max(),res=res,tr=trr.max(),phidef=np.abs(dif).max(),node=sg.min()/sg.max(),J=c[0]/c[1],tail=tail,nw=P.nw,ns=P.ns,phi=np.abs(d['phi'][I]).max())
    if verb: print('%-20s a %.3f q %.5f | K axis peak %.6g at z %.4f, off axis max %.5g | xi2 %.1e resid %.1e trace %.1e | u6 min/max %.2e, J/O %.1e, tail %.0e | phi %.4f grid %dx%d'%(f[4:-4],a,o['q'],Kp,zp,offax,o['xi2'],res,o['tr'],o['node'],o['J'],tail,o['phi'],P.nw,P.ns),flush=True)
    return o
if __name__=='__main__':
    for f in sys.argv[1:]: chk(f)
