from marg import *
import warnings;warnings.filterwarnings('ignore')
def xBF(r,D): return np.sqrt((1+6*r*r)**2*(.25+D*(D-3)*r*r/(1+6*r*r))/(D*D*r*r*(1+3*r*r)))
S=start(8.)
for r in (1.0,1.05,1.1,1.2,1.35,1.6,2,3):
    s=newgrid(8.,r);s.free=True;S=s.solve(S.interp(s),S.q,0.,'r',r)
    i=S.info();print('r=%.3f x=%.8f xBF=%.8f f(end)=%.2e sl=%.4f dE=%.1e dH=%.1e'%(r,i['x'],xBF(r,8),S.u[3][-1],(S.D1@S.u[3])[-1]/S.u[3][-1]+.5,i['dE'],i['dH']))
    if r in (1.1,1.35,2):
        for L in (1e5,1e15,1e20):
            s=newgrid(8.,r,L=L);s.free=True;Z=s.solve(S.interp(s),S.q,0.,'r',r);i=Z.info() if Z else None
            if Z: print('    L=%.0e x=%.8f f(end)=%.2e sl=%.4f dE=%.1e dH=%.1e phi0=%.8f'%(L,i['x'],Z.u[3][-1],(Z.D1@Z.u[3])[-1]/Z.u[3][-1]+.5,i['dE'],i['dH'],i['phi0']))
