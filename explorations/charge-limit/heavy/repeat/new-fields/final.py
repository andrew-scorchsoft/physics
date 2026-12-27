import glob,re
from thr import *
from meas import meas
from scipy.interpolate import CubicSpline as CS
import contextlib,io
def node(P,u): q=u[:-1,:,6]; av=q@(P.wt/2); return av.min()*av.max()<0, min(abs(q.min()),abs(q.max()))/max(abs(q.min()),abs(q.max())) if q.min()*q.max()<0 else 0.
def rowof(f):
    P,u,a,q2,z=load(f); m=meas(f); 
    try: g=flat(f)
    except Exception: g=dict(r=np.nan,pol=np.nan,eq=np.nan,w1=np.nan)
    return dict(f=f,a=a,red=m['red'],r=g['r'],pol=g['pol'],eq=g['eq'],w=g['w1'],K=m['Kmax'],K0=m['K0'],phi0=m['phi0'],p20=m['p20'],node=node(P,u),xi=m['xi2'],nc=P.nc)
R={}
for n,pats in ((6,['s_A6_*.npz','s_B6_*.npz']),(12,['s_A12_*.npz','s_B12_*.npz'])):
    fs=[f for p in pats for f in sorted(glob.glob(p)) if f not in('s_B6_000.npz','s_B12_000.npz')]; R[n]=[rowof(f) for f in fs]
    print('n',n)
    for x in R[n]: print('%-13s a %.4f red %.2e r %.4f pol %.4f eq %.4f w %.1f K %.1f K0 %.2f phi0 %.4f p %.3f node %s'%(x['f'][2:-4],x['a'],x['red'],x['r'],x['pol'],x['eq'],x['w'],x['K'],x['K0'],x['phi0'],x['p20'],x['node']))
    y=[x for x in R[n] if x['red']<1e-6]; L=np.array([-np.log(x['red']) for x in y]); 
    print(' at target redshifts (interpolated on the coarse run)')
    for t in (1e-8,1e-10,3e-12,1e-13,3e-14,1e-15):
        l=-np.log(t); print('  %.0e '%t, ' '.join('%s %.4f'%(k,float(CS(L,[x[k] for x in y])(l))) for k in ('a','r','pol','eq','K')),'da/dln %.4f'%float(CS(L,[x['a'] for x in y])(l,1)),'(outside)' if l>L[-1] else '')
print('grids'); 
for f in sorted(glob.glob('s_M6_*.npz')+glob.glob('s_M12_*.npz')):
    i=f[3:-8]; c='s_B'+i+'.npz'; l='s_LB'+i+'_000.npz'
    for x in (rowof(l) if glob.glob(l) else None,rowof(c),rowof(f)):
        if x: print('%-15s nc%d a %.4f red %.3e r %.4f pol %.4f eq %.4f K %.1f K0 %.2f node %s xi2 %.0e'%(x['f'][2:-4],x['nc'],x['a'],x['red'],x['r'],x['pol'],x['eq'],x['K'],x['K0'],x['node'],x['xi']))
