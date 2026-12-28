from thr import *
from scipy.interpolate import PchipInterpolator,make_interp_spline
import glob
# reference curve r -> a from Delta=8 (coarse grid), compare other Delta runs and measure exterior peak curvature too
ref=['s_S100a_009.npz','s_S1005a_014.npz','s_S101a_014.npz','s_R102a_009.npz','s_S105a_013.npz','q_U8_1.0700.npz','q_U8_1.0800.npz','q_U8_1.0900.npz','s_D110L_006.npz']+sorted(glob.glob('q_U8b_*.npz'))
R=sorted([(g['r'],g['a'],g['q'],g['pol'],g['eq'],g['lmin']) for g in map(flat,ref)]); r,a=np.array(R)[:,0],np.array(R)[:,1]
for x in R: print('D8 q%.3f r %.5f a %.5f pol %.4f eq %.4f lmin %.0e'%(x[2],x[0],x[1],x[3],x[4],x[5]))
sp=make_interp_spline(r,a,k=3)
for i in range(1,len(r)-1): m=np.arange(len(r))!=i; print('  leave-one-out r %.4f error %.4f'%(r[i],make_interp_spline(r[m],a[m],k=3)(r[i])-a[i]))
for f in sys.argv[1:]:
    g=flat(f); print('%s D%g q%.3f lmin %.0e r %.5f a %.5f | D8 curve %.5f diff %+.5f, as r %+.5f'%(f,g['Dl'],g['q'],g['lmin'],g['r'],g['a'],sp(g['r']),g['a']-sp(g['r']),(g['a']-sp(g['r']))/sp(g['r'],1)))
