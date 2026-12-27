from thr import *
import glob
# limits from the tail of each run: three-point exponential extrapolation in ln(lapse) (power law in lapse), several triples
def lim(L,y):
    from scipy.optimize import brentq
    f=lambda g:(y[2]-y[1])*(np.exp(-g*L[0])-np.exp(-g*L[1]))-(y[1]-y[0])*(np.exp(-g*L[1])-np.exp(-g*L[2])); g=brentq(f,.005,3); return y[2]+(y[2]-y[1])/(np.exp(g*(L[2]-L[1]))-1),g
if __name__=='__main__':
    for grp in sys.argv[1:]:
        fs=sum([sorted(glob.glob('s_%s_*.npz'%t)) for t in grp.split(',')],[]); G=[]
        for f in fs[-9:]:
            try: G.append(flat(f))
            except Exception as e: print(f,e)
        G=[g for i,g in enumerate(G) if i==0 or g['lmin']<.8*G[i-1]['lmin']]
        L=-np.log([g['lmin'] for g in G]); g=G[-1]; out=[]
        for k in range(len(G)-2):
            try: out.append((lim(L[k:k+3],[x['r'] for x in G[k:k+3]]),lim(L[k:k+3],[x['a'] for x in G[k:k+3]])))
            except Exception: out.append(None)
        print(grp,'nc',g['nc'],'last a %.5f r %.5f lmin %.1e pol %.4f eq %.4f slope %.1e width %.1f r* %.4f'%(g['a'],g['r'],g['lmin'],g['pol'],g['eq'],g['slope'],g['w1'],g['rs'])); print('   r lim (gam):',' '.join('%.5f(%.2f)'%x[0] if x else '-' for x in out)); print('   a lim (gam):',' '.join('%.5f(%.2f)'%x[1] if x else '-' for x in out),flush=True)
