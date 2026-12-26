"""Referee 2: at s=1/3 and n_t=1, a genuine separate second branch holding 1.4 suns, for each model. Checked with finite differences and independent.star2."""
from referee2_lowcheck import *
if __name__=='__main__':
    from caps import nuclear,RHOS; from independent import star2
    for m,x in (('SLy',.538),('AP4',.532),('MPA1',.538),('MS1',.61),('WFF1',.522)):
        E,de,q=tab(m,1.,1/3,x)
        p,e=nuclear(m,RHOS,400); X=np.append(e[:-1],e[-1]+de); K=np.append(np.diff(e)/np.diff(p),3.)
        S=lambda f:star2(p,X,K,p[-1]*f,1e-11); b=star2(p[:-1],e[:-1],np.diff(e)/np.diff(p),p[-1],1e-11)['M']*MU
        g=np.geomspace(1.0003,900,130); M=[S(f)['M']*MU for f in g]; f=brentq(lambda f:S(f)['M']*MU-1.4,2,300)
        print('   independent.py: jump star %.5f, least just beyond %.5f, top %.4f, Lam(1.4) %.1f'%(b,min(M[:45]),max(M),S(f)['L']),flush=True)
