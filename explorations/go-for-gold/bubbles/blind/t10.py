# the one apparent mismatch from the first (rho-based) scan, redone with the stable measure
import numpy as np
from gen2 import *
h=np.array([[-48.26185627,-89.45453766,6.67949383,43.79304962],[-49.33269328,-151.1234831,-10.00627349,62.39302623]])
G=np.array([[[.03723293,-.05130781,.02468705,.05838949],[1.32507096,-1.82597746,.87857955,2.07800499]],[[-.57133848,.51025639,.33916975,-.68684287],[.15704893,-.14025875,-.09323063,.18879866]],[[-.89344091,-.64825981,-1.09667406,.12563221],[-1.06963069,-.77609899,-1.31294216,.15040734]]])
X=np.array([[0,0,0],[.02336012,0,0],[-.0037987,.02786008,0]])
# restore exact null rank-one charges and bubble equations lost by printing 8 digits
for a in range(3):
    U,S,W=np.linalg.svd(G[a]); w=W[0]*S[0]; m=np.linalg.norm(w)/2**.5; al,be=np.arctan2(w[1],w[0]),np.arctan2(w[3],w[2]); G[a]=np.outer(U[:,0],[m*np.cos(al),m*np.sin(al),m*np.cos(be),m*np.sin(be)])
hp,N=affine(G,X); h=(hp+(N@(h.ravel()-hp))@N).reshape(2,4)
print('lam',normM(Mmat(h,G,X,frames(G,'DDD'))),'min mu',minmu(h,G,X)[0],'resid',abs(bubble(h,G,X)).max())
