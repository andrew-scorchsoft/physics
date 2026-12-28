# depth (ln lapse) at which the outer scalar solution vanishes, for x=1.12: root of q_min(Ls)=1.12*8
from outer import *
from scipy.optimize import brentq
X=1.12
for fn in sys.argv[1:]:
    G0,q0,a,zh=load(fn); G0.zhv=zh; p=np.sqrt(1+6*G0.R**2); memo={}
    def f(L):
        if L not in memo: memo[L]=qm(G0,q0,L/p,40.)
        return memo[L][0]/8-X
    lo,hi=2.,12.
    while f(hi)>0 and hi<40: lo,hi=hi,hi*1.6
    if f(lo)<0 or f(hi)>0: print(fn,'no bracket',f(lo),f(hi)); continue
    L=brentq(f,lo,hi,xtol=.03); print(f'{fn} R={G0.R:g} a={a:.4f} Ls={L:.2f} ln lapse at zero={memo[min(memo,key=lambda t:abs(t-L))][1]:.3f}',flush=True)
