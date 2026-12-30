"""How functional III was found: one functional for every coupling and mass ratio, by cutting planes. Usage: python3 find.py T s0 log. Takes about ten seconds.
Positivity is imposed with the first-order crossing penalty of refb_finite.py (another agent's code), then tested here with exact crossing."""
import os,sys,numpy as np;from scipy.optimize import linprog;import functional as F
sys.path.append(os.path.join(os.path.dirname(os.path.abspath(__file__)),'../../../explorations/go-for-gold/massive'));import refb_finite as RF
def solve(T,s0,log,slack=.04,rounds=40):
    G,LL,M,_,nrm=RF.table(T,s0);n=F.n;lv=lambda y1,b:F.low(T,y1,log,b,s0)[0];vb=F.low(T,0.,log,0.,s0)[1];g=(lv(0,1)+lv(0,-1))/2-lv(0,0)
    LV=[lv(y1,b) for y1 in(-1,-.5,0) for b in(-3,-1,0,1,3)];pen=np.zeros(len(G));act=np.zeros(len(G),bool);act[::7]=True;c=np.append(np.zeros(n),1)
    for _ in range(rounds):
        while True:           # smallest possible value of the largest action
            Au=np.vstack([np.hstack([-G[act],np.zeros((act.sum(),1))]),np.hstack([np.array(LV),-np.ones((len(LV),1))]),np.append(g,0)[None]])
            r=linprog(c,A_ub=Au,b_ub=np.concatenate([-(pen+slack)[act],np.zeros(len(LV)),[-1e-3]]),A_eq=np.array([np.append(nrm,0),np.append(vb,0)]),b_eq=[1,0],bounds=[(-1e5,1e5)]*n+[(-50,50)],method='highs')
            if r.status: raise SystemExit("no functional found")
            y=r.x[:n];w=F.worst(y,T,s0,log)
            if not np.isfinite(w[0]) or w[0]<r.fun+2e-3: break
            LV.append(lv(2*w[1]-1,w[2]))
        lk=RF.leak(LL,M,y);bad=G@y-lk<0
        if not bad.any(): break
        pen=np.where(act|bad,np.maximum(.5*pen,lk*1.02),pen);act|=bad
    return y,w
if __name__=="__main__":
    T,s0,log=[float(z) for z in sys.argv[1:]] or [450.,900.,140.];y,w=solve(T,s0,log)
    print("largest action %.4f at x=%.2f, beta_-=%.2f"%w,"| least eigenvalue with exact crossing: %.1e"%min(F.least(F.Block(s0*k,T,s0,dense=.6),y)[0] for k in(1.,1.02,1.1,1.5,3.5,25.)));print(y.reshape(7,F.K).tolist())
