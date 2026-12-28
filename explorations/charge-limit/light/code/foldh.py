# turning points by cubic Hermite in arclength: each step gives lam and dlam/ds at both ends
import json,sys,numpy as np
def folds(f,var):
    L=[json.loads(l) for l in open(f)]; out=[]; prev=None
    for d in L:
        if prev and d['k']==prev['k']+1 and isinstance(d['h'],str) and d['h'].startswith('h '):
            h=float(d['h'][2:]); sc=100. if var=='rq' else 1.; l0,l1=prev[var]*sc,d[var]*sc; t0,t1=prev['tl'],d['tl']
            if t0*t1<0:
                s=np.linspace(0,1,4001); H=(2*s**3-3*s**2+1)*l0+(s**3-2*s**2+s)*h*t0+(3*s**2-2*s**3)*l1+(s**3-s**2)*h*t1; dH=t0+(0)*s; j=H.argmin() if t0<0 else H.argmax(); chk=(l1-l0)/h/((t0+t1)/2) if abs(t0+t1)>1e-9 else 0
                K=np.exp(np.interp(s[j],[0,1],np.log([prev['Kmax'],d['Kmax']]))); P=np.interp(s[j],[0,1],[prev['Phimax'],d['Phimax']])
                out.append(dict(val=H[j]/sc,K=K,Phi=P,s=s[j],lo=l0/sc,hi=l1/sc,other=d['a'] if var=='rq' else d['rq'],xi=(prev['xi2b'] if 'xi2b' in prev else prev['xi2'],d.get('xi2b',d['xi2'])),ny=d['ny'],nt=d['nt'],Kend=d['Kmax']))
        prev=d
    return out
if __name__=='__main__':
    for f in sys.argv[2:]:
        for o in folds(f,sys.argv[1]): print('%-10s %s_fold=%.5f at %.4f  K %.3g Phi %.4f grid %dx%d xi2 %.0e,%.0e (step ends %.5f %.5f, K after %.3g)'%(f,sys.argv[1],o['val'],o['other'],o['K'],o['Phi'],o['ny'],o['nt'],*o['xi'],o['lo'],o['hi'],o['Kend']))
