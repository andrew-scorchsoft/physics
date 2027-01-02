from eng import *
import pickle
out,ev,od=pickle.load(open('A.pkl','rb')); B,D=out[12]; GR=basis.GR
def tag(t,p): return {(t,)+k:v for k,v in p.items()}
def test(violf,idx=None,lab=''):
    idx=idx if idx is not None else range(len(B[0]))
    kR=len(idx)-rk([{**tag('d',D[0][i]),**tag('v',violf(B[0][i][1]))} for i in idx])
    im=[p for p in D[-1] if p]; 
    imR=rk(im)-rk([violf(p) for p in im])
    KR=len(B[-1])-rk([violf(p) for s,p in B[-1]])
    # image of K obeying rule
    rows=[{**tag('v',violf(p)),**tag('d',dp)} for (s,p),dp in zip(B[-1],D[-1])]
    dR=rk(rows)-rk([violf(p) for s,p in B[-1]])
    print(lab,': closed&rule',kR,' exact&rule',imR,' classes obeying rule',kR-imR,'| K obeying rule',KR,' d(K rule) dim',dR,flush=True)
    return kR-imR
vt={}
def mk(pred):
    def f(p): return {m:c for m,c in subst(p,TRUE).items() if pred(nm(m))}
    return f
N_=lambda n:any(isnd(x) for x in n)
r=test(viol,lab='disk rule (claim C)'); assert r==0
r2=test(mk(lambda n:'g' not in n and any(x[0]=='F' for x in n) and not N_(n)),lab='rule for F only')
r3=test(mk(lambda n:any(issrc(x) for x in n) and not N_(n)),lab='rule, also at g^0')
r4=test(mk(lambda n:'g' not in n and any(issrc(x) for x in n) and not N_(n) and not any(x[0] in 'xlc' or x[:2] in('xs','ls','cs') for x in n)),lab='forbid only pure-source terms')
r5=test(mk(lambda n:'g' not in n and sum(x[0]=='F' for x in n)>=2 and not N_(n)),lab='forbid only F^2+ without ND')
r6=test(mk(lambda n:'g' not in n and any(issrc(x) for x in n) and not N_(n) and (sum(x[0]=='F' for x in n)!=2 or len(n)!=4 )),lab='rule but x x F F allowed')
