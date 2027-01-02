"""Uses the repository's D367-onshell engine (imported read-only) to test two points about premise (P):
 A. the classification on the cone of rank-one commuting ghosts e_{aA}=s_a t_A, where every gamma^2 closed/open
    compensator (gamma Sigma_a gamma) vanishes identically;
 B. a BV-trivial deformation has zero response only if the gauge-ghost normalisation a(X) is part of the functional.
Exit status nonzero on failure.  No specialist check."""
import sys, io, contextlib
import os
SRC=os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','..','d367-onshell','check_onshell.py')
src=open(SRC).read()
head,tail=src.split("if __name__ == '__main__':")
ns={'__name__':'eng'}
with contextlib.redirect_stdout(io.StringIO()): exec(compile(head,SRC,'exec'),ns)
# definitions that live inside the main block
block=tail.split("# ---------- extended master equation ----------")[1].split("def coh(")[0]
import textwrap
with contextlib.redirect_stdout(io.StringIO()): exec(compile("# ---\n"+textwrap.dedent("    "+block.lstrip('\n').lstrip()),'ext','exec'),ns)
globals().update({k:v for k,v in ns.items() if not k.startswith('__')})
bad=[]
def ok(name,c,info=''):
    print(('PASS ' if c else 'FAIL ')+name,info)
    if not c: bad.append(name)
ok('leading extended action solves (S,S)=0, Delta S=0 with flux', not bracket(SextF,SextF) and not Delta(SextF))
E=set(bysp['e'])
def cone(p):
    r=defaultdict(int)
    for (b,f),c in p.items():
        es=[i for i in b if i in E]; re=[i for i in b if i not in E]
        aa=sorted(V[i]['lab'][0] for i in es); AA=sorted(V[i]['lab'][1] for i in es)
        k=(tuple(sorted(re+[idx[('e',x,y)] for x,y in zip(aa,AA)])),f); r[k]=(r[k]+c)%P
    return {k:c for k,c in r.items() if c}
def basis(L):
    out=[];piv={}
    for p in L:
        r=dict(p)
        while r:
            k=min(r)
            if k in piv:
                c=r[k]
                for q,d in piv[k].items():
                    t=(r.get(q,0)-c*d)%P
                    if t:r[q]=t
                    else:r.pop(q,None)
            else:
                c=inv(r[k]);piv[k]={q:d*c%P for q,d in r.items()};out.append(p);break
    return out
def coh(w2,pi,withc):
    S_=pi(SextF); c_=var('c')
    sp=lambda w_,gh,par:[p for b,p in bvspace(w_,gh,par)] if w_>=0 else []
    cx=(lambda L:[q for q in (mul(c_,p) for p in L) if q]) if withc else (lambda L:[])
    X=basis([pi(p) for p in sp(w2,0,0)+cx(sp(w2,-1,1))]); K=basis([pi(p) for p in sp(w2,-1,1)+cx(sp(w2,-2,0))])
    Y=basis([pi(p) for p in sp(w2-8,0,0)+cx(sp(w2-8,-1,1))]); KY=basis([pi(p) for p in sp(w2-8,-1,1)])
    s=lambda p:pi(bracket(S_,p))
    dX,tr=[s(p) for p in X],[s(p) for p in K]
    assert not any(s(p) for p in tr)
    ncl=len(X)-span_dim(dX)-span_dim(tr)
    rows=[{**tagvec(d,1),**tagvec(pi(Delta(p)),0)} for d,p in zip(dX,X)]+[tagvec(s(p),0) for p in Y]
    TR=[{**tagvec(b,1),**tagvec(pi(Delta(p)),0)} for b,p in zip(tr,K)]+[tagvec(s(p),0) for p in KY]
    return len(X),len(Y),ncl,len(X)+len(Y)-span_dim(rows)-span_dim(TR)
idn=lambda p:p
if '--cone-only' not in sys.argv:
    r=coh(12,idn,True); print('   full ghosts, c kept:',r); ok('control: full-ghost weight-six classes vanish',r[2]==r[3]==0)
# A.  cone
ggx=[p for b,p in bvspace(8,0,0) if dict(b)['*c']==1]
ok('on the cone the sc = gamma.Sigma.gamma.chi term vanishes identically', all(not cone(p) for p in ggx), len(ggx))
for wc in (False,True):
    r=coh(12,cone,wc); print('   rank-one cone, c %s:'%wc,r); ok('cone: no weight-six class',r[2]==0 and r[3]==0)
r=coh(8,cone,False); print('   rank-one cone, weight four:',r); ok('control: weight-four classes still visible on the cone',r[2]>=3)
# B.  response functional
nB=lambda p:{k:c for k,c in p.items() if not any(V[i]['sp'][0]=='*' or V[i]['sp'] in 'ce' for i in k[0]+k[1])}
def part(p,d): return {k:c for k,c in p.items() if sum(V[i]['sp']=='F' for i in k[0])==d}
def resp(S1,M1):
    y=[0]*4
    for d in (0,1,2):
        a=rows_of(part(S1,d),d,-1) if part(S1,d) else [0]*4
        b=rows_of(part(M1,d),d,0) if part(M1,d) else [0]*4
        y=[(u-x+t)%P for u,x,t in zip(y,a,b)]
    return y
K=[p for b,p in bvspace(12,-1,1)]
sig=[]
for s_ in (1,-1):
    n_=sum(any(resp(nB(bracket(SextF,p)),{k:s_*c%P for k,c in nB(Delta(p)).items()})) for p in K); sig.append(n_)
ok('exactly one sign of Delta makes every c-free trivial deformation have zero body response',sorted(sig)[0]==0 and sorted(sig)[1]>0,sig)
s_=1 if sig[0]==0 else -1
c_=var('c'); cs=var('*c')
r0=rho; x2=pf
for name,f in (('r',r0),('chi^2',x2)):
    R=mul(mul(c_,cs),f)
    S1=bracket(SextF,R); M1={k:s_*c%P for k,c in Delta(R).items()}
    body=resp(nB(S1),nB(M1)); 
    # read a1 from the c-linear row: S1 ∋ a1 * G, G=c sum q phi phi*
    diff=None
    for sg in (1,-1):
        rest=lin((1,S1),(-sg,mul(f,G)))
        if not any(any(V[i]['sp']=='c' for i in k[1]) and not any(V[i]['sp']=='*c' for i in k[0]) for k in rest) : diff=sg
    ya=resp({}, {k:(diff or 0)*c%P for k,c in f.items()})
    print('   ghost rescaling by %-6s body rows'%name,[str(frac(t)) for t in body[:3]],' a-row',[str(frac(t)) for t in ya[:3]])
    ok('body integral alone is not invariant under ghost rescaling by '+name, any(body))
    ok('body times a(X) is invariant', diff is not None and not any((u+v_)%P for u,v_ in zip(body,ya)))
sys.exit(1 if bad else 0)
