"""Deterministic full-rank audit of Claude D502 bad55bf1.
Pass path to the original five D502 source files (exact commit, not a modified branch).
Default Fraction/Q; --modular independently uses p=2147483629.
"""
import os, sys, types, pathlib, hashlib, time, argparse
from fractions import Fraction
cli=argparse.ArgumentParser();cli.add_argument('source',type=pathlib.Path);cli.add_argument('--modular',action='store_true');arg=cli.parse_args()
MOD=arg.modular; PRIME=2147483629
hashes={
'bv.py':'05b054f4e08b04dab96f6110525ffe3d63161e50c3ae18f29a2da2a254f0d376',
's0.py':'618c11f35579fb76a97c6c37117960b76bf4be1d58de2aa580428d1d45280178',
'enum_bv.py':'1ead993cd6eb60d39ec4a2c5898495dcf9a0a89ad7afab442c8b36e60e258781',
'cohomology.py':'0054a868b2b9951ecb61c846d28b4d224a6ecd258ed2be7a62ac60c9fd5072f1',
'check_flux_multiplet.py':'83e740a18a5e363214a9ac43236d0398cebe6e23056aa5889474e9018d1d8eb9'}
raw={}
for name,h in hashes.items():
 data=(arg.source/name).read_bytes();assert hashlib.sha256(data).hexdigest()==h,name
 raw[name]=data.decode()
os.environ['D3MULT']='2';os.environ.pop('SPECTATOR',None);os.environ['BVP']=str(PRIME)
def adapt(t):return t if MOD else t.replace('%P','')
def load_module(name,text):
 m=types.ModuleType(name);sys.modules[name]=m;exec(compile(text,name+'.py','exec'),m.__dict__);return m
# Only change coefficient field, not any BV/differential/source or monomial formula.
load_module('bv','from fractions import Fraction\n'+adapt(raw['bv.py']))
s0=raw['s0.py'] if MOD else raw['s0.py'].replace('pow(x%P,P-2,P)','1/Fraction(x)')
load_module('s0',adapt(s0));load_module('enum_bv',raw['enum_bv.py'])
c=raw['cohomology.py'];c=c[:c.index('def nullspace(')].replace('import numpy as np, flint, sys','import sys')
co=load_module('cohomology',adapt(c))
from cohomology import *
def field(x):return x%PRIME if MOD else x
def inverse(x):return pow(x,-1,PRIME) if MOD else 1/Fraction(x)

def reduce(v,piv,track=None):
 """Track exact original-column coefficients when requested."""
 v=dict(v)
 while v:
  j=min(v);c=field(v[j])
  if not c:del v[j];continue
  if j not in piv:return j,v,track
  w,r=piv[j]
  for k,a in w.items():
   b=field(v.get(k,0)-c*a)
   if b:v[k]=b
   else:v.pop(k,None)
  if track is not None:
   for k,a in r.items():
    b=field(track.get(k,0)-c*a)
    if b:track[k]=b
    else:track.pop(k,None)
 return None,v,track

def echelon(vs,relations=False):
 piv={};K=[]
 for i,v in enumerate(vs):
  j,w,r=reduce(v,piv,{i:1} if relations else None)
  if j is None:
   if relations:K.append(r)
   continue
  inv=inverse(w[j]);w={k:field(a*inv) for k,a in w.items()}
  if relations:r={k:field(a*inv) for k,a in r.items()}
  assert w[j]==1
  piv[j]=(w,r)
 return piv,K

def combine(bs,r):
 y={}
 for i,a in r.items():y=add_(y,bs[i],a)
 return y

def invariants(content):
 ms=monos(content);assert len(ms)==len(set(ms))
 cols=[{(oi,k):v for oi,o in enumerate(R) for k,v in apply(o,0,m).items()} for m in ms]
 piv,K=echelon(cols,True)
 assert len(piv)+len(K)==len(ms)
 out=[{ms[i]:v for i,v in r.items()} for r in K]
 for x in out:
  for o in R:
   y={}
   for m,c in x.items():y=add_(y,apply(o,0,m),c)
   assert not y
 return out

def space_exact(w2,gh):
 out=[];cs=contents(w2,gh);assert len(cs)==len(set(cs));t=time.monotonic()
 for c in cs:out+=invariants(c)
 print('all invariant basis vectors checked',gh,len(out),'contents',len(cs),'seconds',round(time.monotonic()-t,2),flush=True)
 return out
fsource=raw['check_flux_multiplet.py']
exec(adapt(fsource[fsource.index('ren='):fsource.index('def crank(')]))
# Exact checks even for the source c3 omitted in the original selected-generator test.
for name in B+F:assert not delta(delta(var(name))),name
A=space_exact(12,-1);C=space_exact(12,0);assert (len(A),len(C))==(189,838)
dA=[delta(x) for x in A];dC=[delta(x) for x in C]
for x in dA:assert not delta(x)
print('all generator squares and all 189 image nilpotency checks PASS',flush=True)
# Use literal source shift, but derive each antifield companion sign rather than minimizing forbidden rows.
exec(adapt(fsource[fsource.index("src={'X':"):fsource.index('# the shift of a field')]))
St=true(S0)
for nm in ('X','la','c'):
 for name in fields:
  if name[0]!=nm:continue
  Qs=Qimg[(src[nm],)+name[1:]]
  piece=scal(mul(var(anti[name]),Qs),(-1)**info[name][0])
  assert bracket(piece,var(name))==Qs
  St=add_(St,piece)
assert not any(forbidden(k) for k in St)
print('actual leading absolute action passes predicate with derived X:+, la/c:- signs',flush=True)
def bad_part(x):return {k:v for k,v in true(x).items() if forbidden(k)}
bad=[bad_part(x) for x in C];ba=[bad_part(x) for x in dA]

def direct(AA,CC,DD,BB,BA,label,expected):
 t=time.monotonic();ap,_=echelon(AA,True);cp,kc=echelon(CC,True)
 for a in AA:assert reduce(a,cp)[0] is None
 for rr in kc:assert not combine(DD,rr) and not combine(BB,rr)
 dp,_=echelon(DD)
 cols=[{**{(0,k):v for k,v in d.items()},**{(1,k):v for k,v in b.items()}} for d,b in zip(DD,BB)]
 lp,kl=echelon(cols,True)
 allowed=[combine(CC,r) for r in kl]
 for r,v in zip(kl,allowed):
  assert not combine(DD,r) and not combine(BB,r)
  j,w,certificate=reduce(v,ap,{})
  assert j is None and not w
  # Reduction from v with initial empty relation records -preimage.
  assert not add_(v,combine(AA,certificate))
 ra,rc,rd,rl,rba,rallow=len(ap),len(cp),len(dp),len(lp),len(echelon(BA)[0]),len(echelon(allowed)[0])
 assert rallow==rc-(rl) and ra-rba==rallow
 assert ra+rl-rba==rc
 assert (ra,rc,rd,rl,rba,rallow)==expected
 print(label,'rank image / dim C0 / rank d / rank constraint / rank BA / dim allowed:',expected,flush=True)
 print(label,'unrestricted H0=',rc-rd-ra,'all',len(kl),'lifted kernel vectors explicitly in image; cone redundancies',len(kc),'seconds',round(time.monotonic()-t,2),flush=True)

direct(dA,C,dC,bad,ba,'free',(167,838,669,725,54,113))
exec(adapt(fsource[fsource.index('gix='):fsource.index('sC=')]))
sC=[sg(x) for x in C];sdC=[sg(x) for x in dC];sdA=[sg(x) for x in dA];sbad=[sg(x) for x in bad];sba=[sg(x) for x in ba]
direct(sdA,sC,sdC,sbad,sba,'cone',(164,740,572,626,50,114))
print('FINAL deterministic',f'F_{PRIME}' if MOD else 'characteristic-zero Fraction/Q','both exact restricted-kernel inclusion certificates PASS',flush=True)
