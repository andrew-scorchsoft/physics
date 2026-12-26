# check that the certified tiles cover each sheet (exact coverage of parameter rectangles)
import re,sys
import glob
T={}
if __import__('os').path.exists('out6.txt'): T['6']=(.2707336512,[(0,0,.5),(1,.5,1.6)],1.6,.6,.2595)
if __import__('os').path.exists('out5.txt'): T['5']=(.3540424888,[(0,0,1),(1,1,2.25)],1.8,1.,.32784)
for f in glob.glob("g[01]*.par"):
    q=[float(x) for x in open(f).read().split()]; t=f[:-4]
    if __import__('os').path.exists('out'+t+'.txt'): T[t]=(q[1],[(0,0,q[3]),(1,q[3],q[4])],-(q[2]*q[4]/(1-q[4])),q[2],q[5])
def cov(iv,a,b):
    x=a
    for l,h in sorted(iv):
        if l<=x: x=max(x,h)
    return x>=b
if len(sys.argv)==3:
    case, result = sys.argv[1:]
    if case not in T:
        raise SystemExit(f"Unknown case or missing archived configuration: {case}")
    T = {case: T[case]}
elif len(sys.argv)!=1:
    raise SystemExit("usage: cover.py [case output]")
if not T:
    raise SystemExit("No coverage checks found")
for c,(C0,P,Jv,J0,c1) in sorted(T.items()):
    A=[l.split('| args: ')[1].split() for l in open(result if len(sys.argv)==3 else f'out{c}.txt') if 'CERTIFIED' in l and 'args' in l]; A=[[0.]+[float(q) for q in a[1:]] for a in A]; r=[]
    m=lambda k,s=None:[a for a in A if a[1]==k and (s is None or a[2]==s)]
    one=m(1); r.append(('I',all(a[3]<=C0 and a[4]>=4/9 for a in one) and cov([(a[5],a[6]) for a in one],0,4/3)))
    for s,lo,hi in P: r.append((f'II{s}',any(a[3]<=lo and a[4]>=hi and a[5]<=.1 and a[6]>=3*(C0 if s==0 else c1) for a in m(2,s))))
    r.append(('6',cov([(a[3],a[4]) for a in m(6) if a[5]<=0 and a[6]>=.1],(1-P[-1][2])/(J0*P[-1][2]),2.)))
    for s,lo,hi in P: # piece s must cover j from j(hi) to min(j(lo),2)
        jl=(1-hi)/(J0*hi); jh=2. if lo==0 else min(2.,(1-lo)/(J0*lo))
        if jl<2: r.append(('6piece',cov([(a[3],a[4]) for a in m(6,s) if a[5]<=0 and a[6]>=.1],jl,jh)))
    r.append(('7',any(a[3]<=0 and a[4]>=.5 and a[5]<=0 and a[6]>=.5 for a in m(7))))
    r.append(('8',any(a[3]<=0 and a[4]>=Jv and a[5]<=0 and a[6]>=.05 for a in m(8))))
    M7=.2/(.2+J0); s0=P[0]; Cm=C0-(C0-c1)/P[0][2]*M7
    for k in (4,5): r.append((k,cov([(a[11],a[12]) for a in m(k) if a[3]<=0 and a[4]>=2/3 and a[5]<=0 and a[6]>=.1],Cm,C0)))
    r.append(('3',cov([(a[3],a[4]) for a in m(3) if a[5]+a[13]*(a[4]-a[3])/2/a[7]<=0 and a[14]<=.05 and a[6]-a[13]*(a[4]-a[3])/2/a[7]>=1],0,Jv)))
    print('case',c,'tiles',len(A),'ALL COVERED' if all(q[1] for q in r) else r)
    if not all(q[1] for q in r):
        raise SystemExit(f"Coverage failed for {c}")
