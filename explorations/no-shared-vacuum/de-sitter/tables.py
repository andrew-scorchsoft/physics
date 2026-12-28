"""Tables from runs.jsonl"""
import json,os
import numpy as np
from collections import defaultdict
H=os.path.dirname(os.path.abspath(__file__)); R=list({(o["D"],o["T"],o["rho"],o["m"],o["seed"]):o for o in map(json.loads,open(H+"/runs.jsonl"))}.values())
G=defaultdict(list)
for o in R: G[(o["D"],round(o["m"],2),o["rho"],o["T"])].append(o)
def ms(v): v=np.array(v,float); return f"{np.nanmean(v):.4f}"+(f" +- {np.nanstd(v,ddof=1)/len(v)**.5:.4f}" if len(v)>1 else "")
last=None
for k in sorted(G):
    if k[:3]!=last: print(f"\nD={k[0]} m={k[1]} rho={k[2]}\n  T | tan T | webs | N | mean W(x,x) | median | |t|<0.4 | links per point there | upper bound there | sqrt mean(near sum) = proved ceiling on mean"); last=k[:3]
    g=G[k]; f=lambda q:ms([o[q] for o in g])
    print(f"  {k[3]} | {np.tan(k[3]):.2f} | {len(g)} | {np.mean([o['N'] for o in g]):.0f} | {f('mean')} | {f('median')} | {f('mid')} | {np.mean([o['linksmid'] for o in g]):.1f} | {np.mean([.5*o['row2mid']**.5 for o in g]):.3f} | {np.mean([o['throatbound'] for o in g]):.3f}")
def pooled(g,name,B=((0,.5),(.5,1),(1,2),(2,3),(3,4.5))):
    out=[]
    for a,b in B:
        n=s=q=0
        for o in g:
            d=o[name]; i=slice(round(a*10),round(b*10)); c=np.array(d["n"][i]); 
            if len(c): n+=c.sum(); s+=(c*np.array(d["mean"][i])).sum(); q+=(c*np.array(d["sq"][i])).sum()
        out.append("-" if n==0 else f"{s/n:+.4f} ({max(q/n-(s/n)**2,0)**.5:.3f})")
    return " | ".join(out)
print("\nPair averages of Re W_SJ, (scatter in brackets). Distance bins 0-0.5, 0.5-1, 1-2, 2-3, 3-4.5")
for name in ("all_space","all_causal","inner_space","inner_causal"):
    for q in ((4,1.41,9.),(4,1.41,2.),(4,0.,9.),(2,2.3,9.),(2,0.,9.)):
        print("\n",name,"D=%d m=%.2f rho=%g"%q)
        for k in sorted(G):
            if k[:3]==q: print(f"  T={k[3]}: {pooled(G[k],name)}")
print("\nReproduction, D=4 m=1.41 rho=9 (their figure 4ddSfixedrho e,f), bin averages at 0.5-0.6 spacelike and 1.8-1.9 causal")
for T in (1.2,1.3):
    g=G[(4,1.41,9.,T)]; print(T,ms([o["all_space"]["mean"][5] for o in g]),ms([o["all_causal"]["mean"][18] for o in g]))
print("\nMean W(x,x) by conformal time |t|, largest slabs")
for k in ((4,1.41,9.,1.315),(4,1.41,2.,1.42),(4,1.41,.5,1.475),(2,2.3,9.,1.5566),(2,0.,9.,1.5566)):
    if k not in G: continue
    c=sum(np.array(o["tcount"]) for o in G[k]); w=sum(np.array([0 if x is None else x for x in o["tprof"]])*np.array(o["tcount"]) for o in G[k])
    c=c[:16][::-1]+c[16:]; w=w[:16][::-1]+w[16:]; print(k," ".join(f"{.1*i:.1f}:{w[i]/c[i]:.3f}" for i in range(16) if c[i]))
