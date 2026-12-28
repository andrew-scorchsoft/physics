"""All runs, smallest first. One core."""
from slab import *
MC=2**.5; jobs=[]
def add(D,rho,ms,Ts,seeds):
    for T in Ts:
        N=rho*volume(D,T); k=min(seeds,4 if N<4500 else 3 if N<6500 else 2)
        jobs.extend((N,D,T,rho,m,s) for m in ms for s in range(1,k+1))
add(4,9,[MC],[.8,1,1.1,1.2,1.25,1.3,1.315],4)
add(4,2,[MC],[.8,1,1.2,1.3,1.35,1.4,1.42],6)
add(4,.5,[MC],[.8,1,1.2,1.3,1.4,1.45,1.475],8)
add(4,9,[0,2.3],[1,1.1,1.2,1.3],2)
for r in (1,2,4,18,25): add(4,r,[MC],[1.2],3)
add(2,9,[0,2.3],[1,1.3,1.45,1.5,1.53,1.55,1.5566],6)
add(2,1,[0,2.3],[1,1.3,1.5,1.54,1.56,1.566,1.5692],8)
for r in (2,4,18,45): add(2,r,[0,2.3],[1.5],3)
jobs=sorted(set(jobs))
F=os.path.join(HERE,"runs.jsonl")
done={(o["D"],o["T"],o["rho"],o["m"],o["seed"]) for o in map(json.loads,open(F))} if os.path.exists(F) else set()
if __name__=="__main__":
    for N,D,T,rho,m,s in jobs:
        if (D,T,rho,m,s) in done: continue
        o=run(D,T,rho,m,s); open(F,"a").write(json.dumps(o)+"\n")
        print(*(f"{k}={o[k]:.4g}" for k in ("D","T","rho","m","seed","N","mean","median","mid","nmid","linksmid","throatbound","secs")),flush=True)
