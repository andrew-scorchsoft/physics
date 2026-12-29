"""Bias and scatter of each rule, averaged over 8 end times that span one period. usage: scan.py web-binary"""
import subprocess,sys,re,numpy as np
B=sys.argv[1]
names=["step by step","frozen, counts only","frozen, chain clock","frozen, chain clock + volume"]
def run(geo,t1,t2,m1,m2,ts,rho,webs,seed):
    o=subprocess.run([B]+[str(x) for x in(geo,t1,t2,m1,m2,ts,rho,webs,seed)],capture_output=True,text=True).stdout
    G=float(re.search(r"EXACT\s+(\S+)",o).group(1)); N=float(re.search(r"N=(\d+)",o).group(1))
    r=[]
    for n in names:
        a=re.search(re.escape(n)+r"\s+mean\s+(\S+) \+- (\S+)\s+rms\s+(\S+)",o); m,s,q=map(float,a.groups()); r.append((m-G,s,q*q-m*m))
    return N,G,r
cases=[("de Sitter, one mass 20, H tau about 2",1,0,1.86,20,20,99),("de Sitter, 14.14 to 20 at t=1",1,0,1.86,14.1421,20,1.),
       ("de Sitter, 2 to 20 at t=1",1,0,1.86,2,20,1.),
       ("radiation t=0.1 to 2.1, one mass 20",2,.1,1.96,20,20,99),("radiation, 14.14 to 20 at t=1",2,.1,1.96,14.1421,20,1.),("radiation, 2 to 20 at t=1",2,.1,1.96,2,20,1.)]
print("Error of the average, and scatter from web to web, both divided by the rms size of the true wave")
for nm,geo,t1,t20,m1,m2,ts in cases[int(sys.argv[2]) if len(sys.argv)>2 else 0:]:
    print(nm); print("   N/web  "+"".join("%-34s"%n for n in names))
    for rho,webs in((400,1500),(4000,400),(40000,60)):
        R=[run(geo,t1,t20+i*.04,m1,m2,ts,rho,webs,i+1) for i in range(8)]
        g=np.mean([x[1]**2 for x in R]);N=np.mean([x[0] for x in R]);s="%8.0f  "%N
        for k in range(4):
            b=np.mean([x[2][k][0]**2-x[2][k][1]**2 for x in R]);e=np.mean([x[2][k][1]**2 for x in R]);v=np.mean([x[2][k][2] for x in R])
            s+="error %5.2f(+-%.2f) scatter %5.2f    "%(np.sqrt(max(b,0)/g),np.sqrt(e/g/8)*1,np.sqrt(v/g))
        print(s,flush=True)
