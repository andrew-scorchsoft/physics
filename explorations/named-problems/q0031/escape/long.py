"""Runs long.cpp over masses and sprinklings, prints rms of G against tau, and the late rate of ln rms."""
Build: g++ -O3 -march=native long.cpp -o SCRATCH/long ; run: python3 long.py SCRATCH
import subprocess,sys,os,numpy as np
S=sys.argv[1]; NS=4; bins=[6,24,60,120,240,500,1000,1700,2500]
print("rms of G (nearest pole pair alone in brackets) at tau =",bins)
for m,N in (("0",1e6),("0.5",4e6),("0.7",4e6),("0.9",4e6),("1.0",4e6),("star",4e6),("1.1",4e6),("1.2",1e5),("1.5",2e4),("0.4",4e6),("0.3",4e6),("0.2",4e6),("p0.1",1e7),("p1.0597",4e6)):
    subprocess.run(["python3","coef.py",m,f"{S}/c{m}"],check=True); R=[]
    for seed in range(1,NS+1):
        o=subprocess.run([f"{S}/long",str(N),str(seed),f"{S}/c{m}"],capture_output=True,text=True); R.append(np.array([l.split() for l in o.stdout.splitlines()],float))
    R=np.array(R); t=(R[0,:,0]+.5)/4; line=[]
    for a in bins:
        q=(t>.93*a)&(t<1.07*a)
        if 1.07*a>(2*N)**.5: continue
        c=R[:,q,1].sum(1); y=R[:,q,3].sum(1)/c; p=R[:,q,4].sum(1)/c; line.append(f"{y.mean()**.5:.3e}±{100*y.std()/NS**.5/2/y.mean():.0f}% ({p.mean()**.5:.2e})")
    T=(2*N)**.5; f=lambda a:(R[:,(t>.93*a)&(t<1.07*a),3].sum()/R[:,(t>.93*a)&(t<1.07*a),1].sum())
    a1,a2=.45*T,.9*T; k=[l.split() for l in open(f"{S}/c{m}")]; z=complex(float(k[1][0]),float(k[1][1])) if m not in("0","star") else 0
    print(f"m={m} |s0|^2={abs(z)**2:.2f} late rate of ln(rms*sqrt(tau)) = {(np.log(f(a2)/f(a1))/2+np.log(a2/a1)/2)/(a2-a1):.5f}\n   "+"  ".join(line),flush=True)
