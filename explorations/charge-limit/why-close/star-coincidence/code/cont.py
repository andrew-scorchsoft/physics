import subprocess,sys,numpy as np,json
def sad(mode,d,De,g,extra=()):
    try: o=subprocess.run(['./shoot','saddle',str(mode),str(d),repr(float(De)),*[repr(float(x)) for x in g],*map(str,extra)],capture_output=True,text=True,timeout=300).stdout.strip().splitlines()
    except subprocess.TimeoutExpired: return None
    if not o: return None
    L=[x for x in o if x.startswith('1 p=')]
    if not L: return None
    return [float(t.split('=')[1]) for t in L[-1].split()[1:5]]+[float(t.split('=')[1]) for t in o[-1].split()]
if __name__=='__main__':
    d=int(sys.argv[1]); De=float(sys.argv[2]); g=[float(x) for x in sys.argv[3:6]]; tgt=float(sys.argv[6]); h=float(sys.argv[7]); 
    s=d-2; hist=[]; fn=sys.argv[8]; out=open(fn,'a')
    sc=lambda D,v:[v[0]*D**.5, v[1]/D, v[2]/D**2]
    un=lambda D,v:[v[0]/D**.5, v[1]*D, v[2]*D**2]
    sg=np.sign(tgt-De); first=True
    while True:
        if len(hist)>=2:
            pts=hist[-4:]; x=[1/p[0] for p in pts]; g=un(De,[np.polyval(np.polyfit(x,[p[1][i] for p in pts],len(pts)-1),1/De) for i in range(3)])
        elif len(hist)==1: g=un(De,hist[0][1])
        r=sad(0,d,De,g)
        if r is None or r[3]>0 or (hist and abs(r[2]/g[2]-1)>0.2):
            h/=2; print('fail',De,'h',h,flush=True)
            if h<1e-3 or not hist: break
            De=hist[-1][0]+sg*h; continue
        ratio=r[2]/(De**2*s/(s+1)); hist.append((De,sc(De,r)))
        print("%.6f phi0=%.10f B0=%.10f e2=%.12f ratio2=%.10f ratio=%.10f D(ratio-1)=%.7f det=%.3g lapse0=%.6f q=%.6g m=%.6g mu=%.6g"%(De,r[0],r[1],r[2],ratio,ratio**.5,De*(ratio**.5-1),*r[3:8]),flush=True)
        out.write(json.dumps([d,De,*r])+"\n"); out.flush()
        if abs(De-tgt)<1e-9: break
        De=De+sg*h
        if sg*(De-tgt)>0: De=tgt
