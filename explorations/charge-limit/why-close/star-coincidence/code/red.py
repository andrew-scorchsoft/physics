import subprocess
def run(d,g,R,tol='1e-15',r0='1e-3'):
    o=subprocess.run(['./shoot','saddle','1',str(d),'1',*[repr(x) for x in g],tol,str(R),r0],capture_output=True,text=True).stdout.strip().splitlines()
    l=o[-2].split(); return l[0],[float(t.split('=')[1]) for t in l[1:5]],o[-1]
for d,g in ((4,[2.96926,5.57757,3.78735]),(3,[2.308945,4.756087,3.091092])):
    for R in (10,12,14,17,20,24,28,33,38,44,50,60):
        ok,r,x=run(d,g,R)
        if ok!='1': print(d,R,'fail'); break
        g=r[:3]; print(d,R,g,'c=%.12f'%((g[2]-d)/2),x)
    for r0 in ('5e-4','2e-3'): print(run(d,g,R if ok=='1' else 20,'1e-15',r0))
