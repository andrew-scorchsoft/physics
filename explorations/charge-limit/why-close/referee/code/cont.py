import subprocess,re,math
def run(D,d,q,p,A):
    for R in (3.,2.5,4.,2.):
        o=subprocess.run(['./star',str(D),repr(d),repr(q),repr(p),repr(A),str(R)],capture_output=True,text=True).stdout
        m=re.search(r'q=([\d.]+) q/qW=([\d.]+).*p0=([\d.]+) A0=([\d.]+)',o)
        if m: return [float(x) for x in m.groups()]
for D,s in ((4,[(6,6.10158257,.63545,1.43683),(7,7.09289396,.59265,1.3727)]),(5,[(4,4.58940276,.86217,1.56179),(4.236068,4.8557926,.84014,1.52419)])):
    h=[(d,q/d,p*d**.5,A-1) for d,q,p,A in s]; qw=math.sqrt(2*(D-3)/(D-2)); d=h[-1][0]
    while d<16:
        d=min(d+0.5,16)
        a,b=h[-2:]; t=(1/d-1/a[0])/(1/b[0]-1/a[0]); g=[a[i]+t*(b[i]-a[i]) for i in(1,2,3)]
        r=run(D,d,g[0]*d,g[1]/d**.5,1+g[2])
        if not r: print('fail',D,d); break
        h.append((d,r[0]/d,r[2]*d**.5,r[3]-1))
        if d in(7.5,10,12,14,15.5,16) or abs(d*2%5)<1e-6: print(D,d,r[1],'(ratio-1)*Delta',(r[1]-1)*d,flush=True)
