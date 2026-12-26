import re,json,sys,numpy as np
t=open(sys.argv[1]).read(); R={r[0]:r for r in json.load(open(sys.argv[2]))}
runs=list(R.values())
ps=re.findall(r'<path ([^>]*?)d="([^"]*)"([^>]*)',t.split('</defs>')[-1])
sx=lambda x:1e-4*10**((x-1376.796875)/1956.4453)*1e6
# y ticks
out=[];from collections import Counter
items=[]
for a,d,b in ps:
    st=re.search(r'stroke="([^"]*)"',a); fl=re.search(r'fill="([^"]*)"',a)
    n=[float(v) for v in re.findall(r'-?\d+\.?\d*',d)]
    x=np.array(n[0::2]);y=np.array(n[1::2]) if len(n)%2==0 else None
    items.append((st and st[1],fl and fl[1],x,y,d[:60]))
print(Counter((i[0],i[1],len(i[2])) for i in items))
yt=[i for i in items if i[0]=='rgb(0%, 0%, 0%)' and len(i[2])==2 and i[3][0]==i[3][1]]
for i in yt: print(i[2],i[3])
