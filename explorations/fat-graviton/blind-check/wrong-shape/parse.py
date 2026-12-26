import re,json,sys
t=open(sys.argv[1]).read().split('A.1   Data')[-1].split('A.2   Gravitational Centering Data')[0]
rows=[]
for l in t.splitlines():
    m=re.match(r'\s*([rk]un\d+\w?)\s+(.*)',l)
    if m and '±' in l:
        v=[float(x) for x in re.findall(r'-?\d+\.\d+',m[2])]
        assert len(v)==8,l
        rows.append([m[1]]+v)
print(len(rows)); json.dump(rows,open(sys.argv[2],'w'))
c=open(sys.argv[1]).read().split('A.2   Gravitational Centering Data')[-1].split('A.3   Calibration Data')[0]
cr=[]
for l in c.splitlines():
    m=re.match(r'\s*(\d)\s+(run\d+)\s+(.*)',l)
    if m: cr.append([int(m[1]),m[2]]+[float(x) for x in re.findall(r'-?\d*\.\d+',m[3])])
print(len(cr)); json.dump(cr,open(sys.argv[3],'w'))
