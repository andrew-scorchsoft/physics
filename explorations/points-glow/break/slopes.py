"""Local power of T between the two largest sizes, from the out_ files. 'contact' is the phi^4 point term."""
import re,math
from collections import defaultdict
d=defaultdict(list)
for f in('out_link.txt','out_lattice.txt','out_rules.txt'):
    for l in open(f):
        m=re.match(r'(\S+)\s+N=(\d+) T=([\d.]+) w_mid=([\d.e]+)\+-.*bound=([\d.]+).*n4 ([\d.e+-]+)/',l)
        if m:d[m[1]].append([float(x) for x in m.groups()[1:]])
for k,v in d.items():
    a,b=v[0],v[-1];s=lambda i:math.log(b[i]/a[i])/math.log(b[1]/a[1]);a2=a;a=v[-2]
    print(f"{k:9s} T={v[0][1]}-{b[1]} last-step power: w {s(2):.2f} bound {s(3):.2f} phi4 rate {s(4):.2f} | w/bound",[round(x[2]/x[3],2) for x in v])
