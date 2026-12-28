import re,sys
t=open(sys.argv[1]).read().split('%%EndPageSetup')[1]; t=t[t.index('16781 2112 M\n0 9532') if '16781 2112 M\n0 9532' in t else 0:]
# axis: x 0.0..0.6 ticks at 3330+2069k ; y 0..6 ticks 2112+1537.5k
pts=[]
for m in re.finditer(r'(\d+) (\d+) M \(\\267\)|(\d+) (\d+) M\s+\S*\s*\(\\267\)|(\d+) (\d+) S',t): pts.append(m.groups())
print(len(pts),pts[:5])
