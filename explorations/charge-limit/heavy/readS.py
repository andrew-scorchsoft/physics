import re,zlib,numpy as np
d=open('../cl-blind/papers/1412.1830/graphics/entropy.pdf','rb').read(); T=[]
for m in re.finditer(rb'stream\r?\n(.*?)endstream',d,re.S):
    try: t=zlib.decompress(m[1])
    except Exception: continue
    if len(t)>15000 and b' re' in t or len(t)>20000: T.append(t)
print([len(t) for t in T]); t=T[0].decode('latin1'); print(t[:1500]); 
import collections
cols=re.findall(r'([\d.]+ [\d.]+ [\d.]+) rg',t); print(collections.Counter(cols).most_common(8))
i=t.find('Tj'); print(t[i-600:i+200])
