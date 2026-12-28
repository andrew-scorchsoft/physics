import sys,re,zlib
d=open(sys.argv[1],'rb').read()
for m in re.finditer(rb'stream\r?\n(.*?)endstream',d,re.S):
    try: s=zlib.decompress(m.group(1))
    except Exception: continue
    if b' m' in s and b' l' in s: open(sys.argv[2],'wb').write(s); print(len(s)); break
