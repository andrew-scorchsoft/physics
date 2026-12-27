import re,zlib,sys
b=open(sys.argv[1],'rb').read()
for m in re.finditer(rb'stream\r?\n(.*?)endstream',b,re.S):
    try: t=zlib.decompress(m.group(1))
    except Exception: continue
    if b' m\n' in t or b' l\n' in t or b' re' in t: open(sys.argv[2],'ab').write(t)
