import sys,re,html
s=open(sys.argv[1],errors='ignore').read();s=re.sub(r'<(script|style).*?</\1>','',s,flags=re.S);s=re.sub(r'<annotation.*?</annotation>','',s,flags=re.S)
s=html.unescape(re.sub(r'<[^>]+>','',s));open(sys.argv[2],'w').write(s)
