import sys,urllib.parse,urllib.request,re,time
for q in sys.argv[1:]:
    u="https://export.arxiv.org/api/query?max_results=15&sortBy=relevance&search_query="+urllib.parse.quote(q)
    for k in range(3):
        try: t=urllib.request.urlopen(u,timeout=60).read().decode();break
        except Exception as e: t='';time.sleep(5)
    print("##",q)
    for e in t.split("<entry>")[1:]:
        i=re.search(r"<id>(.*?)</id>",e).group(1).split('/abs/')[-1];ti=' '.join(re.search(r"<title>(.*?)</title>",e,re.S).group(1).split())
        print(i,'|',ti)
    time.sleep(3)
