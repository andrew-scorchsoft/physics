import urllib.request,urllib.parse,json,re,time
for q in ['Earnshaw "general relativity" charged','"charged test particle" equilibrium electrovacuum','"weak gravity" "cosmic censorship" dilaton','hovering black hole extremal probe trap']:
    try:
        d=json.load(urllib.request.urlopen('https://zenodo.org/api/records?size=8&sort=bestmatch&q='+urllib.parse.quote(q),timeout=60)); print('## Z',q,d['hits']['total']); [print('  ',h['metadata'].get('publication_date'),h['metadata']['title'][:120]) for h in d['hits']['hits']]
    except Exception as e: print(q,'ERR',e)
for q in ['all:Earnshaw AND cat:gr-qc','all:Earnshaw AND cat:hep-th','abs:"charged test particle" AND abs:"stable equilibrium"','abs:"static electrovacuum" AND abs:equilibrium','abs:"weak gravity conjecture" AND abs:"cosmic censorship" AND abs:dilaton','abs:"test particle" AND abs:"extremal" AND abs:"static" AND abs:"no stable"']:
    try:
        x=urllib.request.urlopen('https://export.arxiv.org/api/query?max_results=12&sortBy=submittedDate&search_query='+urllib.parse.quote(q),timeout=60).read().decode(); print('## A',q)
        for e in x.split('<entry>')[1:]: print('  ',re.search(r'<id>.*?abs/(.*?)</id>',e).group(1),re.sub(r'\s+',' ',re.search(r'<title>(.*?)</title>',e,re.S).group(1))[:120])
    except Exception as e: print(q,'ERR',e)
    time.sleep(3)
