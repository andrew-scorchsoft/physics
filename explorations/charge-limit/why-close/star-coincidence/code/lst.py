import json,sys
seen={}
for f in sys.argv[1:]:
    d=json.load(open(f)); print(f,d['hits']['total'])
    for h in d['hits']['hits']:
        m=h['metadata']; e=m.get('arxiv_eprints',[{}])[0].get('value','-')
        k=(e,m['titles'][0]['title']); seen.setdefault(k,set()).add(f[4:13])
for k,v in sorted(seen.items()): print(k[0],'|',k[1][:130],'|',','.join(sorted(v)))
