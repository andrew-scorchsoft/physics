import json,sys,re
for f in sys.argv[1:]:
    d=json.load(open(f)); print(f)
    if 'items' in d: [print('  ',i['full_name'],i['description']) for i in d['items'][:20]]
    elif 'hits' in d: print(d['hits']['total']);[print('  ',h['metadata']['title'][:120],h['metadata'].get('publication_date'),h['id']) for h in d['hits']['hits']]
    else: print(str(d)[:200])
