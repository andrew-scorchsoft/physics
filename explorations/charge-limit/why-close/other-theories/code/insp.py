import urllib.request,urllib.parse,json,sys,time
for q in sys.argv[1:]:
    u='https://inspirehep.net/api/literature?size=12&sort=mostrecent&fields=titles,arxiv_eprints,publication_info,earliest_date&q='+urllib.parse.quote(q)
    try: d=json.load(urllib.request.urlopen(u,timeout=60))
    except Exception as e: print(q,'ERR',e); continue
    print('##',q,d['hits']['total'])
    for h in d['hits']['hits']:
        m=h['metadata']; print('  ',m.get('earliest_date','')[:7],(m.get('arxiv_eprints') or [{}])[0].get('value',''),m['titles'][0]['title'][:130])
    time.sleep(1.5)
