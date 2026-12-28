import sys,json,urllib.request,urllib.parse,time
def go(q,n=15,sort=None):
    u="https://inspirehep.net/api/literature?"+urllib.parse.urlencode({'q':q,'size':n,'fields':'titles,authors.full_name,arxiv_eprints,earliest_date,citation_count,control_number',**({'sort':sort} if sort else {})})
    for k in range(3):
        try:
            d=json.load(urllib.request.urlopen(u,timeout=40)); break
        except Exception as e: err=e; time.sleep(4)
    else: print('ERR',q,err); return
    print('##',q,d['hits']['total'])
    for h in d['hits']['hits']:
        m=h['metadata']; print(' ',m.get('earliest_date','')[:7],m['control_number'],(m.get('arxiv_eprints') or [{'value':'-'}])[0]['value'],'c%d'%m.get('citation_count',0),'|',m['titles'][0]['title'][:130],'|',', '.join(a['full_name'].split(',')[0] for a in m.get('authors',[])[:3]))
if __name__=='__main__':
    for q in sys.argv[1:]: go(q); time.sleep(1)
