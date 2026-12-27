import urllib.request,urllib.parse,time,json,re,sys
def get(u):
    r=urllib.request.Request(u,headers={'User-Agent':'research-script/1.0'})
    return urllib.request.urlopen(r,timeout=40).read().decode()
for i in ['1412.1830']:
    tot=[]
    for pg in (1,2,3):
        try:j=json.loads(get('https://inspirehep.net/api/literature?q='+urllib.parse.quote('refersto:recid:'+str(json.loads(get('https://inspirehep.net/api/arxiv/'+i+'?fields=control_number'))['metadata']['control_number']))+'&size=250&page=%d&fields=titles,arxiv_eprints,abstracts.value'%pg))
        except Exception as e:print(i,e);break
        tot+=j['hits']['hits']
        if len(tot)>=j['hits']['total']:break
        time.sleep(2)
    print('==',i,len(tot))
    for h in tot:
        m=h['metadata'];t=m['titles'][0]['title'];ab=(m.get('abstracts') or [{'value':''}])[0]['value'];s=(t+' '+ab).lower()
        cens='censorship' in s or 'weak gravity' in s
        ferm=any(k in s for k in ['fermion','fluid','electron star','dirac'])
        loc=any(k in s for k in ['inhomogen','localis','localiz','point-like','point charge','defect','impurit','hovering','lattice','non-uniform','nonuniform'])
        star=any(k in s for k in ['electron star','fluid','fermi'])
        hit=(ferm if i in('1702.05490','1709.07880') else ((loc or cens) and star) if i=='1008.2828' else (ferm or cens))
        if hit:print('  ',(m.get('arxiv_eprints') or [{'value':'-'}])[0]['value'],t)
    time.sleep(4)
