import urllib.request,urllib.parse,time,json,re
def get(u):
    return urllib.request.urlopen(urllib.request.Request(u,headers={'User-Agent':'research-script/1.0'}),timeout=40).read().decode()
for q in ['all:"electron star" AND (all:inhomogeneous OR all:defect OR all:localized OR all:lattice)','all:"cosmic censorship" AND all:fermions AND all:"anti-de Sitter"','all:"weak gravity" AND all:"cosmic censorship" AND (all:fermion OR all:fermions OR all:fermionic)','all:"hovering black holes"','all:"cosmic censorship" AND all:"electric field" AND all:"AdS4"','all:"charged fluid" AND all:"cosmic censorship" AND all:holographic','all:"Thomas-Fermi" AND all:holographic AND (all:inhomogeneous OR all:impurity)','all:"point charge" AND all:holographic AND all:defect','abs:"weak gravity conjecture" AND abs:"cosmic censorship" AND abs:"AdS"']:
    for a in range(3):
        try:x=get('https://export.arxiv.org/api/query?search_query='+urllib.parse.quote(q)+'&max_results=25&sortBy=submittedDate');break
        except Exception as e:print(e);time.sleep(10);x=''
    print('##',q)
    for e in re.findall(r'<entry>(.*?)</entry>',x,re.S):
        print('  ',re.search(r'abs/([^<]*)',e).group(1),re.sub(r'\s+',' ',re.search(r'<title>(.*?)</title>',e,re.S).group(1)))
    time.sleep(5)
for q in ['"cosmic censorship" AND "electron star"','"electron star" AND AdS','"cosmic censorship" AND "weak gravity" AND fermions','"cosmic censorship" AND AdS AND "electric field"']:
    j=json.loads(get('https://zenodo.org/api/records?size=10&q='+urllib.parse.quote(q)));print('## zenodo',q,j['hits']['total']);[print('  ',h['metadata']['title']) for h in j['hits']['hits']];time.sleep(3)
