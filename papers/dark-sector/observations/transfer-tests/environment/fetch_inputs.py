"""Download official data products to a named local directory."""
import argparse
import hashlib
from pathlib import Path
import shutil
from urllib.request import Request, urlopen

ZENODO='https://zenodo.org/records/23343105/files/'
CLUSTERS=('https://digitaltwin.fysik.su.se/downloads/manticore_local_posterior_associations/'
          'manticore_local_posterior_cluster_catalog.h5')
TRACERS=('https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/MNRAS/416/2840/catalog'
         '&-out.all=1&-out.max=unlimited')
WARP={'catalogue':'3a8f8334a804ac0f9cf08d0443ba34b0abf39df53ec50c8a07b11c01f06df2ce',
      'signals':'056fbb128efade3b2ed0029777a619f3880b8afa51a09fa7fbadc0206bc46885',
      'measurement':'dcd84543675b85a4b86407d0e8005dcff70568290a96b4ac4c7baedd7b06d1f4'}


def valid(path,digest):
    if not path.exists():return False
    data=path.read_bytes()
    if digest=='VIZIER':
        lines=data.decode().splitlines()
        start=next(i for i,s in enumerate(lines) if s.startswith('recno\t'))
        body='\n'.join([lines[start]]+[line for line in lines[start+3:] if line.strip()])+'\n'
        return hashlib.sha256(body.encode()).hexdigest()=='11ae7e4d94374a20ca2a2481001d884395a4669e22acac720cc2b62b79b5ebdb'
    return hashlib.sha256(data).hexdigest()==digest


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('directory',type=Path);directory=p.parse_args().directory
    directory.mkdir(parents=True,exist_ok=True)
    inputs=[('manticore.h5',CLUSTERS,'7f6181781b48c629abc126d9feb58f75a70dbb0608de93d1c36bc18a93defd67'),
            ('2mpp.tsv',TRACERS,'VIZIER')]
    for label,digest in WARP.items():
        name=f'dfw_{label}.tar.gz'; inputs.append((name,ZENODO+name+'?download=1',digest))
    for name,url,digest in inputs:
        path=directory/name
        if not valid(path,digest):
            tmp=directory/(name+'.partial')
            with urlopen(Request(url,headers={'User-Agent':'scientific replication'}),timeout=120) as source,tmp.open('wb') as out:
                shutil.copyfileobj(source,out)
            if not valid(tmp,digest):raise ValueError('Changed source contents: '+url)
            tmp.replace(path)
        print(name)
