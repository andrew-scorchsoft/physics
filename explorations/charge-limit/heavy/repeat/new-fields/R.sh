x=$1; q=$2; tag=$3
python3 conv.py ../x/$x q_$q.npz 40 .06 > q_$q.log 2>&1
python3 rg.py q_$q.npz $tag "sec=1,dl=.15,dlmax=.5,lmin=2e-16,amax=60.,hs=.06,nc=40,chm=.5,nmax=60,ximax=1e-2" > $tag.log 2>&1
