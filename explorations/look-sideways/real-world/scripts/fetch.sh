#!/bin/bash
# Inputs for cluster_size.py. SDSS via SkyServer DR18; GMBCG clusters via VizieR (Hao et al. 2010).
mkdir -p d
for r in "0.09 and 0.12" "0.12 and 0.15" "0.15 and 0.2" "0.2 and 0.3" "0.3 and 0.42"; do f="d/s_${r// /_}.csv"
curl -s -m 600 -G https://skyserver.sdss.org/dr18/SkyServerWS/SearchTools/SqlSearch --data-urlencode "cmd=select s.ra,s.dec,s.z,s.velDisp,g.d4000_n from SpecObj s join galSpecIndx g on g.specObjID=s.specObjID where s.class='GALAXY' and s.zWarning=0 and s.z > ${r%% *} and s.z <= ${r##* } and s.plate<=3100" --data-urlencode format=csv -o "$f"; wc "$f"; done
curl -s -m 300 "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/ApJS/191/254&-out.max=unlimited&-out.all" | grep -v '^#' > d/gmbcg.tsv; wc d/gmbcg.tsv; head -5 d/gmbcg.tsv
