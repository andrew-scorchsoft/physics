#!/bin/bash
# Sloan releases 7 and 18, the GMBCG clusters and the BOSS CMASS catalogue, into $DATA. Release 7 queries follow ../../scripts/fetch.sh with extra columns.
set -e; : "${DATA:?set DATA first}"; mkdir -p "$DATA"/{d7,d18}
q7()  { [ -s "$2" ] || curl -sfL --retry 6 --retry-all-errors -m 900 -G https://skyserver.sdss.org/dr7/en/tools/search/x_sql.asp --data-urlencode "cmd=$1" --data-urlencode format=csv -o "$2"; }
q18() { [ -s "$2" ] || curl -sf --retry 6 --retry-all-errors -m 900 -G https://skyserver.sdss.org/dr18/SkyServerWS/SearchTools/SqlSearch --data-urlencode "cmd=$1" --data-urlencode format=csv -o "$2"; }
for a in $(seq 240 60 3000); do b=$((a+59))
q7 "select plate,mjd,fiberid,str(ra,12,7) ra,str(dec,12,7) dec,str(z,12,9) z7,str(zErr,12,9) ze7,zConf,zStatus,zWarning,specClass,primTarget from SpecObj where specClass=2 and z between 0.01 and 0.7 and plate between $a and $b" "$DATA/d7/s$a.csv"; done
R=("0 and 450" "451 and 650" "651 and 900" "901 and 1150" "1151 and 1400" "1401 and 1700" "1701 and 1950" "1951 and 2200" "2201 and 2500" "2501 and 2800" "2801 and 3100")
# SpecObjAll, not SpecObj, so that old spectra later repeated by BOSS, and repeats of the same galaxy, are kept.
for i in "${!R[@]}"; do q18 "select s.plate,s.mjd,s.fiberid,s.ra,s.dec,s.z z18,s.zErr ze18,s.zWarning zw18,s.sciencePrimary prim,s.velDisp vd,s.snMedian_r sn,g.d4000_n d4,g.d4000_n_err d4e from SpecObjAll s left join galSpecIndx g on g.specObjID=s.specObjID where s.class='GALAXY' and s.z between 0.01 and 0.7 and s.plate between ${R[$i]}" "$DATA/d18/a$i.csv"; done
[ -s "$DATA/gmbcg.tsv" ] || curl -sf --retry 6 --retry-all-errors -m 600 "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/ApJS/191/254&-out.max=unlimited&-out.all" | grep -v '^#' > "$DATA/gmbcg.tsv"
if grep -l ERROR "$DATA"/d7/*.csv; then echo "some release 7 queries failed: delete those files and rerun"; exit 1; fi
for k in North South; do [ -s "$DATA/cmass_$k.fits.gz" ] || curl -sSf --retry 6 --retry-all-errors -o "$DATA/cmass_$k.fits.gz" https://data.sdss.org/sas/dr12/boss/lss/galaxy_DR12v5_CMASS_$k.fits.gz; done
wc -l "$DATA"/d7/*.csv | tail -1; wc -l "$DATA"/d18/*.csv | tail -1; sha256sum "$DATA/gmbcg.tsv"; sha1sum "$DATA"/cmass*
