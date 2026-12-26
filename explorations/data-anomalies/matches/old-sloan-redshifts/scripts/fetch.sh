#!/bin/bash
# Fetch both catalogues into $DATA. Downloads are read as data only; nothing fetched is ever run.
set -e; : "${DATA:?set DATA first}"; mkdir -p "$DATA"/{desi,sloan}
B=https://data.desi.lbl.gov/public/dr1/spectro/redux/iron/zcatalog/v1
[ -s "$DATA/desi/sv3b.fits" ] || curl -sf -o "$DATA/desi/sv3b.fits" $B/zpix-sv3-bright.fits
if [ "$1" = fallback ]; then curl -sf -o "$DATA/desi/spb.fits" $B/zpix-special-bright.fits; fi   # only if a group has under 200 matches
i=0; for r in "0 and 500" "501 and 900" "901 and 1300" "1301 and 1700" "1701 and 2100" "2101 and 2500" "2501 and 3100"; do i=$((i+1))
[ -s "$DATA/sloan/s$i.csv" ] || curl -sf -m 600 -G https://skyserver.sdss.org/dr18/SkyServerWS/SearchTools/SqlSearch --data-urlencode format=csv --data-urlencode "cmd=select s.plate,s.mjd,s.fiberid,s.ra,s.dec,s.z,s.zErr,s.velDisp,s.velDispErr,s.snMedian_r sn,s.elodieZ,s.run2d,s.instrument,g.d4000_n,g.d4000_n_err,l.h_alpha_eqw haew,l.h_alpha_eqw_err haewe,l.v_off_balmer vbal,l.v_off_balmer_err vbale,i.z zmpa from SpecObj s join galSpecIndx g on g.specObjID=s.specObjID left join galSpecLine l on l.specObjID=s.specObjID left join galSpecInfo i on i.specObjID=s.specObjID where s.class='GALAXY' and s.zWarning=0 and s.z between 0.02 and 0.15 and s.plate between $r" -o "$DATA/sloan/s$i.csv"
done
