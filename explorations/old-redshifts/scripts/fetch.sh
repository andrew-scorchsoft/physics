#!/bin/bash
# Fetch everything into $DATA (about 1.1 GB, mostly the DESI file). Downloads are read as data only; nothing fetched is ever run.
set -e; : "${DATA:?set DATA first}"; mkdir -p "$DATA"/{d7,d18,desi}
q7()  { [ -s "$2" ] || curl -sfL -m 900 -G https://skyserver.sdss.org/dr7/en/tools/search/x_sql.asp --data-urlencode "cmd=$1" --data-urlencode format=csv -o "$2"; }
q18() { [ -s "$2" ] || curl -sf -m 900 -G https://skyserver.sdss.org/dr18/SkyServerWS/SearchTools/SqlSearch --data-urlencode "cmd=$1" --data-urlencode format=csv -o "$2"; }
R=("0 and 450" "451 and 650" "651 and 900" "901 and 1150" "1151 and 1400" "1401 and 1700" "1701 and 1950" "1951 and 2200" "2201 and 2500" "2501 and 2800" "2801 and 3100")
for i in "${!R[@]}"; do r=${R[$i]}
# Release 18: idlspec2d, plus D4000 and the MPA-JHU group's own copy of the redshift.
q18 "select s.plate,s.mjd,s.fiberid,s.ra,s.dec,s.z,s.zErr,s.zWarning zw,s.class,s.velDisp,s.velDispErr,s.snMedian_r sn,s.elodieZ,s.run2d,s.legacy_target1 tgt,g.d4000_n,g.d4000_n_err,l.h_alpha_eqw haew,l.h_alpha_eqw_err haewe,l.v_off_balmer vbal,l.v_off_balmer_err vbale,i.z zmpa,p.dered_g dg,p.dered_r dr,p.petroMag_r pr,p.extinction_r er from SpecObj s join galSpecIndx g on g.specObjID=s.specObjID left join galSpecLine l on l.specObjID=s.specObjID left join galSpecInfo i on i.specObjID=s.specObjID left join PhotoObj p on p.objid=s.bestobjid where s.class='GALAXY' and s.z between 0.01 and 0.6 and s.plate between $r" "$DATA/d18/s$i.csv"
done
# Release 7: spectro1d. str() because the page prints too few digits otherwise. Its page allows only small answers, so 60 plates at a time.
for a in $(seq 240 60 3000); do b=$((a+59))
q7 "select plate,mjd,fiberid,str(z,12,9) z7,str(zErr,12,9) ze7,zConf,zStatus,zWarning,specClass,velDisp vd7,eClass,primTarget from SpecObj where specClass=2 and z between 0.01 and 0.6 and plate between $a and $b" "$DATA/d7/s$a.csv"
# For one plate in five: its raw cross-correlation peak for each galaxy template (23 early-type ... 28 bright red galaxy).
q7 "select s.plate,s.mjd,s.fiberid,x.tempNo,str(x.z,12,9) zxc,x.r,x.zConf from SpecObj s join XCRedshift x on x.specObjID=s.specObjID where x.peakNo=0 and x.tempNo between 23 and 28 and x.r > 3 and s.specClass=2 and s.z between 0.01 and 0.6 and s.plate%5=0 and s.plate between $a and $b" "$DATA/d7/x$a.csv"
done; if grep -l ERROR "$DATA"/d7/*.csv; then echo "some release 7 queries failed: delete those files and rerun"; exit 1; fi
q18 "select d.plateifu,d.mangaid,d.plate,d.objra,d.objdec,d.drp3qual,d.dapqual,d.snr_med_r,d.stellar_z,d.ha_z,d.nsa_z from mangaDAPall d where d.daptype='HYB10-MILESHC-MASTARHC2' and d.dapdone=1" "$DATA/d18/manga.csv"; wc -l "$DATA/d18/manga.csv"
[ -s "$DATA/gmbcg.tsv" ] || curl -sf -m 600 "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/ApJS/191/254&-out.max=unlimited&-out.all" | grep -v '^#' > "$DATA/gmbcg.tsv"
[ -s "$DATA/desi/sv3b.fits" ] || curl -sf -o "$DATA/desi/sv3b.fits" https://data.desi.lbl.gov/public/dr1/spectro/redux/iron/zcatalog/v1/zpix-sv3-bright.fits
ls -l "$DATA"/desi "$DATA/gmbcg.tsv"
