#!/bin/bash
# Fetch the data into $FLOWDATA. Data only: nothing fetched is ever run.
set -e; : "${FLOWDATA:?set FLOWDATA first}"; mkdir -p "$FLOWDATA"/{maps,cat}
G=https://media.githubusercontent.com/media/KSaid-1/pvhub/main/data; V=https://vizier.cfa.harvard.edu/viz-bin/asu-tsv
for f in 2MPP_redshift.txt 2MRS_redshift.txt 2MPP_SDSS.txt; do curl -sfL -A research-client -o "$FLOWDATA/maps/$f" "$G/$f"; done
curl -sf "$V?-source=J/ApJ/944/94/table2&-out.max=unlimited&-out=PGC&-out=1PGC&-out=Vcmb&-out=DM&-out=e_DM&-out=DMfp&-out=e_DMfp&-out=DMtf&-out=e_DMtf&-out=RAJ2000&-out=DEJ2000&-out=GLON&-out=GLAT&-out=SGL&-out=SGB" -o "$FLOWDATA/cat/cf4.tsv"
curl -sf "$V?-source=J/ApJ/944/94/groups&-out.max=unlimited&-out=1PGC&-out=Ngal&-out=DMav&-out=e_DMav&-out=Vcmb&-out=Vpds" -o "$FLOWDATA/cat/groups.tsv"
curl -sf "$V?-source=J/MNRAS/445/2677/table1&-out.max=unlimited&-out.all" -o "$FLOWDATA/cat/sixdf.tsv"
curl -sfL https://zenodo.org/api/records/6824749/files/SDSS_PV_public.dat/content -o "$FLOWDATA/cat/SDSS_PV_public.dat"
sha256sum "$FLOWDATA"/*/*
