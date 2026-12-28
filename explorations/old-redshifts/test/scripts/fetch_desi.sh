#!/bin/bash
# Stream the DESI Data Release 1 tables into $DATA, keeping only a few columns. Reads about 32 GB, keeps about 3 GB, and prints each file's SHA-256. PY is a Python with numpy.
: "${DATA:?set DATA first}"; PY=${PY:-python3}; H=$(cd "$(dirname "$0")"; pwd); U=https://data.desi.lbl.gov/public/dr1/spectro/redux/iron/zcatalog/v1
C=TARGETID,HEALPIX,Z,ZERR,ZWARN,SPECTYPE,DELTACHI2,COADD_FIBERSTATUS,TARGET_RA,TARGET_DEC,FLUX_G,FLUX_R,FLUX_Z,FIBERFLUX_R,MORPHTYPE,DESI_TARGET,COADD_NUMTILE,COADD_NUMEXP,MIN_MJD,MAX_MJD,MEAN_FIBER_RA,MEAN_FIBER_DEC,ZCAT_PRIMARY
"$H/cat_url.sh" $U/zpix-main-bright.fits "$DATA" | $PY -I "$H/stream.py" "$DATA"/bright.npy $C
"$H/cat_url.sh" $U/zpix-main-dark.fits "$DATA" | $PY -I "$H/stream.py" "$DATA"/dark.npy $C
"$H/cat_url.sh" $U/zpix-sv3-bright.fits "$DATA" | $PY -I "$H/stream.py" "$DATA"/sv3b.npy $C
"$H/cat_url.sh" $U/ztile-main-bright-cumulative.fits "$DATA" | $PY -I "$H/stream.py" "$DATA"/tileb.npy TARGETID,TILEID,PETAL_LOC,FIBER,Z,ZERR,ZWARN,SPECTYPE,DELTACHI2,COADD_FIBERSTATUS,TARGET_RA,TARGET_DEC
