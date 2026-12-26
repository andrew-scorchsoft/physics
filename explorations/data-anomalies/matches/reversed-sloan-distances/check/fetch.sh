#!/bin/sh
# Downloads everything the checks read into a folder you name. Keep it outside the repo.
# usage: sh fetch.sh DATA_DIR
set -e
H=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$1/desi"; cd "$1"
V=https://vizier.cfa.harvard.edu/viz-bin/asu-tsv
Z=https://zenodo.org/api/records
curl -sSfL -o SDSS_PV_public.dat $Z/6824749/files/SDSS_PV_public.dat/content
curl -sSfL -o data_description.pdf $Z/6824749/files/data_description.pdf/content
curl -sSf -o cf4.tsv "$V?-source=J/ApJ/944/94/table2&-out.max=unlimited&-out=PGC&-out=1PGC&-out=Vcmb&-out=DM&-out=e_DM&-out=DMsnIa&-out=e_DMsnIa&-out=DMtf&-out=e_DMtf&-out=DMfp&-out=e_DMfp&-out=DMsbf&-out=e_DMsbf&-out=RAJ2000&-out=DEJ2000"
curl -sSf -o grp.tsv "$V?-source=J/ApJ/944/94/groups&-out.max=unlimited"
curl -sSf -o J_AJ_152_50_table3.tsv "$V?-source=J/AJ/152/50/table3&-out.max=unlimited&-out.all"
curl -sSf -o J_MNRAS_445_2677_table1.tsv "$V?-source=J/MNRAS/445/2677/table1&-out.max=unlimited&-out.all"
curl -sSf -o J_MNRAS_443_1231_FPsample.tsv "$V?-source=J/MNRAS/443/1231/FPsample&-out.max=unlimited&-out.all"
curl -sSfL -o mrt.txt https://content.cld.iop.org/journals/0004-637X/944/1/94/revision1/apjac94d8t2_mrt.txt
# single files out of two large Zenodo archives, by byte range
python3 -I "$H/zip_member.py" $Z/17602818/files/Figure_data_points_and_codes.zip/content desi Figure_data_points_and_codes/Figure1/data_all_FP.npy
python3 -I "$H/zip_member.py" $Z/13363598/files/Archive.zip/content desi Fig.6/fig_6_fuji_sdss_data.csv
# the DESI figure: figures/DESI_vs_CF4_dm.png inside the arXiv source
curl -sSfL -o desi_src.tgz https://arxiv.org/e-print/2512.03226
tar xzf desi_src.tgz -C desi figures/DESI_vs_CF4_dm.png || tar xzf desi_src.tgz -C desi ./figures/DESI_vs_CF4_dm.png
