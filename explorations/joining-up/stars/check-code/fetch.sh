#!/bin/bash
# Downloads the public samples likelihoods.py reads. usage: fetch.sh empty_folder   (about 550 MB)
set -e; mkdir -p "$1"; cd "$1"; g(){ curl -sSL -o "$3" "https://zenodo.org/api/records/$1/files/$2/content"; }
g 10519473 mr_samples_and_contours.tar.gz j0740.tgz; g 10215109 J0740_NICERXMM_full_mr.txt j0740d.txt; g 13766753 headline_result_samples_and_contours.tar.gz j0437c.tgz
g 23041300 J0437_MR_headline_samples_and_contours.tar.gz j0437s.tgz; g 17833896 J0437_NICER_RM.txt j0437m.txt; g 17380576 Headline_Contours_and_Samples.tar.gz j0614.tgz
g 22131748 J0614_NICER_rm.txt j0614m.txt; g 18741942 equal_weight_samples_PDTU.txt j0030.txt; g 22163155 MR_samples_and_contours_J1614.tar.gz j1614.tgz
for s in low high; do curl -sSL -o gw_$s.gz https://dcc.ligo.org/public/0150/P1800061/011/${s}_spin_PhenomPNRT_posterior_samples.dat.gz; done
for f in *.tgz; do mkdir -p "${f%.tgz}"; tar xzf "$f" 2>/dev/null -C "${f%.tgz}"; done
