#!/bin/sh
# Fetch everything (about 1.4 GB) into the folder given as $1. Then: export DATA=that folder; needs numpy, scipy, healpy, astropy.
set -e
D="${1:?usage: fetch.sh folder}"; mkdir -p "$D/ng/x" "$D/maps" "$D/spec/act" "$D/epta/x" "$D/lit/ng15"; cd "$D"
get() { curl -sSfL -o "$1" "$2"; }
get ng/ng15.tar.gz "https://zenodo.org/records/16051178/files/NANOGrav15yr_PulsarTiming_v2.1.0.tar.gz?download=1"
echo "557d42dd8486a5f8272d90dec9b228a8  ng/ng15.tar.gz" | md5sum -c
tar xzf ng/ng15.tar.gz -C ng/x --no-same-owner --exclude='*/template/*' --exclude='*/plots/*' --exclude='*/alternate/*' --exclude='*/correlations/*'
get epta/EPTA-DR2.zip "https://zenodo.org/records/8300645/files/EPTA-DR2.zip?download=1"
echo "307b2b99cd352876b07409899448af8b  epta/EPTA-DR2.zip" | md5sum -c; unzip -q -o epta/EPTA-DR2.zip -d epta/x
get lit/ng15.src https://arxiv.org/e-print/2306.16217; tar xzf lit/ng15.src -C lit/ng15 --no-same-owner
P=https://irsa.ipac.caltech.edu/data/Planck/release_3; L=https://lambda.gsfc.nasa.gov/data
for f in EE-full_R3.01 TT-full_R3.01 base-plikHM-TTTEEE-lowl-lowE-lensing-minimum-theory_R3.01; do
  get spec/COM_PowerSpect_CMB-$f.txt $P/ancillary-data/cosmoparams/COM_PowerSpect_CMB-$f.txt; done
get spec/wmap_tt.txt $L/map/dr5/dcp/spectra/wmap_tt_spectrum_9yr_v5.txt
get spec/act20.tar.gz $L/act/pspipe/spectra_and_cov/act_dr6.02_spectra_and_cov_binning_20.tar.gz
tar xzf spec/act20.tar.gz -C spec/act --no-same-owner
for b in V W; do get maps/wmap_$b.fits $L/map/dr5/skymaps/9yr/forered/wmap_band_forered_imap_r9_9yr_${b}_v5.fits; done
for d in V1 V2 W1 W2 W3 W4; do get maps/bl_$d.txt $L/map/dr5/ancillary/beams/wmap_ampl_bl_${d}_9yr_v5p1.txt; done
for h in 1 2; do get maps/hm$h.fits $P/all-sky-maps/maps/component-maps/cmb/COM_CMB_IQU-smica-nosz_2048_R3.00_hm$h.fits; done
get maps/mask.fits $P/ancillary-data/masks/COM_Mask_CMB-common-Mask-Int_2048_R3.00.fits
