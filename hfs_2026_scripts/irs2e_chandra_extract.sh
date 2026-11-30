#!/bin/bash
# IRS2E deep-dive (hfs_extreme_2026.html, planned X-ray slide): Chandra ACIS-I spectrum and responses of W51 IRS2E
# (MOXC p1_367, Townsley+ 2014), ObsIDs 2524 and 3711 (public), 2026-11-30.  Feeds irs2e_chandra_spectrum.py.
#
# Built from the CIAO tools directly rather than specextract (specextract imports sherpa; the local ciao env has none):
#   dmextract (0.8" source circle; 3-6" background annulus minus the MOXC sources, region text in $BKGREG),
#   asphist + mkarf (no PSF/aperture correction: the 0.8" circle on axis holds ~85-90% of the counts),
#   mkacisrmf at the mean chip position of the source events (ccd I3).
# The archive downloads were truncated on a slow link; chandra_salvage_asol.py turns a truncated pcadf*_asol1.fits.gz into
# a valid file of the complete rows.  For 3711, the ARF from 80% of the aspect rows matches the one from the full file to
# 5e-5, so the 22% salvaged for 2524 is also adequate (dither repeats every ~1 ks).
#
# usage, inside the ciao env (CALDB set):
#   EVT=<dir with acisf0<ob>N003_evt2.fits.gz> AUX=<dir with <ob>/primary/*bpix1*, <ob>/secondary/*msk1*>
#   ASOL=<dir with asol_<ob>.fits> BKGREG=<file with the background region> OUTD=<output dir> bash irs2e_chandra_extract.sh 2524 3711
set -e
: "${EVT:?}" "${AUX:?}" "${ASOL:?}" "${BKGREG:?}" "${OUTD:?}"
mkdir -p "$OUTD"; cd "$OUTD"
BKG=$(cat "$BKGREG")
SRC='circle(290.917193d,14.518284d,0.8")'
EG="0.3:11.0:0.01"
for ob in "$@"; do
  E=$EVT/acisf0${ob}N003_evt2.fits.gz
  bpix=$(ls $AUX/$ob/primary/*bpix1.fits* | head -1)
  msk=$(ls $AUX/$ob/secondary/*msk1.fits* 2>/dev/null | head -1); [ -z "$msk" ] && msk=NONE
  asol=$ASOL/asol_${ob}.fits
  echo "== $ob  bpix=$bpix  msk=$msk  asol=$asol"
  punlearn ardlib; acis_set_ardlib "$bpix" verbose=0
  dmextract infile="${E}[sky=${SRC}][bin pi]" outfile=irs2e_${ob}_src.pi opt=pha1 clobber=yes
  dmextract infile="${E}[sky=${BKG}][bin pi]" outfile=irs2e_${ob}_bkg.pi opt=pha1 clobber=yes
  read X Y < <(dmstat "${E}[sky=${SRC}][cols x,y]" sigma=no verbose=0 >/dev/null; pget dmstat out_mean | tr ',' ' ')
  read CX CY < <(dmstat "${E}[sky=${SRC}][cols chipx,chipy]" sigma=no verbose=0 >/dev/null; pget dmstat out_mean | tr ',' ' ')
  echo "   sky $X $Y  chip $CX $CY"
  asphist infile="$asol" outfile=irs2e_${ob}.asphist evtfile="${E}[ccd_id=3]" clobber=yes
  mkarf asphistfile=irs2e_${ob}.asphist outfile=irs2e_${ob}.arf sourcepixelx=$X sourcepixely=$Y engrid="$EG" \
    obsfile="${E}[EVENTS]" detsubsys=ACIS-I3 grating=NONE maskfile="$msk" pbkfile=NONE dafile=CALDB verbose=0 mode=h clobber=yes
  mkacisrmf infile=CALDB outfile=irs2e_${ob}.rmf energy="$EG" channel=1:1024:1 chantype=PI wmap=none \
    ccd_id=3 chipx=$(printf %.0f $CX) chipy=$(printf %.0f $CY) gain=CALDB asolfile="$asol" obsfile="${E}[EVENTS]" mode=h clobber=yes
done
