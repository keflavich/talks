#!/bin/bash
# IRS2E deep-dive (hfs_extreme_2026.html, slide 12-irs2e-which-source): X-ray source lists for registering the Chandra ACIS-I
# data of W51A onto the JWST GO 6151 (Gaia DR3) frame, 2026-12-01.  Feeds chandra_jwst_register.py.
#
# Public data: ObsIDs 2524 (53 ks, 2002-06-17) and 3711 (19 ks, 2002-06-18), same pointing and roll, archive evt2 as
# delivered (processing N003, DS 8.4.5, CALDB 4.5.2; no reprocessing, no astrometric correction).  ObsID 3840 (W51C) does
# not cover IRS2 or the NIRCam field (nearest event 2.5' from IRS2E, on S4), so it is not used.
#   * 0.5-8 keV images at the native 0.492" sky pixel over the NIRCam mosaic footprint plus ~10" (sky x 3690-4330,
#     y 3610-4450 in the 2524 tangent plane; 3711 differs by 0.2 px);
#   * mkpsfmap (1.5 keV, 39% ECF) for wavdetect's source-size column only;
#   * wavdetect, scales 1-8 px, sigthresh 1e-6 (~0.5 false source per image), no exposure map (so a few spurious
#     detections along the chip gaps are possible; they rarely have a bright NIRCam counterpart, and the matching
#     rejects the rest);
#   * merged: 3711 reprojected onto the 2524 tangent point (reproject_events aspect=none: sky -> RA/Dec -> sky, i.e. the
#     two CXC aspect solutions are taken as they are) and merged with dmmerge.
#
# usage, in a shell with the ciao conda env active (CALDB set):  OUTD=<dir> bash chandra_wavdetect_astrom.sh
set -e
: "${OUTD:?}"
mkdir -p "$OUTD"; cd "$OUTD"
D=/Users/adam/work/w51/chandra
BIN="bin x=3690:4330:1,y=3610:4450:1"
punlearn reproject_events dmmerge dmcopy mkpsfmap wavdetect
reproject_events infile="$D/acisf03711N003_evt2.fits.gz[EVENTS]" outfile=evt_3711_on2524.fits \
  match="$D/acisf02524N003_evt2.fits.gz" aspect=none random=0 clobber=yes
dmmerge infile="$D/acisf02524N003_evt2.fits.gz[EVENTS],evt_3711_on2524.fits[EVENTS]" outfile=evt_merged.fits clobber=yes
for tag in 2524 3711 merged; do
  case $tag in
    merged) E=evt_merged.fits ;;
    *) E=$D/acisf0${tag}N003_evt2.fits.gz ;;
  esac
  echo "== $tag  $E"
  dmcopy "${E}[EVENTS][energy=500:8000][$BIN]" img_${tag}.fits clobber=yes
  mkpsfmap img_${tag}.fits psf_${tag}.fits energy=1.4967 ecf=0.393 units=arcsec clobber=yes
  wavdetect infile=img_${tag}.fits psffile=psf_${tag}.fits outfile=wav_${tag}.fits scellfile=wav_${tag}.cell \
    imagefile=wav_${tag}.recon defnbkgfile=wav_${tag}.nbkg regfile=wav_${tag}.reg \
    scales="1.0 1.414 2.0 2.828 4.0 5.657 8.0" sigthresh=1e-6 expfile=none interdir=. clobber=yes verbose=0
  dmlist wav_${tag}.fits counts
done
