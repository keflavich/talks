#!/bin/bash
cl=$1; k=$2; ra=$3; de=$4; f=${cl}_c$k.csv
COLS="source_id,l,b,parallax,parallax_error,pmra,pmdec,pmra_error,pmdec_error,phot_g_mean_mag,bp_rp,ruwe,radial_velocity,radial_velocity_error,grvs_mag,rvs_spec_sig_to_noise,teff,logg,mh,distance_gspphot,ag,ebpminrp,ap_origin,extinction_origin"
[ -s $f ] || /tmp/claude-0/s/147542632975/scratchpad/work/gtap.sh "SELECT $COLS FROM gaiadr4.gaia_source WHERE 1=CONTAINS(POINT(ra,dec),CIRCLE($ra,$de,0.0505)) AND phot_g_mean_mag < 20.3" $f
