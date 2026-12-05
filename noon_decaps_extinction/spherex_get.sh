#!/bin/bash
# usage: get.sh CL RA DEC  ; reads urls_CL.txt
cl=$1; ra=$2; dec=$3; mkdir -p /tmp/claude-0/s/147542632975/scratchpad/spx/$cl
cd /tmp/claude-0/s/147542632975/scratchpad/spx
cat urls_$cl.txt | xargs -P 8 -L 1 bash -c 'f='$cl'/$0.fits; [ -s $f ] || for t in 1 2 3; do curl -s -m 300 -o $f "https://irsa.ipac.caltech.edu/$1?center='$ra','$dec'&size=0.55deg" && break; sleep 3; done'
