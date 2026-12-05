q() { curl -s -m 900 "https://datalab.noirlab.edu/tap/sync" --data-urlencode "REQUEST=doQuery" --data-urlencode "LANG=ADQL" --data-urlencode "FORMAT=csv" --data-urlencode "QUERY=$1"; }
cols="glon,glat,dist_1,dist_2,dist_3,dist_4,dist_5,extinction_1,extinction_2,extinction_3,extinction_4,extinction_5,rv_3,chi2,mag_2,mag_4"
fetch() { # name l0 l1 b0 b1
  q "SELECT $cols FROM decaps_dr2.stellar_inference WHERE glon BETWEEN $2 AND $3 AND glat BETWEEN $4 AND $5" > $1.csv; echo $1 $(wc -l < $1.csv); }
# C1 centre (358.15,-3.87); C2 centre (357.57,5.55); +-0.6 deg, in 0.3 deg strips
for i in 0 1 2 3; do b0=$(python3 -c "print(-4.47+0.3*$i)"); b1=$(python3 -c "print(-4.17+0.3*$i)"); fetch C1_$i 357.55 358.75 $b0 $b1 & done
for i in 0 1 2 3; do b0=$(python3 -c "print(4.95+0.3*$i)"); b1=$(python3 -c "print(5.25+0.3*$i)"); fetch C2_$i 356.97 358.17 $b0 $b1 & done
wait
