q() { curl -s -m 1500 "https://datalab.noirlab.edu/tap/sync" --data-urlencode "REQUEST=doQuery" --data-urlencode "LANG=ADQL" --data-urlencode "FORMAT=csv" --data-urlencode "QUERY=$1"; }
cols="glon,glat,mean_mag_g,mean_mag_r,mean_mag_i,mean_mag_z,mean_mag_y,snr_avg_r,snr_avg_z,fracflux_avg_r,fracflux_avg_z,nmag_ok_r,nmag_ok_z"
cut="mean_mag_r<23 AND mean_mag_z<22.5 AND nmag_ok_r>=1 AND nmag_ok_z>=1"
fetch() { q "SELECT $cols FROM decaps_dr2.object WHERE glon BETWEEN $2 AND $3 AND glat BETWEEN $4 AND $5 AND $cut" > $1.csv; echo $1 $(wc -l < $1.csv); }
for i in $(seq 0 7); do b0=$(python3 -c "print(round(-4.16+0.08*$i,3))"); b1=$(python3 -c "print(round(-4.08+0.08*$i,3))"); fetch C1_$i 357.83 358.47 $b0 $b1 & done
for i in $(seq 0 7); do b0=$(python3 -c "print(round(5.24+0.08*$i,3))"); b1=$(python3 -c "print(round(5.32+0.08*$i,3))"); fetch C2_$i 357.23 357.87 $b0 $b1 & done
wait
