#!/bin/bash
# usage: gtap.sh "ADQL" outfile   -- async TAP on ESA Gaia archive with retries
Q="$1"; OUT="$2"; B=https://gea.esac.esa.int/tap-server/tap/async
for try in 1 2 3 4 5 6; do
  loc=$(curl -s -m 120 -D - -o /dev/null "$B" --data-urlencode "REQUEST=doQuery" --data-urlencode "LANG=ADQL" --data-urlencode "FORMAT=csv" --data-urlencode "PHASE=RUN" --data-urlencode "QUERY=$Q" | grep -i '^location:' | tr -d '\r' | awk '{print $2}')
  [ -z "$loc" ] && { sleep $((try*10)); continue; }
  for i in $(seq 1 120); do
    ph=$(curl -s -m 60 "$loc/phase"); [ "$ph" = COMPLETED ] && break; [ "$ph" = ERROR ] && break; sleep 5; done
  if [ "$ph" = COMPLETED ]; then curl -s -m 600 -L "$loc/results/result" -o "$OUT"; exit 0; fi
  echo "phase=$ph try=$try" >&2; curl -s -m 60 "$loc/error" | head -c 600 >&2; sleep $((try*10))
done; exit 1
