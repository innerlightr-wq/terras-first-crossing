#!/bin/sh
set -eu
cd "$(dirname "$0")"
dir=$(mktemp -d)
trap 'rm -rf "$dir"' EXIT
cp proof.cpp cuts.h controls.py expected.txt "$dir"
cd "$dir"
g++ -std=c++17 -O3 -Wall -Wextra proof.cpp -lgmpxx -lgmp -o proof
python3 controls.py
./proof 0 12 > run.txt
./proof 13 13 >> run.txt
./proof 14 14 >> run.txt
diff -u expected.txt run.txt
awk '/^r / {if($2==13 || $2==14){a[$2]=$10; b[$2]=$12}else{a[0]=$10; b[0]=$12}} END {print "Trials", a[0]+a[13]+a[14], "passing filters", b[0]+b[13]+b[14]}' run.txt
tail -1 run.txt
echo "Exact replay passed."
