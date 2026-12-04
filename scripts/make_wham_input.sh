#!/usr/bin/env bash
# make_wham_input.sh - WHAM input for a run set up with make_umbrella_windows_1gap.py --project
# Run in the project folder (the one with restraints/, windows/, pmf_window.in):
#     bash make_wham_input.sh
# For every window that FINISHED it writes
#     windows/<name>/<name>_wham.dat      time (ps)  z of the pulled ion (field 7 of the .dist)
# and one metadata file
#     wham_metadata.dat                   <file> <centre> <k = 2 x rk2>
set -euo pipefail
OUT=${OUT:-wham_metadata.dat}
[[ -d restraints && -d windows && -f pmf_window.in ]] || { echo "ERROR: run this in the project folder" >&2; exit 1; }
DT=$(grep -oP '^\s*dt\s*=\s*\K[0-9.]+' pmf_window.in | head -1)
: > "$OUT"
n=0; skip=0
for rst in $(ls restraints/window_*.RST | sort -V); do
    name=$(basename "$rst" .RST); w=windows/$name
    if [[ ! -f $w/$name.ncrst || ! -f $w/$name.dist ]]; then echo "  $name: not finished - left out"; skip=$((skip+1)); continue; fi
    centre=$(grep -m1 -oP '^\s*r2\s*=\s*\K[-0-9.]+' "$rst")
    rk2=$(grep -m1 -oP '^\s*rk2\s*=\s*\K[0-9.]+' "$rst")
    awk -v dt="$DT" 'NR>1 && $1!=last {print $1*dt, $7; last=$1}' "$w/$name.dist" > "$w/${name}_wham.dat"
    echo "$w/${name}_wham.dat $centre $(python3 -c "print(2*float('$rk2'))")" >> "$OUT"
    printf "  %-24s centre %8s  k %5s  %6d rows  %.2f ns\n" "$name" "$centre" "$(python3 -c "print(2*float('$rk2'))")" \
        "$(wc -l < "$w/${name}_wham.dat")" "$(tail -1 "$w/${name}_wham.dat" | awk '{print $1/1000}')"
    n=$((n+1))
done
echo "wrote $OUT: $n windows ($skip not finished), dt $DT ps"
