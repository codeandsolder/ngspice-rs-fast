#!/usr/bin/env bash
# Produce independent operating-point witnesses, rather than comparing a
# newly prepared instance to a warm-started native temperature sweep.
set -euo pipefail
if [[ $# != 2 ]]; then
    echo "usage: $0 REFERENCE_DIRECTORY NGSPICE_EXECUTABLE" >&2
    exit 2
fi
root=$(realpath "$1")
simulator=$(realpath "$2")
for model in psp103 bsimcmg bsimbulk diode_cmc; do
    source="$root/numeric-reference/$model/api/circuit.cir"
    destination="$root/fresh-reference/$model"
    mkdir -p "$destination"
    (
        cd "$destination"
        : > temp.dat
        for temperature in -25 25 75 125; do
            deck="op-$temperature.cir"
            {
                sed '/^\.control/,$d' "$source"
                printf '.temp %s\n.control\n' "$temperature"
                printf 'pre_osdi %s/api-prepared/%s.osdi\n' "$root" "$model"
                printf 'set numdgt=17\nset wr_singlescale\nop\nwrdata op-%s.dat v(out)\nquit\n.endc\n.end\n' "$temperature"
            } > "$deck"
            "$simulator" -b "$deck" > "op-$temperature.log" 2>&1
            awk -v t="$temperature" 'NF==2{print t,$2; n++} END{if(n!=1)exit 1}' "op-$temperature.dat" >> temp.dat
        done
    )
done
