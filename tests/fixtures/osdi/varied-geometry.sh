#!/usr/bin/env bash
# Independent native-ngspice witness for a second instance geometry.
set -euo pipefail
if [[ $# != 2 ]]; then
    echo "usage: $0 REFERENCE_DIRECTORY NGSPICE_EXECUTABLE" >&2
    exit 2
fi
root=$(realpath "$1")
simulator=$(realpath "$2")
for model in psp103 bsimcmg bsimbulk diode_cmc; do
    source="$root/numeric-reference/$model/api/circuit.cir"
    destination="$root/geometry-reference/$model"
    mkdir -p "$destination"
    (
        cd "$destination"
        case "$model" in
            psp103) geometry='N1 out in 0 0 nch l=0.2u w=5u absource=1p lssource=1u lgsource=1u abdrain=1p lsdrain=1u lgdrain=1u';;
            bsimcmg) geometry='N1 out in 0 0 0 nmos TFIN=15n L=60n NFIN=5 NRS=1 NRD=1 FPITCH=40n';;
            bsimbulk) geometry='N1 out in 0 0 nmos W=50u L=20u';;
            diode_cmc) geometry='N1 out 0 diode AB=50p';;
        esac
        {
            sed -e '/^\.control/,$d' -e "s/^N1 .*/$geometry/" "$source"
            printf '.control\npre_osdi %s/api-prepared/%s.osdi\n' "$root" "$model"
            cat <<'CONTROL'
set numdgt=17
set wr_singlescale
op
wrdata op.dat v(out)
dc Vin 0.1 1.1 0.05
wrdata dc.dat v(out)
dc Vin 0.79999 0.80001 0.00001
wrdata derivative.dat v(out)
ac lin 7 10 100Meg
wrdata ac.dat v(out)
tran 1n 100n 0 1n
linearize v(out)
wrdata tran.dat v(out)
quit
.endc
.end
CONTROL
        } > circuit.cir
        "$simulator" -b circuit.cir > circuit.log 2>&1
        for data in op dc derivative ac tran; do
            test -s "$data.dat"
        done
    )
done
