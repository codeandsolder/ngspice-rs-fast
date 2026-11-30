#!/usr/bin/env bash
# Full-device time-domain witness; two independently refined Gear trajectories.
set -euo pipefail
export LC_ALL=C
archive=$(realpath "$1")
compiler=$(realpath "$2")
output=$(realpath "${3:-$(dirname -- "${BASH_SOURCE[0]}")}")
oracle=$(command -v ngspice)
[[ $("$oracle" -v) == *"ngspice-47 :"* ]]
printf '%s  %s\n' 17056001d10896dbc8c6f4816d501f8d10210186b3ae245837403253382d298c "$archive" | sha256sum --check
scratch=$(mktemp -d)
trap 'rm -rf -- "$scratch"' EXIT
cd "$scratch"
tar xzf "$archive"
printf '\x60include "disciplines.vams"\n' > vacode/discipline.h
"$compiler" vacode/bjt504.va -o reference.osdi
printf 'polarity\tstep\ttime\tic\tib\tie\tis\n' > transient.tsv
for polarity in 1 -1; do
    for step in 0.02n 0.01n; do
        {
            printf '504.12.1 transient witness\n.temp 27\n'
            awk -v p="$polarity" 'BEGIN {
                printf "vc c 0 %g\nvb b 0 PWL(0 %g 10n %g 20n %g 30n %g)\nve e 0 0\nvs s 0 %g\n", 1.5*p, .65*p, .75*p, .75*p, .65*p, -.2*p
            }'
            printf 'N1 c b e s mx\n.model mx bjt504va type=%s mult=1.5 rcblx=2 rcbli=3 exmod=0 exphi=0 tref=27 cbeo=25f cbco=31f\n' "$polarity"
            printf '.options abstol=1e-18 reltol=1e-8 vntol=1e-10 gmin=1e-13 method=gear\n.control\npre_osdi ./reference.osdi\nset numdgt=17\nset wr_singlescale\ntran 0.2n 30n 0 %s\nlinearize i(vc) i(vb) i(ve) i(vs)\nwrdata trace.dat i(vc) i(vb) i(ve) i(vs)\nquit\n.endc\n.end\n' "$step"
        } > transient.cir
        rm -f trace.dat
        "$oracle" -b transient.cir > transient.log 2>&1 || { cat transient.log >&2; exit 1; }
        awk -v p="$polarity" -v h="$step" 'NF!=5 || $1 !~ /^[+-]?[0-9.]+([eE][+-]?[0-9]+)?$/ {exit 1} {printf "%s\t%s\t%.17g",p,h,$1; for(i=2;i<=5;i++) printf "\t%.17g",-$i; print ""} END {if(NR<100) exit 1}' trace.dat >> transient.tsv || { cat transient.log >&2; exit 1; }
    done
done
cp transient.tsv "$output/"
