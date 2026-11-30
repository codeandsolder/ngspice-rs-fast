#!/usr/bin/env bash
# Independent full-port witnesses using the official, unmodified 504.12.1
# Verilog-A device, with its internal electrical nodes solved by ngspice.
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
printf '`include "disciplines.vams"\n' > vacode/discipline.h
"$compiler" vacode/bjt504.va -o reference.osdi
printf 'case\tpolarity\ttemp\tmodel_mult\tarea\tm\trcblx\trcbli\tc\tb\te\ts\tcolumn\tfreq\tic\tib\tie\tis\tyc_real\tyc_imag\tyb_real\tyb_imag\tye_real\tye_imag\tys_real\tys_imag\n' > ports.tsv
printf 'case\tfrequency\tnoise_amplitude\n' > noise.tsv
while read -r label polarity temp model_mult area m rcblx rcbli c b e s; do
    mult=$(awk -v a="$area" -v m="$m" -v n="$model_mult" 'BEGIN { printf "%.17g", a*m*n }')
    nodes=(c b e s)
    voltages=("$c" "$b" "$e" "$s")
    for i in "${!voltages[@]}"; do
        voltages[$i]=$(awk -v v="${voltages[$i]}" -v p="$polarity" 'BEGIN { printf "%.17g", v*p }')
    done
    for column in "${!nodes[@]}"; do
        for freq in 1e6 1e9; do
            {
                printf '504.12.1 circuit port witness\n.temp %s\n' "$temp"
                for i in "${!nodes[@]}"; do
                    ac=0
                    if [[ $i == "$column" ]]; then ac=1; fi
                    printf 'v%s %s 0 %s AC %s\n' "${nodes[$i]}" "${nodes[$i]}" "${voltages[$i]}" "$ac"
                done
                printf 'N1 c b e s mx\n.model mx bjt504va type=%s mult=%s rcblx=%s rcbli=%s exmod=0 exphi=0 tref=27 cbeo=25f cbco=31f\n' "$polarity" "$mult" "$rcblx" "$rcbli"
                printf 'Hout out 0 vc 1\n.options abstol=1e-18 reltol=1e-9 vntol=1e-10 gmin=1e-13\n.control\npre_osdi ./reference.osdi\nset numdgt=17\nset wr_singlescale\nop\nwrdata dc.dat i(vc) i(vb) i(ve) i(vs)\nac lin 1 %s %s\nwrdata ac.dat i(vc) i(vb) i(ve) i(vs)\n' "$freq" "$freq"
                if [[ $column == 1 ]]; then
                    printf 'noise v(out) vb lin 1 %s %s\nsetplot noise1\nwrdata noise.dat onoise_spectrum\n' "$freq" "$freq"
                fi
                printf 'quit\n.endc\n.end\n'
            } > case.cir
            rm -f dc.dat ac.dat noise.dat
            "$oracle" -b case.cir > case.log 2>&1 || { cat case.log >&2; exit 1; }
            printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s' "$label" "$polarity" "$temp" "$model_mult" "$area" "$m" "$rcblx" "$rcbli" "${voltages[@]}" "$column" "$freq" >> ports.tsv
            awk 'FNR==NR { if (NF!=5 || FNR!=1) exit 1; for(i=2;i<=5;i++) printf "\t%.17g", -$i; next } { if(NF!=9 || FNR!=1) exit 1; for(i=2;i<=9;i++) printf "\t%.17g", -$i; print "" }' dc.dat ac.dat >> ports.tsv || { cat case.log >&2; exit 1; }
            if [[ $column == 1 ]]; then
                printf '%s\t%s' "$label" "$freq" >> noise.tsv
                awk 'NF!=2 || FNR!=1 || $2 !~ /^[+-]?[0-9.]+([eE][+-]?[0-9]+)?$/ {exit 1} {printf "\t%.17g\n",$2}' noise.dat >> noise.tsv || { cat case.log >&2; exit 1; }
            fi
        done
    done
done <<'CASES'
forward_n 1 27 1 1 1 0 0 1.5 .75 0 -.2
forward_p -1 125 2 1.5 .75 2 3 .9 .69 0 -.1
reverse_n 1 27 .75 2 1.2 2 3 .15 .55 0 -.2
saturated_p -1 27 1.25 1 2 2 3 .1 .7 0 -.1
saturated_n 1 85 1 1 1 2 3 .1 .75 0 -.1
CASES
cp ports.tsv noise.tsv "$output/"
