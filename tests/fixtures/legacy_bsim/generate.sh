#!/usr/bin/env bash
# Regenerate numerical witnesses from the checked-in reference decks.
set -euo pipefail
export LC_ALL=C
input=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
oracle=$(realpath "$(command -v "${1:-ngspice}")")
version=$("$oracle" -v)
if [[ $version != *"ngspice-47 :"* || $version != *"Compiled with KLU Direct Linear Solver"* ]]; then
    printf 'Reference generation requires ngspice 47 with KLU support\n' >&2
    exit 1
fi
output=$(realpath "${2:-$input}")
scratch=$(mktemp -d)
trap 'rm -rf -- "$scratch"' EXIT
cd "$scratch"

# Preserve source declaration order, independent of ngspice's print ordering.
mapfile -t names < <(awk '$1 ~ /^v[dgb][45][np][fr]$/ {printf "i(%s)\n", $1}' "$input/dc-ac.cir")
(( ${#names[@]} == 24 ))
vectors="${names[*]}"

simulate() {
    "$oracle" -b oracle.cir > oracle.log 2>&1 || { cat oracle.log >&2; return 1; }
}

for stem in dc-ac dc-ac-forward-equivalent; do
    {
        sed '$d' "$input/$stem.cir"
        printf '.control\nset numdgt=17\nop\nprint %s\nac lin 1 1meg 1meg\nprint %s\nquit\n.endc\n.end\n' "$vectors" "$vectors"
    } > oracle.cir
    simulate
    awk -v names="$vectors" '
        BEGIN {
            n=split(names, order, " ")
            for (i=1; i<=n; i++) wanted[order[i]]=1
            print "# ngspice 47 KLU: source, DC A, AC real A, AC imag A"
        }
        $1 in wanted && $2=="=" {
            count[$1]++
            if (count[$1]==1) dc[$1]=$3
            else if (count[$1]==2) {
                value=$0
                sub(/^[^=]*=[[:space:]]*/, "", value)
                if (split(value, parts, ",")!=2) exit 1
                re[$1]=parts[1]; im[$1]=parts[2]
            }
        }
        END {
            for (i=1; i<=n; i++) {
                k=order[i]
                if (count[k]!=2) exit 1
                printf "%s\t%.17e\t%.17e\t%.17e\n", k, dc[k], re[k], im[k]
            }
        }
    ' oracle.log > "$stem.tsv"
done

{
    sed '$d' "$input/tran-forward-equivalent.cir"
    printf '.control\nset wr_singlescale\nset numdgt=17\ntran 0.5n 3u 0 0.5n\nwrdata currents.dat %s\nquit\n.endc\n.end\n' "$vectors"
} > oracle.cir
simulate
awk -v names="$vectors" '
    BEGIN {
        n=split(names, order, " ")
        samples=split("0.5e-6 1.025e-6 1.05e-6 1.075e-6 1.2e-6 2.5e-6", times, " ")
        index_next=1
        print "# ngspice 47 KLU: time s, source, current A"
    }
    {
        if (NF!=n+1 || (NR>1 && $1<=previous[1])) exit 1
        while (NR>1 && index_next<=samples && times[index_next]<=$1) {
            time=times[index_next]+0
            if (time<previous[1]) exit 1
            fraction=(time-previous[1])/($1-previous[1])
            for (i=2; i<=NF; i++) {
                current=previous[i]+fraction*($i-previous[i])
                printf "%.17e\t%s\t%.17e\n", time, order[i-1], current
            }
            index_next++
        }
        for (i=1; i<=NF; i++) previous[i]=$i+0
    }
    END { if (index_next!=samples+1) exit 1 }
' currents.dat > tran-forward-equivalent.tsv

# Derive the noise witness from the same DC bias and model declaration.
# Remove sheet resistance and independently measure drain current at
# three gate biases, instead of using the simulator's cached gm/noise slot.
printf '# ngspice 47 KLU: level, polarity, orientation, drain A, dId/dVg S\n' > noise-dc.tsv
for level in 4 5; do
    for polarity in n p; do
        for direction in f r; do
            label=$level$polarity$direction
            model=mod$level$polarity
            {
                printf 'noise physical witness\n'
                awk -v label="$label" -v model="$model" '
                    $1=="vd" label {print "vd d 0", $4; d++}
                    $1=="vg" label {print "vg g 0", $4; gate=$4; g++}
                    $1=="vb" label {print "vb b 0", $4; b++}
                    $1=="m" label {
                        printf "m1 d g 0 b mm"
                        for (i=7; i<=NF; i++) printf " %s", $i
                        print ""; m++
                    }
                    $1==".model" && $2==model {
                        $2="mm"; sub(/rsh=52([[:space:]]|$)/, "rsh=0 ", $0)
                        print; card++
                    }
                    END {
                        if (d!=1 || g!=1 || b!=1 || m!=1 || card!=1) exit 1
                        print ".options gmin=1e-15 reltol=1e-10 abstol=1e-15 vntol=1e-11"
                        print ".control\nset numdgt=17"
                        printf "alter vg %.17e\nop\nprint i(vd)\n", gate
                        printf "alter vg %.17e\nop\nprint i(vd)\n", gate-1e-5
                        printf "alter vg %.17e\nop\nprint i(vd)\n", gate+1e-5
                        print "quit\n.endc\n.end"
                    }
                ' "$input/dc-ac.cir"
            } > oracle.cir
            simulate
            awk -v level="$level" -v polarity="$polarity" -v direction="$direction" '
                $1=="i(vd)" && $2=="=" { value[++n]=$3+0 }
                END {
                    if (n!=3) exit 1
                    printf "%s\t%s\t%s\t%.17e\t%.17e\n", level, polarity, direction, -value[1], -(value[3]-value[2])/2e-5
                }
            ' oracle.log >> noise-dc.tsv
        done
    done
done
# Only publish reference files after all simulations and shape checks succeed.
for stem in dc-ac dc-ac-forward-equivalent tran-forward-equivalent noise-dc; do
    cp -- "$stem.tsv" "$output/$stem.tsv"
done
