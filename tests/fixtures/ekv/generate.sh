#!/usr/bin/env bash
# Execute from a disposable directory containing ekv.osdi built from
# the pinned public revision-15 Verilog-A source. No Rust model used.
set -euo pipefail
export LC_ALL=C
printf 'type\ttemp\tmode\tl\tw\tm\tn\te0\ttheta\tvd\tvg\tvs\tvb\tcolumn\tid\tig\tis\tib\tgd\tcd\tgg\tcg\tgs\tcs\tgb\tcb\n' > ports.tsv
while read -r type temp mode l w m n e0 theta vd vg vs vb; do
    vto=$(awk -v t="$type" 'BEGIN {print 0.5*t}')
    nominal=25
    if [[ $mode == full ]]; then
        nominal=27
        # Public Verilog-A aggregate input geometry compensates for its
        # reference DL/DW convention; the source card uses per-finger L/W.
        rl=2.98u
        rw=7.99u
        if [[ $type == 1 ]]; then
            drain='bp dp'; source='bp sp'
        else
            drain='dp bp'; source='sp bp'
        fi
        network=$(cat <<NET
.func ji(v,iss) {iss*(exp(v/(1.5*0.02586492315346030))-1)}
.func dep(v,c,p,m) {ternary_fcn(v<0.5*p,c*p/(1-m)*(1-(1-v/p)^(1-m)),c*p/(1-m)*(1-0.5^(1-m))+c*0.5^(-m)*(v-0.5*p)+0.5*c*0.5^(-m)*m/(0.5*p)*(v-0.5*p)^2)}
.subckt junction p n params: iss=1e-13 cb=1e-14 cs=1e-14
Bi p n I={ji(v(p,n),iss)}
Bq q 0 V={1e12*(dep(v(p,n),cb,0.8,0.5)+dep(v(p,n),cs,0.7,0.33)+3e-9*ji(v(p,n),iss))}
Cq q 0 1p
Fq p n Bq -1
.ends junction
N1 dp gp sp bp ekv
Rd d dp 8.5
Rg g gp 14.5
Rs s sp 6.5
Rb b bp 21.5
Rds dp sp 250k
Xda $drain junction iss=4e-13 cb=6e-14 cs=1e-14
Xsa $source junction iss=6e-13 cb=8e-14 cs=2e-14
Cgd gp dp 8e-16
Cgs gp sp 1.6e-15
Cgb gp bp 1.8e-15
NET
)
    else
        rl=$l; rw=$w
        network='N1 d g s b ekv'
    fi
    for col in 0 1 2 3; do
        cat > case.cir <<DECK
EKV independent four-port circuit
.temp $temp
.options abstol=1e-22 reltol=1e-10 vntol=1e-12 gmin=1e-30
.model ekv ekv_va type=$type vto=$vto l=$rl w=$rw m=$m ns=$n tnom=$nominal e0=$e0 theta=$theta xd_js=0 xd_jsw=0 xd_jswg=0 xd_cj=0 xd_cjsw=0 xd_cjswg=0
Vd d 0 $vd AC $((col == 0))
Vg g 0 $vg AC $((col == 1))
Vs s 0 $vs AC $((col == 2))
Vb b 0 $vb AC $((col == 3))
$network
.control
pre_osdi ./ekv.osdi
set wr_singlescale
set numdgt=16
op
wrdata case-op.tsv i(vd) i(vg) i(vs) i(vb)
ac lin 1 1e6 1e6
wrdata case-ac.tsv i(vd) i(vg) i(vs) i(vb)
quit
.endc
.end
DECK
        ngspice -b case.cir > case.log 2>&1
        test "$(wc -l < case-op.tsv)" -eq 1
        test "$(wc -l < case-ac.tsv)" -eq 1
        printf '%s\t' "$type" "$temp" "$mode" "$l" "$w" "$m" "$n" "$e0" "$theta" "$vd" "$vg" "$vs" "$vb" "$col" >> ports.tsv
        awk '{for(i=2;i<=5;i++) printf "%.17g\t",-$i}' case-op.tsv >> ports.tsv
        awk '{for(i=2;i<=9;i++) printf "%.17g%s", (i%2==0?-$i:-$i/(2*atan2(0,-1)*$1)), (i==9?"\n":"\t")}' case-ac.tsv >> ports.tsv
    done
done <<'CASES'
1 27 bare 1e-6 10e-6 1 1 1e8 0 1 0.75 0 0
1 -40 bare 2e-6 4e-6 1 1 1e8 0 0.1 0.35 0 -0.2
1 125 bare 0.18e-6 2e-6 1 1 1e8 0 1.8 1.2 0 -0.3
1 27 bare 1e-6 10e-6 1 1 0 0.2 1 1.4 0 0
1 27 bare 1e-6 10e-6 1 1 1e8 0 -0.8 0.8 0.1 -0.3
1 27 bare 1e-6 10e-6 1 1 1e8 0 0 0.5 0 0
1 27 bare 1e-6 10e-6 1 1 1e8 0 1 -0.25 0 0
-1 27 bare 1e-6 10e-6 1 1 1e8 0 -1 -0.75 0 0
-1 125 bare 0.18e-6 2e-6 1 1 0 0.2 0.5 -1.2 -0.1 0.3
1 27 bare 1e-6 10e-6 1 1 1e8 0 8 1 0 0
1 27 full 1e-6 4e-6 2 3 1e8 0 1.01 0.8 0.02 -0.21
1 27 full 1e-6 4e-6 2 3 1e8 0 -0.15 0.9 0.1 0.25
-1 27 full 1e-6 4e-6 2 3 1e8 0 -1.02 -0.8 0.03 0.2
-1 27 full 1e-6 4e-6 2 3 1e8 0 0.14 -0.9 -0.11 -0.27
CASES
