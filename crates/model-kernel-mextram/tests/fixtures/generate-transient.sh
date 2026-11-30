#!/usr/bin/env bash
# Independent time-domain clamp currents, with changing electrical and thermal coordinates.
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
awk '
    /^module / { sub(/\);/, ", e1, b1, b2, c1, c2, c4, c3);") }
    /inout / { sub(/;/, ", e1, b1, b2, c1, c2, c4, c3;") }
    { print }
' vacode/bjt504t.va > vacode/transient-witness.va
"$compiler" vacode/transient-witness.va -o witness.osdi
nodes=(c b e s dt e1 b1 b2 c1 c2 c4 c3)
vectors=$(printf ' i(v%s)' "${nodes[@]}")
printf 'case\tstep_ps\ttime\trow\tcoordinate\trate\tcurrent\n' > transient.tsv
for polarity in 1 -1; do
    if [[ $polarity == 1 ]]; then
        name=npn; ambient=27; mult=1
    else
        name=pnp; ambient=75; mult=2.5
    fi
    start=(1.5 .66 0 -.2 10 .01 .65 .64 1.3 1.2 1.35 1.4)
    finish=(.8 .83 .02 -.1 30 .04 .82 .81 .55 .5 .62 .7)
    for step in 2.5 1.25; do
    {
        printf '504.12.1 transient witness\n.temp %s\n' "$ambient"
        for ((i=0;i<12;i++)); do
            node=${nodes[i]}
            a=${start[i]}; b=${finish[i]}
            if [[ $node != dt ]]; then
                a=$(awk -v v="$a" -v p="$polarity" 'BEGIN { printf "%.17g", v*p }')
                b=$(awk -v v="$b" -v p="$polarity" 'BEGIN { printf "%.17g", v*p }')
            fi
            printf 'v%s %s 0 PWL(0 %s 1n %s)\n' "$node" "$node" "$a" "$b"
        done
        printf 'N1 %s mx\n' "${nodes[*]}"
        printf '.model mx bjt504tva type=%s mult=%s rcblx=2 rcbli=3 cbeo=25f cbco=31f dta=7\n' "$polarity" "$mult"
        printf '.options abstol=1e-14 reltol=1e-8 vntol=1e-10 method=gear\n.control\npre_osdi ./witness.osdi\nset numdgt=17\nset wr_singlescale\ntran 20p 1n 0 %sp\nlinearize%s\nwrdata tran.dat%s\nquit\n.endc\n.end\n' "$step" "$vectors" "$vectors"
    } > case.cir
    rm -f tran.dat
    "$oracle" -b case.cir > case.log 2>&1 || { cat case.log >&2; exit 1; }
    awk -v name="$name" -v step="$step" -v nodes="${nodes[*]}" -v start="${start[*]}" -v finish="${finish[*]}" -v p="$polarity" -v ambient="$ambient" '
        BEGIN { split(nodes,n," "); split(start,a," "); split(finish,b," "); next_sample=2e-11 }
        NF!=13 {exit 1}
        $1>=next_sample-1e-20 && count<49 {
            for(i=1;i<=12;i++){
                sign=(n[i]=="dt"?1:p)
                rate=sign*(b[i]-a[i])*1e9
                x=sign*a[i]+rate*$1+(n[i]=="dt"?ambient+273.15+7:0)
                printf "%s\t%s\t%.17g\t%s\t%.17g\t%.17g\t%.17g\n",name,step,$1,n[i],x,rate,-$(i+1)
            }
            next_sample+=2e-11; count++
        }
        END {if(count!=49) exit 1}
    ' tran.dat >> transient.tsv || { cat case.log >&2; exit 1; }
    done
done
cp transient.tsv "$output/transient.tsv"
