#!/usr/bin/env bash
# Full reduced nodal current residual and AC Jacobian oracle.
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
printf 'case\tcolumn\trow\tcoordinate\tcurrent\tconductance\tcapacitance\n' > network.tsv
while read -r name polarity ambient mult substrate thermal rcblx rcbli c b e s t e1 b1 b2 c1 c2 c4 c3; do
    module=bjt504
    if [[ $substrate == no ]]; then module=bjtd504; fi
    if [[ $thermal == yes ]]; then module+=t; fi
    terminals=(c b e)
    if [[ $substrate == yes ]]; then terminals+=(s); fi
    if [[ $thermal == yes ]]; then terminals+=(dt); fi
    hidden=(e1 b1 b2 c1 c2)
    if [[ $rcbli != 0 ]]; then hidden+=(c4); fi
    if [[ $rcblx != 0 ]]; then hidden+=(c3); fi
    nodes=("${terminals[@]}" "${hidden[@]}")
    values=("$c" "$b" "$e")
    if [[ $substrate == yes ]]; then values+=("$s"); fi
    if [[ $thermal == yes ]]; then values+=("$t"); fi
    values+=("$e1" "$b1" "$b2" "$c1" "$c2")
    if [[ $rcbli != 0 ]]; then values+=("$c4"); fi
    if [[ $rcblx != 0 ]]; then values+=("$c3"); fi
    append=$(printf ', %s' "${hidden[@]}")
    awk -v append="$append" '
        /^module / { sub(/\);/, append ");") }
        /inout / { sub(/;/, append ";") }
        { print }
    ' "vacode/$module.va" > vacode/network-witness.va
    "$compiler" vacode/network-witness.va -o witness.osdi
    width=${#nodes[@]}
    vectors=$(printf ' i(v%s)' "${nodes[@]}")
    for ((column=0;column<width;column++)); do
        {
            printf '504.12.1 reduced nodal reference\n.temp %s\n' "$ambient"
            for ((row=0;row<width;row++)); do
                node=${nodes[row]}
                value=${values[row]}
                if [[ $node != dt ]]; then value=$(awk -v v="$value" -v p="$polarity" 'BEGIN { printf "%.17g", v*p }'); fi
                ac=0
                if [[ $row == "$column" ]]; then ac=1; fi
                printf 'v%s %s 0 %s AC %s\n' "$node" "$node" "$value" "$ac"
            done
            printf 'N1 %s mx\n' "${nodes[*]}"
            printf '.model mx %sva type=%s mult=%s rcblx=%s rcbli=%s cbeo=25f cbco=31f dta=7\n' "$module" "$polarity" "$mult" "$rcblx" "$rcbli"
            printf '.options abstol=1e-18 reltol=1e-9 vntol=1e-10\n.control\npre_osdi ./witness.osdi\nset numdgt=17\nset wr_singlescale\nop\nwrdata dc.dat%s\nac lin 1 1e6 1e6\nwrdata ac.dat%s\nquit\n.endc\n.end\n' "$vectors" "$vectors"
        } > case.cir
        rm -f dc.dat ac.dat
        "$oracle" -b case.cir > case.log 2>&1 || { cat case.log >&2; exit 1; }
        awk -v width="$width" -v name="$name" -v column="$column" -v nodes="${nodes[*]}" -v values="${values[*]}" -v polarity="$polarity" -v ambient="$ambient" '
            BEGIN { split(nodes, labels, " "); split(values, volts, " ") }
            FNR==NR {
                if (NF!=width+1 || FNR!=1) exit 1
                for (i=1;i<=width;i++) dc[i]=-$(i+1)
                next
            }
            {
                if (NF!=2*width+1 || FNR!=1) exit 1
                omega=2*atan2(0,-1)*$1
                for (i=1;i<=width;i++) {
                    coordinate=(labels[i]=="dt" ? volts[i]+ambient+273.15+7 : polarity*volts[i])
                    printf "%s\t%d\t%s\t%.17g\t%.17g\t%.17g\t%.17g\n",name,column,labels[i],coordinate,dc[i],-$(2*i),-$(2*i+1)/omega
                }
            }
        ' dc.dat ac.dat >> network.tsv || { cat case.log >&2; exit 1; }
    done
done <<'CASES'
full_n 1 27 1 yes yes 2 3 1.5 .82 0 -.2 20 .01 .81 .79 1.3 1.2 1.35 1.4
full_p -1 125 2.5 yes yes 2 3 .3 .7 0 -.1 15 .01 .69 .68 .15 .2 .18 .25
collapsed_n 1 27 1 no no 0 0 1.5 .82 0 0 0 .01 .81 .79 1.3 1.2 1.3 1.3
outer_p -1 -40 .75 yes no 2 0 .7 .8 0 -.2 0 .01 .79 .77 .5 .4 .5 .6
inner_n 1 125 3 no yes 0 3 1.5 .82 0 0 50 .01 .81 .79 1.3 1.2 1.4 1.4
CASES
cp network.tsv "$output/network.tsv"
