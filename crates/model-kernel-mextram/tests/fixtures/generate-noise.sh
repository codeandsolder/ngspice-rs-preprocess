#!/usr/bin/env bash
# Independent nodal spectral witnesses, measured using ideal current sensing
# and a noiseless complex linear combination (including quadrature).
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
# The model's native electrical/thermal equations remain unchanged; only
# expose the existing internal nodes to ideal clamps.
awk '
    /^module / { sub(/dt\);/, "dt, e1, b1, b2, c1, c2, c3, c4);") }
    /inout c, b, e, s, dt;/ { sub(/dt;/, "dt, e1, b1, b2, c1, c2, c3, c4;") }
    { print }
' vacode/bjt504t.va > vacode/noise-witness.va
"$compiler" vacode/noise-witness.va -o witness.osdi
printf 'case\tpolarity\tambient_c\tmult\tkc\tfrequency\tfirst\tsecond\tweight\tdensity\n' > noise.tsv
printf 'case\tnode\tcoordinate\n' > noise-bias.tsv
while read -r name polarity ambient mult kc c b e s t e1 b1 b2 c1 c2 c3 c4; do
    nodes=(c b e s dt e1 b1 b2 c1 c2 c3 c4)
    values=("$c" "$b" "$e" "$s" "$t" "$e1" "$b1" "$b2" "$c1" "$c2" "$c3" "$c4")
    for index in "${!nodes[@]}"; do
        node=${nodes[index]}
        value=${values[index]}
        coordinate=$(awk -v v="$value" -v p="$polarity" -v n="$node" -v a="$ambient" 'BEGIN { printf "%.17g", (n=="dt"?v+a+273.15+7:v*p) }')
        printf '%s\t%s\t%s\n' "$name" "$node" "$coordinate" >> noise-bias.tsv
    done
    for frequency in 1e3 1e9 1e11; do
        capacitance=$(awk -v f="$frequency" 'BEGIN { printf "%.17g", 1/(2*atan2(0,-1)*f) }')
        while read -r first second weight; do
            {
                printf '504.12.1 independent noise witness\n.temp %s\n' "$ambient"
                for index in "${!nodes[@]}"; do
                    node=${nodes[index]}
                    value=${values[index]}
                    if [[ $node != dt ]]; then value=$(awk -v v="$value" -v p="$polarity" 'BEGIN { printf "%.17g", v*p }'); fi
                    ac=0
                    if [[ $node == "$first" ]]; then ac=1; fi
                    printf 'v%s %s 0 %s AC %s\n' "$node" "$node" "$value" "$ac"
                done
                printf 'N1 %s mx\n' "${nodes[*]}"
                printf '.model mx bjt504tva type=%s mult=%s rcblx=2 rcbli=3 cbeo=25f cbco=31f dta=7 xibi=.25 kc=%s ke=.7 ftaun=.4 kavl=1\n' "$polarity" "$mult" "$kc"
                if [[ $second == none ]]; then
                    printf 'Hmain out 0 v%s 1\n' "$first"
                else
                    printf 'Hmain x 0 v%s 1\nHsecond y 0 v%s 1\n' "$first" "$second"
                    if [[ $weight == phase ]]; then
                        # Gain 1/(1+j) at the sampled frequency; no noisy R.
                        printf 'Gphase 0 z y 0 1\nGdamp z 0 z 0 1\nCphase z 0 %s\nEout out x z 0 1\n' "$capacitance"
                    else
                        printf 'Eout out x y 0 1\n'
                    fi
                fi
                printf '.options abstol=1e-18 reltol=1e-9 vntol=1e-10\n.control\npre_osdi ./witness.osdi\nset numdgt=17\nset wr_singlescale\nset sqrnoise\nnoise v(out) v%s lin 1 %s %s\nsetplot noise1\nwrdata noise.dat onoise_spectrum\nquit\n.endc\n.end\n' "$first" "$frequency" "$frequency"
            } > case.cir
            rm -f noise.dat
            "$oracle" -b case.cir > case.log 2>&1 || { cat case.log >&2; exit 1; }
            printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s' "$name" "$polarity" "$ambient" "$mult" "$kc" "$frequency" "$first" "$second" "$weight" >> noise.tsv
            awk 'NF!=2 || NR!=1 || $2 !~ /^[+-]?[0-9.]+([eE][+-]?[0-9]+)?$/ {exit 1} {printf "\t%s\n",$2}' noise.dat >> noise.tsv || { cat case.log >&2; exit 1; }
        done <<'PROBES'
c none real
b none real
e none real
s none real
e1 none real
b1 none real
b2 none real
c1 none real
c2 none real
c3 none real
c4 none real
c2 b2 real
c2 b2 phase
PROBES
    done
done <<'CASES'
forward_n 1 27 1 1 1.5 .82 0 -.2 20 .01 .81 .79 1.3 1.2 1.4 1.35
reverse_p -1 125 2.5 2 .3 .7 0 -.1 15 .01 .69 .68 .15 .2 .25 .18
avalanche_n 1 27 1.5 1 8.5 .82 0 -.2 10 .01 .81 .79 8.3 7.8 8.4 8.35
uncorrelated_n 1 -40 .75 0 .7 .8 0 -.2 0 .01 .79 .77 .5 .4 .6 .55
CASES
cp noise.tsv noise-bias.tsv "$output/"
