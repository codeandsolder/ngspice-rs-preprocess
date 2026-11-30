#!/usr/bin/env bash
# Extract scalar preparation observations from the external official
# 504.12.1 reference. The reference code itself is not distributed here.
set -euo pipefail
export LC_ALL=C
archive=$(realpath "$1")
compiler=$(realpath "$2")
output=$(realpath "${3:-$(dirname -- "${BASH_SOURCE[0]}")}")
oracle=$(command -v ngspice)
version=$("$oracle" -v)
[[ $version == *"ngspice-47 :"* ]]
printf '%s  %s\n' 17056001d10896dbc8c6f4816d501f8d10210186b3ae245837403253382d298c "$archive" | sha256sum --check
scratch=$(mktemp -d)
trap 'rm -rf -- "$scratch"' EXIT
cd "$scratch"
tar xzf "$archive"
# The upstream archive expects the simulator's discipline header.
printf '`include "disciplines.vams"\n' > vacode/discipline.h
# Add observation-only outputs; no physical expressions are modified.
fields='Tk Tamb Vt VDE_T VDC_T VDS_T CJE_TM CJC_TM CJS_TM XP_T RE_TM RBC_TM RBV_TM RCCxx_TM RCCex_TM RCCin_TM RCV_TM BF_T BRI_T IS_TM IK_TM IBF_TM IBR_TM ISS_TM ICSS_TM IKS_TM VEF_T VER_T TAUE_T TAUB_T TEPI_T TAUR_T BnT DEG_T nZEB_T IZEB_TM RTH_Tamb_M KF_M KFN_M CTH_M SCRCV_M IHC_M VGZEB_T'
awk -v fields="$fields" '
    BEGIN { n=split(fields, vars, " ") }
    /^analog begin/ {
        for (i=1; i<=n; i++) {
            printf "(* desc=\"scalar witness %s\" *) real witness_%s;\n", vars[i], vars[i]
            printf "(* desc=\"thermal derivative %s\" *) real witness_d_%s;\n", vars[i], vars[i]
        }
    }
    { print }
    /include "tscaling.inc"/ {
        for (i=1; i<=n; i++) {
            printf "witness_%s = %s;\n", vars[i], vars[i]
            printf "witness_d_%s = ddx(%s, V(dt));\n", vars[i], vars[i]
        }
    }
' vacode/bjt504t.va > vacode/temperature-witness.va
"$compiler" vacode/temperature-witness.va -o witness.osdi
# The second model has independently varied activation energies, material
# coefficients, transit times, parasitics and fractional multiplicity.
custom='tref=5 dta=7 aqbo=.43 ae=.2 ab=1.3 aepi=2.1 aex=.8 ac=1.7 acbl=1.8 dais=.15 dvgbf=.037 dvgbr=.063 vgb=1.12 vgc=1.24 vgj=1.1 vgzeb=1.08 avgeb=.0005 tvgeb=500 dvgte=.08 pe=.36 pc=.47 ps=.38 xp=.22 is=35a ik=.08 bf=180 bri=9 ibf=8f mlf=1.7 ibr=3f izeb=2p nzeb=19 vef=55 ver=3.1 cje=65f cjc=90f cjs=220f vde=.9 vdc=.72 vds=.66 re=4 rbc=20 rbv=15 rcc=8 rcblx=2 rcbli=3 rcv=130 scrcv=1100 ihc=.006 taue=3p taub=6p tepi=35p taur=400p iss=60a icss=7a iks=.0003 as=1.3 asub=1.9 rth=260 cth=4n ath=1.2 af=1.8 kf=17p kfn=24p deg=.04'
printf 'polarity\tambient_c\trise\tmult\tvariant' > temperature.tsv
for field in $fields; do printf '\t%s' "$field" >> temperature.tsv; done
for field in $fields; do printf '\td_%s' "$field" >> temperature.tsv; done
printf '\n' >> temperature.tsv
while read -r polarity ambient rise mult variant; do
    extra=''
    if [[ $variant == custom ]]; then extra=$custom; fi
    if [[ $variant == zero_substrate ]]; then extra='iss=0 icss=0'; fi
    cat > case.cir <<DECK
504.12.1 independent temperature preparation
.temp $ambient
Vc c 0 0
Vb b 0 0
Ve e 0 0
Vs s 0 0
Vt t 0 $rise
N1 c b e s t mx
.model mx bjt504tva type=$polarity mult=$mult $extra
.options abstol=1e-18 reltol=1e-9 vntol=1e-10
.control
pre_osdi ./witness.osdi
set numdgt=17
op
DECK
    for field in $fields; do printf 'print @n1[witness_%s]\n' "${field,,}" >> case.cir; done
    for field in $fields; do printf 'print @n1[witness_d_%s]\n' "${field,,}" >> case.cir; done
    printf 'quit\n.endc\n.end\n' >> case.cir
    "$oracle" -b case.cir > case.log 2>&1 || { cat case.log >&2; exit 1; }
    printf '%s\t%s\t%s\t%s\t%s' "$polarity" "$ambient" "$rise" "$mult" "$variant" >> temperature.tsv
    awk -v fields="$fields" '
        BEGIN { n=split(fields, vars, " ") }
        /^@n1\[witness_/ && $2=="=" {
            key=$1; sub(/^@n1\[witness_/, "", key); sub(/\]$/, "", key)
            values[key]=$3; count[key]++
        }
        END {
            for (k=0; k<=1; k++) for (i=1; i<=n; i++) {
                key=(k==0?"":"d_") tolower(vars[i])
                if (count[key]!=1 || values[key] !~ /^[+-]?[0-9.]+([eE][+-]?[0-9]+)?$/) exit 1
                printf "\t%s", values[key]
            }
            print ""
        }
    ' case.log >> temperature.tsv
done <<'CASES'
1 -55 0 1 default
1 25 0 1 default
1 27 0 1 default
-1 27 0 2.5 default
1 125 0 1 default
1 250 0 1 default
-1 260 0 1 default
1 -40 0 .75 custom
-1 25 50 2.3 custom
1 125 80 3.75 custom
-1 250 0 1.5 custom
1 27 0 2 zero_substrate
CASES
cp temperature.tsv "$output/temperature.tsv"
