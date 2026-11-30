#!/usr/bin/env bash
# Pin internal node voltages of the independent reference, retaining all
# constitutive equations. Extract local values and two voltage Jacobians.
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
fields='Ic1c2 Iqs xi_w p0star pW eVb2c2star Vjunc Vch Icap_IHC Vte Vtc Qte Qte_s Qtc Qtex XQtex Qts dQteVb2e1 If Ir In Ib1 Ib1_s Ib2 Rb2 Ib1b2 qBI qBQ n0 nB Qe_qs Qe Qbe Qbc Qepi Qb1b2 Ib3 Iex XIex Isub XIsub Isf Qex XQex Fex Iavl Gem Izteb'
awk -v fields="$fields" '
    BEGIN { n=split(fields, vars, " ") }
    /^module / { sub(/dt\);/, "dt, e1, b1, b2, c1, c2, c3, c4);") }
    /inout c, b, e, s, dt;/ { sub(/dt;/, "dt, e1, b1, b2, c1, c2, c3, c4;") }
    /^analog begin/ {
        for (i=1; i<=n; i++) {
            printf "(* desc=\"scalar witness %s\" *) real witness_%s;\n", vars[i], vars[i]
            printf "(* desc=\"collector derivative %s\" *) real witness_dc_%s;\n", vars[i], vars[i]
            printf "(* desc=\"emitter derivative %s\" *) real witness_de_%s;\n", vars[i], vars[i]
        }
    }
    { print }
    /include "evaluate.inc"/ {
        for (i=1; i<=n; i++) {
            printf "witness_%s = %s;\n", vars[i], vars[i]
            printf "witness_dc_%s = -TYPE*ddx(%s, V(c2));\n", vars[i], vars[i]
            printf "witness_de_%s = -TYPE*ddx(%s, V(e1));\n", vars[i], vars[i]
        }
    }
' vacode/bjt504t.va > vacode/local-witness.va
"$compiler" vacode/local-witness.va -o witness.osdi
printf 'polarity\tambient_c\tmult\tvariant\tbe\tside\tbc\tdrop\text\touter\tsub' > local.tsv
for prefix in '' dc_ de_; do
    for field in $fields; do printf '\t%s%s' "$prefix" "$field" >> local.tsv; done
done
printf '\n' >> local.tsv
while read -r polarity ambient mult variant be side bc drop ext outer sub; do
    extra=''
    if [[ $variant == custom ]]; then extra='pe=.31 pc=.65 ps=.42 xp=.17 mc=.73 xcje=.13 xcjc=.28 xext=.22 vde=.84 vdc=.61 vds=.55 cje=112f cjc=49f cjs=150f rcv=95 scrcv=870 ihc=.007 axi=.12 deg=.04 xrec=.17 xibi=.28 mtau=1.3 ke=.75 xqb=.23 exavl=1 izeb=2p nzeb=19'; fi
    if [[ $variant == basic ]]; then extra='exmod=0 exsub=1 icss=12a'; fi
    if [[ $variant == limited ]]; then extra='exmod=1 exsub=1 icss=12a'; fi
    if [[ $variant == unlimited ]]; then extra='exmod=2 exsub=1 icss=12a'; fi
    # Clamp the normalized internal coordinates; use exact decimal printing.
    awk -v p="$polarity" -v be="$be" -v side="$side" -v bc="$bc" -v drop="$drop" -v ext="$ext" -v outer="$outer"  -v substrate="$sub" '
        BEGIN {
            e1=-be; b1=e1+side; c1=-bc; c2=c1-drop
            b=b1+.01; c4=b1-ext; c3=b-outer
            printf "Ve1 e1 0 %.17g\nVb1 b1 0 %.17g\nVb2 b2 0 0\n",p*e1,p*b1
            printf "Vc1 c1 0 %.17g\nVc2 c2 0 %.17g\nVc3 c3 0 %.17g\nVc4 c4 0 %.17g\n",p*c1,p*c2,p*c3,p*c4
            printf "Ve e 0 %.17g\nVb b 0 %.17g\nVc c 0 %.17g\nVs s 0 %.17g\n",p*(e1-.01),p*b,p*(c3+.01),p*(c1+substrate)
        }
    ' > nodes.inc
    cat > case.cir <<DECK
504.12.1 independent local constitutive reference
.temp $ambient
.include nodes.inc
Vt t 0 0
N1 c b e s t e1 b1 b2 c1 c2 c3 c4 mx
.model mx bjt504tva type=$polarity mult=$mult rcblx=2 rcbli=3 $extra
.options abstol=1e-18 reltol=1e-9 vntol=1e-10
.control
pre_osdi ./witness.osdi
set numdgt=17
op
DECK
    for prefix in '' dc_ de_; do
        for field in $fields; do printf 'print @n1[witness_%s%s]\n' "$prefix" "${field,,}" >> case.cir; done
    done
    printf 'quit\n.endc\n.end\n' >> case.cir
    "$oracle" -b case.cir > case.log 2>&1 || { cat case.log >&2; exit 1; }
    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s' "$polarity" "$ambient" "$mult" "$variant" "$be" "$side" "$bc" "$drop" "$ext" "$outer" "$sub" >> local.tsv
    awk -v fields="$fields" '
        BEGIN { n=split(fields, vars, " "); split("value dc_ de_", prefixes, " ") }
        /^@n1\[witness_/ && $2=="=" {
            key=$1; sub(/^@n1\[witness_/, "", key); sub(/\]$/, "", key)
            values[key]=$3; count[key]++
        }
        END {
            for (k=1; k<=3; k++) for (i=1; i<=n; i++) {
                key=(k==1?"":prefixes[k]) tolower(vars[i])
                if (count[key]!=1 || values[key] !~ /^[+-]?[0-9.]+([eE][+-]?[0-9]+)?$/) {
                    print "Invalid reference output: " key > "/dev/stderr"; exit 1
                }
                printf "\t%s", values[key]
            }
            print ""
        }
    ' case.log >> local.tsv || { cat case.log >&2; exit 1; }
done <<'CASES'
1 27 1 default .75 .76 -.3 .02 -.32 -.33 -.4
1 27 1 default .75 .76 -.3 -.02 -.32 -.33 -.4
1 27 1 default .8 .82 .5 .05 .45 .46 -.3
1 27 1 default .85 .88 .65 .2 .64 .63 .05
1 27 1 default .7 .72 .65 -.15 .64 .63 .05
1 27 1 default .7 .72 .65 0 .64 .63 .05
1 27 1 default .7 .72 .65 .000001 .64 .63 .05
1 27 1 default .7 .72 .65 -.000001 .64 .63 .05
1 27 1 default -.1 -.11 -2 .001 -2.1 -2.2 -1
-1 -40 2.3 default .75 .76 .2 .1 .3 .4 -.2
-1 125 3.75 custom .65 .7 .2 -.1 .5 .4 .1
1 125 .8 custom .9 .95 .55 .08 .65 .75 .4
1 250 1.5 custom .3 .35 -.2 -.03 -.4 -.5 -.5
1 27 1 default 1.3 1.2 .9 .3 .8 .7 .7
1 27 1 custom -2 -1.99 -1 -.1 -.9 -.8 -.5
-1 27 2 custom .03 .02 .001 -.001 -.001 -.002 -.01
1 27 1 basic .7 .72 .6 -.05 .65 .75 .1
1 27 1 limited .7 .72 .6 -.05 .65 .75 .1
1 27 1 unlimited .7 .72 .6 -.05 .65 .75 .1
-1 125 2 basic .7 .71 .3 .01 .4 .6 .45
-1 125 2 limited .7 .71 .3 .01 .4 .6 .45
-1 125 2 unlimited .7 .71 .3 .01 .4 .6 .45
1 27 1 default .9 .91 -6 .3 -6.1 -6.2 -1
1 27 1 custom 1.1 1.12 -8 1.2 -8.1 -8.2 -2
-1 125 2 custom .9 .91 -5 .3 -5.1 -5.2 -1
1 27 1 custom -5 -4.98 -.2 -.03 -.1 -.2 -.3
-1 125 2.5 custom -3 -2.97 .1 .02 .2 .3 -.5
1 27 1 custom -.000001 .009999 -.1 -.01 -.2 -.3 -.4
CASES
cp local.tsv "$output/local.tsv"
