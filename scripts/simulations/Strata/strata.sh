#Launch with baseline configuration

syss='zimager zspec lris2csu lris2ifu kapa mosfire'
atms="25pGL_25pFA 25pGL_50pFA 25pGL_75pFA 50pGL_25pFA 50pGL_50pFA 50pGL_75pFA 75pGL_25pFA 75pGL_50pFA 75pGL_75pFA "
zas="30"

#override
atms='50pGL_50pFA'
syss='kapa'
for sys in $syss; do
    for atm in $atms; do
        for za in $zas; do
            base="-c strata_${sys}.conf sim.zadeg=${za} atm_mk${atm}.conf " #
            fd="base_ncpa"
            maos $base -o strata/${sys}/za${za}/${atm}/${fd} -G1 -d
        done
    done
done