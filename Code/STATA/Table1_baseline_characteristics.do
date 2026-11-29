* Table 1. Baseline characteristics of matched participants

version 18
clear all
set more off

global root "`c(pwd)'"
global output "$root/Output"

foreach study in HRS ELSA {
    use "$output/psm_baseline_`study'.dta", clear
    keep if psm_sample == 1

    label define pain_lbl 0 "Comparison group" ///
        1 "First-report group", modify
    label var pain_group "Group"
    label var wealth_imp "Non-housing financial wealth"
    label var drink_imp "Any alcohol use"

    label var cognition_score "Global cognition, raw score"
    label var memory_score "Episodic memory, raw score"
    label var orientation_score "Orientation, raw score"
    label var calculation_score "Third cognitive domain, raw score"
    if "`study'" == "HRS" {
        label var calculation_score "Attention and calculation, raw score"
    }
    if "`study'" == "ELSA" {
        label var calculation_score "Semantic fluency, raw score"
    }

    dtable age_f i.sex_imp i.edu_imp i.wealth_imp i.married_imp ///
        i.smoke_imp i.drink_imp i.hibpe_imp i.diabe_imp ///
        i.hearte_imp i.lunge_imp i.arthre_imp i.cancre_imp ///
        cognition_score memory_score orientation_score calculation_score, ///
        by(pain_group, tests) ///
        nformat(%9.3f mean sd pvalue) ///
        nformat(%9.1f fvpercent) ///
        sformat("(%s%%)" fvpercent)

    collect export "$output/Table1_`study'.xlsx", replace
    collect clear

    putexcel set "$output/Table1_`study'.xlsx", modify
    putexcel C1=("") D1=("") E1=("")
    putexcel save
}
