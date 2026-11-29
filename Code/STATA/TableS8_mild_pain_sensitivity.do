* Table S8. Mild pain included in the pain-report group

version 18
clear all
set more off
set maxvar 30000
set varabbrev off

global root "`c(pwd)'"
global output "$root/Output"

do "Code/STATA/00_prepare_analysis_data.do" mild

global root "`c(pwd)'"
global output "$root/Output"
global controls "c.age_f i.sex_imp i.edu_imp i.wealth_imp"
global controls "$controls i.married_imp i.smoke_imp i.drink_imp"
global controls "$controls i.hibpe_imp i.diabe_imp i.hearte_imp"
global controls "$controls i.lunge_imp i.arthre_imp i.cancre_imp"

tempfile results
postfile result str8 cohort str48 contrast double estimate lower upper p ///
    int imputations using `results', replace

use "$output/mild_sensitivity/two_cohorts_mi_psm_long.dta", clear

foreach study in HRS ELSA {
    quietly mi estimate, post esampvaryok dots: mixed cognitive_z ///
        c.time##i.pain_group c.time_after_pain $controls ///
        if cohort == "`study'" & psm_sample == 1 ///
        || pid_num: c.time, covariance(unstructured) mle

    local M = e(M_mi)
    quietly lincom time_after_pain
    post result ("`study'") ("Within-pain-group slope change") ///
        (r(estimate)) (r(lb)) (r(ub)) (r(p)) (`M')
    quietly lincom 1.pain_group#c.time + time_after_pain
    post result ("`study'") ("Post-report between-group slope difference") ///
        (r(estimate)) (r(lb)) (r(ub)) (r(p)) (`M')
}

postclose result
use `results', clear
label var cohort "Cohort"
label var contrast "Slope contrast"
label var estimate "Estimate, SD/year"
label var lower "95% CI lower"
label var upper "95% CI upper"
label var p "P value"
label var imputations "Imputations"
save "$output/mild_pain_sensitivity.dta", replace
export excel using "$output/TableS8_mild_pain_sensitivity.xlsx", ///
    firstrow(varlabels) replace
