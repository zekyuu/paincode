* Table S7. Matched-pair and follow-up coverage sensitivity analyses

version 18
clear all
set more off
set maxvar 30000
set varabbrev off

global root "`c(pwd)'"
global output "$root/Output"

global controls "c.age_f i.sex_imp i.edu_imp i.wealth_imp"
global controls "$controls i.married_imp i.smoke_imp i.drink_imp"
global controls "$controls i.hibpe_imp i.diabe_imp i.hearte_imp"
global controls "$controls i.lunge_imp i.arthre_imp i.cancre_imp"

tempfile results
postfile result str8 cohort str48 model str55 contrast ///
    double estimate lower upper p int imputations ///
    long observations_min observations_max using `results', replace

use "$output/two_cohorts_mi_psm_long.dta", clear

foreach study in HRS ELSA {

    quietly mi estimate, post esampvaryok dots: mixed cognitive_z ///
        c.time##i.pain_group c.time_after_pain $controls ///
        if cohort == "`study'" & psm_sample == 1 ///
        || pid_num: c.time, covariance(unstructured) ///
            mle vce(cluster pair_id)

    local M = e(M_mi)
    local N_min = e(N_min_mi)
    local N_max = e(N_max_mi)
    quietly lincom time_after_pain
    post result ("`study'") ("Matched-pair cluster-robust SE") ///
        ("Within-pain-group slope change") ///
        (r(estimate)) (r(lb)) (r(ub)) (r(p)) ///
        (`M') (`N_min') (`N_max')
    quietly lincom 1.pain_group#c.time + time_after_pain
    post result ("`study'") ("Matched-pair cluster-robust SE") ///
        ("Post-report between-group slope difference") ///
        (r(estimate)) (r(lb)) (r(ub)) (r(p)) ///
        (`M') (`N_min') (`N_max')

    quietly mi estimate, post esampvaryok dots: mixed cognitive_z ///
        c.time##i.pain_group c.time_after_pain $controls ///
        if cohort == "`study'" & psm_sample == 1 & ///
            pair_covered == 1 ///
        || pid_num: c.time, covariance(unstructured) mle

    local M = e(M_mi)
    local N_min = e(N_min_mi)
    local N_max = e(N_max_mi)
    quietly lincom time_after_pain
    post result ("`study'") ("Control observed at/after paired report") ///
        ("Within-pain-group slope change") ///
        (r(estimate)) (r(lb)) (r(ub)) (r(p)) ///
        (`M') (`N_min') (`N_max')
    quietly lincom 1.pain_group#c.time + time_after_pain
    post result ("`study'") ("Control observed at/after paired report") ///
        ("Post-report between-group slope difference") ///
        (r(estimate)) (r(lb)) (r(ub)) (r(p)) ///
        (`M') (`N_min') (`N_max')
}

postclose result
use `results', clear
label var cohort "Cohort"
label var model "Sensitivity model"
label var contrast "Term or slope contrast"
label var estimate "Estimate"
label var lower "95% CI lower"
label var upper "95% CI upper"
label var p "P value"
label var imputations "Imputations"
label var observations_min "Person-waves, minimum"
label var observations_max "Person-waves, maximum"
save "$output/model_specification_sensitivity.dta", replace

gen str12 p_display = string(p, "%9.3f")
replace p_display = "<0.001" if p < .001 & !mi(p)
drop p
rename p_display p
label var p "P value"
order cohort model contrast estimate lower upper p ///
    imputations observations_min observations_max
export excel using "$output/TableS7_model_specification.xlsx", ///
    firstrow(varlabels) replace
