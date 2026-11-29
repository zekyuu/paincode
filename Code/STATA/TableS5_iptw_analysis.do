* Table S5. Inverse probability weighted cognitive trajectory analysis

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
postfile result str8 cohort str16 outcome str55 parameter ///
    double estimate lower upper p int imputations ///
    long observations_min observations_max using `results', replace

use "$output/two_cohorts_mi_psm_long.dta", clear

* Fit weighted linear models with person-clustered standard errors.
foreach study in HRS ELSA {
    foreach outcome in cognitive_z orientation_z calculation_z memory_z {

        quietly mi estimate, post esampvaryok dots: regress `outcome' ///
            c.time##i.pain_group c.time_after_pain $controls ///
            if cohort == "`study'" & !mi(iptw) [pweight=iptw], ///
            vce(cluster pid_num)

        local M = e(M_mi)
        local N_min = e(N_min_mi)
        local N_max = e(N_max_mi)

        quietly lincom 1.pain_group
        post result ("`study'") ("`outcome'") ("Baseline difference") ///
            (r(estimate)) (r(lb)) (r(ub)) (r(p)) ///
            (`M') (`N_min') (`N_max')

        quietly lincom 1.pain_group#c.time
        post result ("`study'") ("`outcome'") ("Pre-report between-group slope difference") ///
            (r(estimate)) (r(lb)) (r(ub)) (r(p)) ///
            (`M') (`N_min') (`N_max')

        quietly lincom time_after_pain
        post result ("`study'") ("`outcome'") ("Within-pain-group slope change") ///
            (r(estimate)) (r(lb)) (r(ub)) (r(p)) ///
            (`M') (`N_min') (`N_max')

        quietly lincom 1.pain_group#c.time + time_after_pain
        post result ("`study'") ("`outcome'") ///
            ("Post-event between-group slope difference") ///
            (r(estimate)) (r(lb)) (r(ub)) (r(p)) ///
            (`M') (`N_min') (`N_max')
    }
}

postclose result
use `results', clear
recast str30 outcome
replace outcome = "Global cognition" if outcome == "cognitive_z"
replace outcome = "Orientation" if outcome == "orientation_z"
replace outcome = "Attention and calculation" if ///
    outcome == "calculation_z" & cohort == "HRS"
replace outcome = "Semantic fluency" if ///
    outcome == "calculation_z" & cohort == "ELSA"
replace outcome = "Episodic memory" if outcome == "memory_z"
label var cohort "Cohort"
label var outcome "Cognitive outcome"
label var parameter "Parameter"
label var estimate "Estimate"
label var lower "95% CI lower"
label var upper "95% CI upper"
label var p "P value"
label var imputations "Imputations"
label var observations_min "Person-waves, minimum"
label var observations_max "Person-waves, maximum"
save "$output/iptw_estimates.dta", replace
gen str12 p_display = string(p, "%9.3f")
replace p_display = "<0.001" if p < .001 & !mi(p)
drop p
rename p_display p
label var p "P value"
export excel using "$output/TableS5_iptw_analysis.xlsx", ///
    firstrow(varlabels) replace
putexcel set "$output/TableS5_iptw_analysis.xlsx", modify
putexcel D2:F33, nformat("0.000")
putexcel save
