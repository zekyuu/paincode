* Table S9. Cognitive trajectories with consecutive moderate-to-severe pain reports

version 18
clear all
set more off
set maxvar 30000
set varabbrev off

global root "`c(pwd)'"
global output "$root/Output"

do "Code/STATA/00_prepare_analysis_data.do" persistent

global root "`c(pwd)'"
global output "$root/Output"
global controls "c.age_f i.sex_imp i.edu_imp i.wealth_imp"
global controls "$controls i.married_imp i.smoke_imp i.drink_imp"
global controls "$controls i.hibpe_imp i.diabe_imp i.hearte_imp"
global controls "$controls i.lunge_imp i.arthre_imp i.cancre_imp"

tempfile results
postfile result str8 cohort str48 contrast double estimate lower upper p ///
    int imputations using `results', replace

use "$output/persistent_sensitivity/two_cohorts_mi_psm_long.dta", clear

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
save "$output/persistent_pain_estimates.dta", replace

gen str12 p_display = string(p, "%9.3f")
replace p_display = "<0.001" if p < .001 & !mi(p)
drop p
rename p_display p
label var p "P value"
export excel using "$output/TableS9_persistent_pain.xlsx", ///
    firstrow(varlabels) replace

* Compare consecutive and nonconsecutive reports in the original matched sample.

tempfile hrs_status elsa_status statuses results

use "$output/hrs_prepared_wide.dta", clear
keep if sample_main == 1 & pain_group == 1
tostring hhidpn, gen(pid) format(%15.0f) force
gen byte next_status = 3
replace next_status = 4 if index_pain_wave == 15
forvalues wave = 8/14 {
    local next = `wave' + 1
    replace next_status = 0 if index_pain_wave == `wave' & ///
        inw`next' == 1 & r`next'painlv == 0
    replace next_status = 1 if index_pain_wave == `wave' & ///
        inw`next' == 1 & r`next'painlv == 1
    replace next_status = 2 if index_pain_wave == `wave' & ///
        inw`next' == 1 & inlist(r`next'painlv, 2, 3)
}
keep pid next_status
gen str6 cohort = "HRS"
save `hrs_status'

use "$output/elsa_prepared_wide.dta", clear
keep if sample_main == 1 & pain_group == 1
tostring idauniq, gen(pid) format(%15.0f) force
gen byte next_status = 3
replace next_status = 4 if index_pain_wave == 10
forvalues wave = 2/9 {
    local next = `wave' + 1
    replace next_status = 0 if index_pain_wave == `wave' & ///
        inw`next' == 1 & r`next'painlv == 0
    replace next_status = 1 if index_pain_wave == `wave' & ///
        inw`next' == 1 & r`next'painlv == 1
    replace next_status = 2 if index_pain_wave == `wave' & ///
        inw`next' == 1 & inlist(r`next'painlv, 2, 3)
}
keep pid next_status
gen str6 cohort = "ELSA"
save `elsa_status'

use `hrs_status', clear
append using `elsa_status'
isid cohort pid
save `statuses'

use "$output/two_cohorts_mi_psm_long.dta", clear
mi merge m:1 cohort pid using `statuses'
gen byte persistent = next_status == 2 if pain_group == 1 & ///
    inlist(next_status, 0, 1, 2)
replace persistent = 0 if pain_group == 0
mi register regular next_status persistent
bysort _mi_m cohort pair_id: egen byte pair_classified = max( ///
    pain_group == 1 & !mi(persistent)) if psm_sample == 1
mi register imputed pair_classified
mi update

preserve
    mi extract 1, clear
    keep if wave == baseline_wave & psm_sample == 1 & pain_group == 1
    contract cohort next_status, freq(participants)
    label define next_status_lbl 0 "No pain" 1 "Mild pain" ///
        2 "Moderate or severe pain" 3 "Not observed" ///
        4 "Event at last wave"
    label values next_status next_status_lbl
    save "$output/consecutive_pain_status.dta", replace
restore

postfile result str8 cohort str50 contrast double estimate lower upper p ///
    int imputations using `results', replace

foreach study in HRS ELSA {
    quietly mi estimate, post esampvaryok dots: mixed cognitive_z ///
        c.time##i.pain_group i.persistent c.time#i.persistent ///
        c.time_after_pain c.time_after_pain#i.persistent ///
        $controls if cohort == "`study'" & psm_sample == 1 & ///
        pair_classified == 1 ///
        || pid_num: c.time, covariance(unstructured) mle

    local M = e(M_mi)
    quietly lincom time_after_pain
    post result ("`study'") ("Nonpersistent: within-group slope change") ///
        (r(estimate)) (r(lb)) (r(ub)) (r(p)) (`M')

    quietly lincom time_after_pain + 1.persistent#c.time_after_pain
    post result ("`study'") ("Persistent: within-group slope change") ///
        (r(estimate)) (r(lb)) (r(ub)) (r(p)) (`M')

    quietly lincom 1.persistent#c.time_after_pain
    post result ("`study'") ("Persistent versus nonpersistent") ///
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
save "$output/persistent_pattern_estimates.dta", replace
