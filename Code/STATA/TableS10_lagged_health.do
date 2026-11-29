* Table S10. Lagged mental, activity, and disease covariates

version 18
clear all
set more off
set maxvar 30000
set varabbrev off

global root "`c(pwd)'"
global output "$root/Output"
global input "$root/Input"

global controls "c.age_f i.sex_imp i.edu_imp i.wealth_imp"
global controls "$controls i.married_imp i.smoke_imp i.drink_imp"
global controls "$controls i.hibpe_imp i.diabe_imp i.hearte_imp"
global controls "$controls i.lunge_imp i.arthre_imp i.cancre_imp"

tempfile model_keys health activity results

local hrs_activity
forvalues i = 7/15 {
    local hrs_activity `hrs_activity' r`i'mdactx r`i'vgactx ///
        r`i'hibpe r`i'diabe r`i'hearte r`i'lunge r`i'arthre r`i'cancre
}
use hhidpn `hrs_activity' using "$input/randhrs1992_2020v2.dta", clear
reshape long r@mdactx r@vgactx r@hibpe r@diabe r@hearte ///
    r@lunge r@arthre r@cancre, i(hhidpn) j(wave)
gen byte active = 1 if inrange(rmdactx, 1, 3) | ///
    inrange(rvgactx, 1, 3)
replace active = 0 if inrange(rmdactx, 4, 5) & ///
    inrange(rvgactx, 4, 5)
foreach condition in hibpe diabe hearte lunge arthre cancre {
    replace r`condition' = . if !inlist(r`condition', 0, 1)
}
egen chronic_count = rowtotal(rhibpe rdiabe rhearte rlunge rarthre rcancre)
egen chronic_items = rownonmiss(rhibpe rdiabe rhearte rlunge rarthre rcancre)
replace chronic_count = . if chronic_items < 6
bysort hhidpn (wave): gen byte lag_active = active[_n-1]
by hhidpn: gen byte lag_chronic_count = chronic_count[_n-1]
replace lag_active = active if wave == 7
replace lag_chronic_count = chronic_count if wave == 7
tostring hhidpn, gen(pid) format(%15.0f) force
gen str6 cohort = "HRS"
keep cohort pid wave lag_active lag_chronic_count
save `activity'

local elsa_activity
forvalues i = 1/10 {
    local elsa_activity `elsa_activity' r`i'mdactx_e r`i'vgactx_e ///
        r`i'hibpe r`i'diabe r`i'hearte r`i'lunge r`i'arthre r`i'cancre
}
use idauniq `elsa_activity' using "$input/gh_elsa_h.dta", clear
reshape long r@mdactx_e r@vgactx_e r@hibpe r@diabe r@hearte ///
    r@lunge r@arthre r@cancre, i(idauniq) j(wave)
gen byte active = 1 if inrange(rmdactx_e, 1, 3) | ///
    inrange(rvgactx_e, 1, 3)
replace active = 0 if inrange(rmdactx_e, 4, 5) & ///
    inrange(rvgactx_e, 4, 5)
foreach condition in hibpe diabe hearte lunge arthre cancre {
    replace r`condition' = . if !inlist(r`condition', 0, 1)
}
egen chronic_count = rowtotal(rhibpe rdiabe rhearte rlunge rarthre rcancre)
egen chronic_items = rownonmiss(rhibpe rdiabe rhearte rlunge rarthre rcancre)
replace chronic_count = . if chronic_items < 6
bysort idauniq (wave): gen byte lag_active = active[_n-1]
by idauniq: gen byte lag_chronic_count = chronic_count[_n-1]
replace lag_active = active if wave == 1
replace lag_chronic_count = chronic_count if wave == 1
tostring idauniq, gen(pid) format(%15.0f) force
gen str6 cohort = "ELSA"
keep cohort pid wave lag_active lag_chronic_count
append using `activity'
isid cohort pid wave
save `activity', replace
use "$output/two_cohorts_mi_psm_long.dta", clear
preserve
    mi extract 0, clear
    keep cohort pid wave
    isid cohort pid wave
    save `model_keys'
restore

use "$output/lagged_health_covariates.dta", clear
merge 1:1 cohort pid wave using `model_keys', keep(match) nogen
merge 1:1 cohort pid wave using `activity', keep(master match) nogen
save `health'

use "$output/two_cohorts_mi_psm_long.dta", clear
mi merge m:1 cohort pid wave using `health'
mi register regular lag_cesd lag_sleepr lag_active lag_chronic_count
mi update

postfile result str8 cohort str50 contrast double estimate lower upper p ///
    int imputations long observations_min observations_max ///
    using `results', replace

foreach study in HRS ELSA {
    quietly mi estimate, post esampvaryok dots: mixed cognitive_z ///
        c.time##i.pain_group c.time_after_pain ///
        c.lag_cesd i.lag_sleepr i.lag_active c.lag_chronic_count ///
        $controls ///
        if cohort == "`study'" & psm_sample == 1 & ///
            !mi(lag_cesd, lag_sleepr, lag_active, lag_chronic_count) ///
        || pid_num: c.time, covariance(unstructured) mle

    local M = e(M_mi)
    local N_min = e(N_min_mi)
    local N_max = e(N_max_mi)

    quietly lincom time_after_pain
    post result ("`study'") ("Within-pain-group slope change") ///
        (r(estimate)) (r(lb)) (r(ub)) (r(p)) ///
        (`M') (`N_min') (`N_max')

    quietly lincom 1.pain_group#c.time + time_after_pain
    post result ("`study'") ("Post-event between-group slope difference") ///
        (r(estimate)) (r(lb)) (r(ub)) (r(p)) ///
        (`M') (`N_min') (`N_max')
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
label var observations_min "Person-waves, minimum"
label var observations_max "Person-waves, maximum"
save "$output/lagged_health_estimates.dta", replace
gen str12 p_display = string(p, "%9.3f")
replace p_display = "<0.001" if p < .001 & !mi(p)
drop p
rename p_display p
label var p "P value"
export excel using "$output/TableS10_lagged_health.xlsx", ///
    firstrow(varlabels) replace

putexcel set "$output/TableS10_lagged_health.xlsx", modify
putexcel C2:E5, nformat("0.000")
putexcel save
