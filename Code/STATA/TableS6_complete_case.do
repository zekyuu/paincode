* Table S6. Complete-case analysis of baseline covariates

version 18
clear all
set more off
set maxvar 30000
set varabbrev off
set seed 20260729

global root "`c(pwd)'"
global output "$root/Output"

global controls "c.age_f i.sex_imp i.edu_imp i.wealth_imp"
global controls "$controls i.married_imp i.smoke_imp i.drink_imp"
global controls "$controls i.hibpe_imp i.diabe_imp i.hearte_imp"
global controls "$controls i.lunge_imp i.arthre_imp i.cancre_imp"

local raw_covariates "sex_f edu_f wealth_f married_f smoke_f drink_f"
local raw_covariates "`raw_covariates' hibpe_f diabe_f hearte_f"
local raw_covariates "`raw_covariates' lunge_f arthre_f cancre_f"

local ps_covariates "age_f sex_imp edu_imp wealth_intermediate wealth_high"
local ps_covariates "`ps_covariates' married_imp smoke_imp drink_imp"
local ps_covariates "`ps_covariates' hibpe_imp diabe_imp hearte_imp"
local ps_covariates "`ps_covariates' lunge_imp arthre_imp cancre_imp"
local ps_covariates "`ps_covariates' orientation_z calculation_z memory_z"

tempfile results
postfile result str8 cohort str16 outcome str55 parameter ///
    double estimate lower upper p long observations participants ///
    using `results', replace

foreach study in HRS ELSA {

    use "$output/analysis_long_indexed.dta", clear
    keep if cohort == "`study'" & wave == baseline_wave
    egen byte missing_covariates = rowmiss(`raw_covariates')
    keep if missing_covariates == 0

    clonevar sex_imp = sex_f
    clonevar edu_imp = edu_f
    clonevar wealth_imp = wealth_f
    clonevar married_imp = married_f
    clonevar smoke_imp = smoke_f
    clonevar drink_imp = drink_f
    clonevar hibpe_imp = hibpe_f
    clonevar diabe_imp = diabe_f
    clonevar hearte_imp = hearte_f
    clonevar lunge_imp = lunge_f
    clonevar arthre_imp = arthre_f
    clonevar cancre_imp = cancre_f

    gen byte wealth_intermediate = wealth_imp == 2
    gen byte wealth_high = wealth_imp == 3

    quietly logit pain_group `ps_covariates'
    predict double logit_ps, xb
    quietly summarize logit_ps
    local caliper = .05 * r(sd)
    drop logit_ps

    gen double match_order = runiform()
    sort match_order
    psmatch2 pain_group `ps_covariates', logit odds neighbor(1) ///
        caliper(`caliper') noreplacement common

    gen byte matched = ///
        (pain_group == 1 & _support == 1 & !mi(_n1)) | ///
        (pain_group == 0 & _weight > 0 & !mi(_weight))
    keep if matched == 1

    tempfile matched_ids
    keep pid sex_imp edu_imp wealth_imp married_imp smoke_imp drink_imp ///
        hibpe_imp diabe_imp hearte_imp lunge_imp arthre_imp cancre_imp
    save `matched_ids'

    use "$output/analysis_long_indexed.dta", clear
    keep if cohort == "`study'"
    merge m:1 pid using `matched_ids', keep(match) nogen

    foreach outcome in cognitive_z orientation_z calculation_z memory_z {
        quietly mixed `outcome' c.time##i.pain_group ///
            c.time_after_pain $controls ///
            || pid_num: c.time, covariance(unstructured) mle

        local N = e(N)
        tempvar person
        egen byte `person' = tag(pid_num) if e(sample)
        quietly count if `person' == 1
        local participants = r(N)
        drop `person'

        quietly lincom 1.pain_group
        post result ("`study'") ("`outcome'") ("Baseline difference") ///
            (r(estimate)) (r(lb)) (r(ub)) (r(p)) (`N') (`participants')

        quietly lincom time
        post result ("`study'") ("`outcome'") ("Comparison-group annual slope") ///
            (r(estimate)) (r(lb)) (r(ub)) (r(p)) (`N') (`participants')

        quietly lincom 1.pain_group#c.time
        post result ("`study'") ("`outcome'") ("Pre-event slope difference") ///
            (r(estimate)) (r(lb)) (r(ub)) (r(p)) (`N') (`participants')

        quietly lincom time_after_pain
        post result ("`study'") ("`outcome'") ///
            ("Within-pain-group slope change") ///
            (r(estimate)) (r(lb)) (r(ub)) (r(p)) (`N') (`participants')

        quietly lincom 1.pain_group#c.time + time_after_pain
        post result ("`study'") ("`outcome'") ///
            ("Post-event between-group slope difference") ///
            (r(estimate)) (r(lb)) (r(ub)) (r(p)) (`N') (`participants')
    }
}

postclose result
use `results', clear
label var cohort "Cohort"
label var outcome "Cognitive outcome"
label var parameter "Parameter"
label var estimate "Estimate, SD or SD/year"
label var lower "95% CI lower"
label var upper "95% CI upper"
label var p "P value"
label var observations "Person-waves"
label var participants "Participants"
save "$output/complete_case_estimates.dta", replace
recast str30 outcome
replace outcome = "Global cognition" if outcome == "cognitive_z"
replace outcome = "Orientation" if outcome == "orientation_z"
replace outcome = "Attention and calculation" if ///
    cohort == "HRS" & outcome == "calculation_z"
replace outcome = "Semantic fluency" if ///
    cohort == "ELSA" & outcome == "calculation_z"
replace outcome = "Episodic memory" if outcome == "memory_z"
gen str12 p_display = string(p, "%9.3f")
replace p_display = "<0.001" if p < .001 & !mi(p)
drop p
rename p_display p
label var p "P value"
export excel using "$output/TableS6_complete_case.xlsx", ///
    firstrow(varlabels) replace

putexcel set "$output/TableS6_complete_case.xlsx", modify
putexcel D2:F41, nformat("0.000")
putexcel save
