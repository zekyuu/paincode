* Table 2. Cognitive trajectories around the first observed moderate-to-severe pain report

clear all
set more off
set maxvar 30000
set varabbrev off
version 18

global root "`c(pwd)'"
global working_data "$root/Output"
global controls "c.age_f i.sex_imp i.edu_imp i.wealth_imp"
global controls "$controls i.married_imp i.smoke_imp i.drink_imp"
global controls "$controls i.hibpe_imp i.diabe_imp i.hearte_imp"
global controls "$controls i.lunge_imp i.arthre_imp i.cancre_imp"

* Primary models and pooled predictions

tempfile estimates event_summary diagnostics
postfile result str8 study str16 outcome str45 outcome_label ///
    byte parameter_id str65 parameter double estimate lb ub p ///
    long observations participants pain_participants int imputations ///
    using `estimates', replace
postfile event str8 study long pain_participants double mean sd median ///
    minimum maximum interval_mean interval_sd interval_min interval_max ///
    using `event_summary', replace
postfile check str8 study str16 outcome byte converged int imputations ///
    long observations_min observations_max participants ///
    using `diagnostics', replace

local outcomes "cognitive_z orientation_z calculation_z memory_z"

use "$working_data/two_cohorts_mi_psm_long.dta", clear

foreach study in HRS ELSA {
    preserve
        mi extract 1, clear
        keep if cohort == "`study'" & psm_sample == 1

        tempvar person
        egen `person' = tag(pid_num)
        quietly summarize event_time if pain_group == 1 & `person', detail
        local event_mean = r(mean)
        local event_plot = round(r(mean))
        local event_sd = r(sd)
        local event_median = r(p50)
        local event_min = r(min)
        local event_max = r(max)
        quietly summarize event_interval if pain_group == 1 & `person'
        local interval_mean = r(mean)
        local interval_sd = r(sd)
        local interval_min = r(min)
        local interval_max = r(max)
        quietly count if pain_group == 1 & `person'
        local event_n = r(N)
        quietly summarize time
        local study_xmax = ceil(r(max) * 4) / 4

        post event ("`study'") (`event_n') (`event_mean') (`event_sd') ///
            (`event_median') (`event_min') (`event_max') ///
            (`interval_mean') (`interval_sd') ///
            (`interval_min') (`interval_max')
    restore

    foreach outcome of local outcomes {
        local outcome_label : variable label `outcome'

        preserve
            mi extract 1, clear
            keep if cohort == "`study'" & psm_sample == 1
            quietly count if !mi(`outcome')
            local n_observations = r(N)
            tempvar used_person
            egen `used_person' = tag(pid_num) if !mi(`outcome')
            quietly count if `used_person'
            local n_persons = r(N)
            quietly count if `used_person' & pain_group == 1
            local n_pain = r(N)
        restore

        * Prediction grid

        tempfile grid
        preserve
            clear
            local points = floor(`study_xmax' / .25) + 1
            set obs `points'
            gen double time = (_n - 1) * .25
            local last = _N + 1
            set obs `last'
            replace time = `event_plot' in L
            sort time
            duplicates drop time, force
            expand 2, generate(pain_group)
            sort pain_group time
            gen double time_after_pain = max(time - `event_plot', 0) ///
                if pain_group == 1
            replace time_after_pain = 0 if pain_group == 0
            save `grid', replace

            local atlist
            forvalues i = 1/`=_N' {
                local atlist `"`atlist' at(pain_group=(`=pain_group[`i']') time=(`=time[`i']') time_after_pain=(`=time_after_pain[`i']'))"'
            }
        restore

        quietly mi estimate, post esampvaryok dots: mixed `outcome' ///
            c.time##i.pain_group c.time_after_pain $controls ///
            if cohort == "`study'" & psm_sample == 1 ///
            || pid_num: c.time, covariance(unstructured) mle

        local M = e(M_mi)
        local obs_min = e(N_min_mi)
        local obs_max = e(N_max_mi)
        post check ("`study'") ("`outcome'") (1) (`M') ///
            (`obs_min') (`obs_max') (`n_persons')

        local expression1 "1.pain_group"
        local expression2 "time"
        local expression3 "1.pain_group#c.time"
        local expression4 "time_after_pain"
        local expression5 "1.pain_group#c.time + time_after_pain"

        local label1 "Baseline difference"
        local label2 "Comparison-group annual slope"
        local label3 "Pre-report between-group slope difference"
        local label4 "Within-pain-group slope change"
        local label5 "Post-report between-group slope difference"

        forvalues k = 1/5 {
            quietly lincom `expression`k''
            local estimate = r(estimate)
            local lb = r(lb)
            local ub = r(ub)
            local p = r(p)

            post result ("`study'") ("`outcome'") ///
                ("`outcome_label'") (`k') ("`label`k''") ///
                (`estimate') (`lb') (`ub') (`p') ///
                (`n_observations') (`n_persons') (`n_pain') (`M')
        }

        quietly margins if _mi_m > 0 & cohort == "`study'" & ///
            psm_sample == 1, `atlist' predict(xb) noesample post

        matrix mb = e(b)
        matrix mV = e(V)
        local n_margin = colsof(mb)

        preserve
            use `grid', clear
            assert _N == `n_margin'
            gen double estimate = .
            gen double lb = .
            gen double ub = .
            gen double p = .

            forvalues i = 1/`n_margin' {
                local estimate = el(mb, 1, `i')
                local se = sqrt(el(mV, `i', `i'))
                replace estimate = `estimate' in `i'
                replace lb = `estimate' - invnormal(.975) * `se' in `i'
                replace ub = `estimate' + invnormal(.975) * `se' in `i'
                replace p = 2 * normal(-abs(`estimate' / `se')) in `i'
            }

            gen str8 study = "`study'"
            gen str16 outcome = "`outcome'"
            gen double event_plot = `event_plot'
            save "$working_data/margins_`study'_`outcome'.dta", replace
        restore
    }
}

postclose result
postclose event
postclose check

* Save model results

use `estimates', clear
replace outcome_label = "Semantic fluency" if ///
    study == "ELSA" & outcome == "calculation_z"
gen byte study_order = cond(study == "HRS", 1, 2)
gen byte outcome_order = 1 if outcome == "cognitive_z"
replace outcome_order = 2 if outcome == "orientation_z"
replace outcome_order = 3 if outcome == "calculation_z"
replace outcome_order = 4 if outcome == "memory_z"
sort study_order outcome_order parameter_id
gen str40 Effect = string(estimate, "%9.3f") + " (" + ///
    string(lb, "%9.3f") + ", " + string(ub, "%9.3f") + ")"
gen str12 P_value = string(p, "%9.3f")
replace P_value = "<0.001" if p < .001
drop study_order outcome_order
label var study "Cohort"
label var outcome_label "Outcome"
label var parameter "Parameter"
label var Effect "Beta (95% CI)"
label var P_value "P value"
label var participants "Participants in imputation 1"
label var pain_participants "Pain participants in imputation 1"
label var observations "Observations in imputation 1"
label var imputations "Imputations"
save "$working_data/trajectory_estimates.dta", replace

use `event_summary', clear
gen byte study_order = cond(study == "HRS", 1, 2)
sort study_order
drop study_order
label var study "Cohort"
label var pain_participants "Pain participants in imputation 1"
label var mean "Mean event time, years"
label var sd "SD, years"
label var median "Median event time, years"
label var minimum "Minimum, years"
label var maximum "Maximum, years"
label var interval_mean "Mean ascertainment interval, years"
label var interval_sd "SD of ascertainment interval, years"
label var interval_min "Minimum ascertainment interval, years"
label var interval_max "Maximum ascertainment interval, years"
save "$working_data/event_time_summary.dta", replace

use "$working_data/two_cohorts_psm_analysis_long.dta", clear
keep if wave == baseline_wave & pain_group == 1
contract cohort last_nopain_wave index_pain_wave, freq(participants)
gen byte cohort_order = cond(cohort == "HRS", 1, 2)
sort cohort_order last_nopain_wave index_pain_wave
drop cohort_order
label var cohort "Cohort"
label var last_nopain_wave "Last comparison-state wave"
label var index_pain_wave "First moderate-to-severe pain wave"
label var participants "Participants in imputation 1"
save "$working_data/event_wave_intervals.dta", replace

use `diagnostics', clear
gen byte study_order = cond(study == "HRS", 1, 2)
gen byte outcome_order = 1 if outcome == "cognitive_z"
replace outcome_order = 2 if outcome == "orientation_z"
replace outcome_order = 3 if outcome == "calculation_z"
replace outcome_order = 4 if outcome == "memory_z"
sort study_order outcome_order
drop study_order outcome_order
save "$working_data/model_diagnostics.dta", replace

use "$working_data/trajectory_estimates.dta", clear
keep study outcome outcome_label parameter_id parameter estimate lb ub p

gen byte study_order = cond(study == "HRS", 1, 2)
gen byte outcome_order = 1 if outcome == "cognitive_z"
replace outcome_order = 2 if outcome == "orientation_z"
replace outcome_order = 3 if outcome == "calculation_z"
replace outcome_order = 4 if outcome == "memory_z"
sort study_order outcome_order parameter_id
drop study_order outcome_order
gen str50 effect = string(estimate, "%9.3f") + " (" + ///
    string(lb, "%9.3f") + ", " + string(ub, "%9.3f") + ")"
gen str12 p_value = string(p, "%9.3f")
replace p_value = "<0.001" if p < .001 & !mi(p)
keep study outcome_label parameter effect p_value
label var study "Cohort"
label var outcome_label "Outcome"
label var parameter "Parameter"
label var effect "Beta (95% CI)"
label var p_value "P value"
export excel using "$working_data/Table2_primary_results.xlsx", ///
    firstrow(varlabels) replace
