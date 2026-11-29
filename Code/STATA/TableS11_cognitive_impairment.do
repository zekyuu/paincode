* Table S11. Newly observed cognitive impairment after the paired index year

version 18
clear all
set more off

global root "`c(pwd)'"
global output "$root/Output"

tempfile reference

use "$output/two_cohorts_analysis_long.dta", clear
keep if wave == baseline_wave & !mi(edu_f, cognitive_z)
bysort cohort edu_f: egen double mean_score = mean(cognitive_z)
bysort cohort edu_f: egen double sd_score = sd(cognitive_z)
keep cohort edu_f mean_score sd_score
rename edu_f edu_imp
duplicates drop
isid cohort edu_imp
save `reference'

use "$output/two_cohorts_psm_analysis_long.dta", clear
keep if psm_sample == 1
merge m:1 cohort edu_imp using `reference', assert(match) nogen

gen double cutoff = mean_score - 1.5 * sd_score
gen byte low_score = cognitive_z < cutoff if !mi(cognitive_z, cutoff)

bysort cohort pair_id: egen double pair_index_year = max(event_year)
assert !mi(pair_index_year)

bysort cohort pid: egen byte baseline_low = max( ///
    cond(wave == baseline_wave, low_score, .))
bysort cohort pid: egen byte earlier_low = max( ///
    cond(wave > baseline_wave & survey_year <= pair_index_year, ///
        low_score, .))
replace earlier_low = 0 if mi(earlier_low)

gen byte observed_after_index = wave > baseline_wave & ///
    survey_year > pair_index_year & !mi(survey_year, cognitive_z)
gen byte low_after_index = observed_after_index & low_score == 1

bysort cohort pid: egen byte any_after_index = max(observed_after_index)
bysort cohort pid: egen byte newly_low = max(low_after_index)

keep if wave == baseline_wave & baseline_low == 0 & ///
    earlier_low == 0 & any_after_index == 1

collapse (count) participants=pid_num (sum) newly_low, ///
    by(cohort pain_group)
gen double percent = round(100 * newly_low / participants, .1)
format percent %9.1f

gen str35 group = "First moderate/severe report" if pain_group == 1
replace group = "No moderate/severe report" if pain_group == 0
drop pain_group
order cohort group participants newly_low percent

label var cohort "Cohort"
label var group "Follow-up pain-report group"
label var participants "At risk and observed after paired index"
label var newly_low "Newly observed cognitive impairment"
label var percent "Percent"

save "$output/cognitive_impairment_summary.dta", replace
export excel using "$output/TableS11_cognitive_impairment.xlsx", ///
    firstrow(varlabels) replace
