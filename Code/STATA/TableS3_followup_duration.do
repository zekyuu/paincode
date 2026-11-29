* Table S3. Analytic observations and follow-up duration by group

version 18
clear all
set more off

global root "`c(pwd)'"
global output "$root/Output"

use "$output/two_cohorts_psm_analysis_long.dta", clear
keep if psm_sample == 1

bysort cohort pid: egen byte waves = count(wave)
bysort cohort pid: egen double last_year = max(survey_year)
gen double duration = last_year - baseline_year
keep if wave == baseline_wave

collapse (count) participants=pid_num ///
    (mean) mean_waves=waves mean_years=duration ///
    (sd) sd_waves=waves sd_years=duration, ///
    by(cohort pain_group)

gen str30 group = "First-report group" if pain_group == 1
replace group = "Comparison group" if pain_group == 0
drop pain_group
order cohort group participants mean_waves sd_waves mean_years sd_years
format mean_waves sd_waves mean_years sd_years %9.2f

label var cohort "Cohort"
label var group "Group"
label var participants "Participants"
label var mean_waves "Analytic waves, mean"
label var sd_waves "Analytic waves, SD"
label var mean_years "Years to last analytic visit, mean"
label var sd_years "Years to last analytic visit, SD"

save "$output/followup_duration.dta", replace
export excel using "$output/TableS3_followup_duration.xlsx", ///
    firstrow(varlabels) replace
