* Table S2. Cognitive observations around the first moderate-to-severe pain report

version 18
clear all
set more off

global root "`c(pwd)'"
global output "$root/Output"

tempfile results
postfile result str8 cohort str48 measure long count ///
    using `results', replace

use "$output/two_cohorts_psm_analysis_long.dta", clear
keep if psm_sample == 1 & pain_group == 1

gen byte before = wave < index_pain_wave & ///
    !mi(wave, index_pain_wave, cognitive_z)
gen byte at_report = wave == index_pain_wave & ///
    !mi(wave, index_pain_wave, cognitive_z)
gen byte strictly_after = wave > index_pain_wave & ///
    !mi(wave, index_pain_wave, cognitive_z)
bysort cohort pid: egen byte after_count = total(strictly_after)

foreach study in HRS ELSA {
    quietly count if cohort == "`study'" & wave == baseline_wave
    post result ("`study'") ("Matched first-report participants") (r(N))

    quietly count if cohort == "`study'" & before == 1
    post result ("`study'") ("Cognitive observations before report") (r(N))
    quietly count if cohort == "`study'" & at_report == 1
    post result ("`study'") ("Cognitive observations at report") (r(N))
    quietly count if cohort == "`study'" & strictly_after == 1
    post result ("`study'") ("Cognitive observations after report") (r(N))

    quietly count if cohort == "`study'" & wave == baseline_wave & ///
        after_count == 0
    post result ("`study'") ("Participants with no post-report assessments") (r(N))
    quietly count if cohort == "`study'" & wave == baseline_wave & ///
        after_count == 1
    post result ("`study'") ("Participants with one post-report assessment") (r(N))
    quietly count if cohort == "`study'" & wave == baseline_wave & ///
        after_count >= 2 & !mi(after_count)
    post result ("`study'") ("Participants with 2+ post-report assessments") (r(N))
}

postclose result
use `results', clear
label var cohort "Cohort"
label var measure "Measure"
label var count "Count"
save "$output/event_observation_support.dta", replace
export excel using "$output/TableS2_event_observation_support.xlsx", ///
    firstrow(varlabels) replace
