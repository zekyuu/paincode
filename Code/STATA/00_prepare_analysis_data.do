* Data preparation, imputation, and propensity score matching

* Prepare HRS and ELSA pain and cognition data
* Analysis waves: HRS 7-15; ELSA 1-10

clear all
set more off
set maxvar 30000
set varabbrev off
version 18
args pain_definition

global root "`c(pwd)'"
global raw_data     "$root/Input"
global working_data "$root/Output"
if "`pain_definition'" == "mild" {
    global working_data "$root/Output/mild_sensitivity"
    capture mkdir "$working_data"
}
if "`pain_definition'" == "persistent" {
    global working_data "$root/Output/persistent_sensitivity"
    capture mkdir "$working_data"
}

tempfile sample_flow covariate_missingness
postfile flow str8 cohort byte step str72 criterion long participants ///
    using `sample_flow', replace
postfile miss str8 cohort str16 covariate long participants missing_n ///
    double missing_percent using `covariate_missingness', replace

* HRS

use "$raw_data/randhrs1992_2020v2.dta", clear
merge 1:1 hhidpn using "$raw_data/H_HRS_d.dta", keep(1 3) ///
    keepusing(raeducl r7painlv r8painlv r9painlv r10painlv ///
        r11painlv r12painlv r13painlv r14painlv r15painlv ///
        r7orient r8orient r9orient r10orient r11orient r12orient r13orient)
tab _merge
drop _merge
keep if inw7 == 1

* Interview year and age.
forvalues i = 7/15 {
    gen r`i'agey = r`i'agey_b
    gen int r`i'survey_year = year(r`i'iwmid) if !mi(r`i'iwmid)
}
gen double baseline_year = r7survey_year

* Combine the alternate HRS cognitive measures at waves 14 and 15.
foreach i in 14 15 {
    gen r`i'imrc = r`i'imrcp
    replace r`i'imrc = r`i'imrcw if mi(r`i'imrc)
    gen r`i'dlrc = r`i'dlrcp
    replace r`i'dlrc = r`i'dlrcw if mi(r`i'dlrc)
    gen r`i'ser7 = r`i'ser7p
    replace r`i'ser7 = r`i'ser7w if mi(r`i'ser7)
    egen r`i'orient = rowtotal(r`i'mop r`i'dyp r`i'yrp r`i'dwp), missing
    egen r`i'orient_items = rownonmiss(r`i'mop r`i'dyp r`i'yrp r`i'dwp)
    replace r`i'orient = . if r`i'orient_items < 4
    drop r`i'orient_items
}

* Main analysis: mild pain is the comparison state; sensitivity: any pain is an event.
forvalues i = 7/15 {
    if "`pain_definition'" == "mild" {
        recode r`i'painlv (0=0) (1/3=1) (else=.), gen(r`i'pain)
    }
    else {
        recode r`i'painlv (0/1=0) (2/3=1) (else=.), gen(r`i'pain)
    }
}

* Construct the cognitive domains.
forvalues i = 7/15 {
    egen r`i'memory = rowtotal(r`i'imrc r`i'dlrc), missing
    egen r`i'memory_items = rownonmiss(r`i'imrc r`i'dlrc)
    replace r`i'memory = . if r`i'memory_items < 2
    drop r`i'memory_items

    gen r`i'orientation = r`i'orient
    gen r`i'calculation = r`i'ser7

    egen r`i'cog = rowtotal(r`i'memory r`i'orientation ///
        r`i'calculation), missing
    egen r`i'cog_items = rownonmiss(r`i'memory r`i'orientation ///
        r`i'calculation)
    replace r`i'cog = . if r`i'cog_items < 3
    drop r`i'cog_items
}

* Baseline covariates.
gen baseline_wave = 7
gen age_f = r7agey
recode ragender (1=0) (2=1) (else=.), gen(sex_f)
recode raeducl (1=0) (2/3=1) (else=.), gen(edu_f)
xtile wealth_f = h7atotf, nq(3)
recode r7mstat (1/3=1) (4/8=0) (else=.), gen(married_f)
recode r7smoken (0=0) (1=1) (else=.), gen(smoke_f)
recode r7drink  (0=0) (1=1) (else=.), gen(drink_f)

foreach v in hibpe diabe hearte lunge arthre cancre {
    recode r7`v' (0=0) (1=1) (else=.), gen(`v'_f)
}
recode r7stroke (0=0) (1=1) (else=.), gen(stroke_f)
gen dementia_f = r7cog27 <= 6 if !mi(r7cog27)
gen parkinson_f = .

* Identify the first observed moderate-to-severe pain report.
egen pain_followup_n = rownonmiss(r8pain r9pain r10pain r11pain ///
    r12pain r13pain r14pain r15pain)
egen pain_group = rowmax(r8pain r9pain r10pain r11pain ///
    r12pain r13pain r14pain r15pain)

gen index_pain_wave = .
gen double index_pain_year = .
forvalues i = 8/15 {
    replace index_pain_wave = `i' if r`i'pain == 1 & mi(index_pain_wave)
    replace index_pain_year = r`i'survey_year if index_pain_wave == `i'
}

gen last_nopain_wave = .
gen double last_nopain_year = .
forvalues i = 7/14 {
    replace last_nopain_wave = `i' if r`i'pain == 0 & ///
        `i' < index_pain_wave & !mi(index_pain_wave)
    replace last_nopain_year = r`i'survey_year if last_nopain_wave == `i'
}

gen double event_year = index_pain_year if pain_group == 1
gen double event_time = event_year - baseline_year if pain_group == 1
gen double event_interval = index_pain_year - last_nopain_year ///
    if pain_group == 1

* Define the analytic sample.
local hrs_followup
local hrs_analysis_followup
forvalues i = 8/15 {
    gen fu_cog`i' = inw`i' == 1 & ///
        !mi(r`i'survey_year, r`i'memory, r`i'orientation, r`i'calculation)
    gen fu_analysis`i' = fu_cog`i' & inlist(r`i'pain, 0, 1)
    local hrs_followup `hrs_followup' fu_cog`i'
    local hrs_analysis_followup `hrs_analysis_followup' fu_analysis`i'
}
egen n_fu_cog = rowtotal(`hrs_followup')
egen n_fu_analysis = rowtotal(`hrs_analysis_followup')

gen eligible_age = age_f >= 50 & !mi(age_f)
gen no_neurologic = stroke_f == 0 & dementia_f == 0
gen baseline_nopain = eligible_age & no_neurologic & r7pain == 0
gen complete_baseline = !mi(baseline_year, r7memory, ///
    r7orientation, r7calculation)
gen complete_followup = n_fu_cog > 0
gen complete_analysis_followup = n_fu_analysis > 0
gen observed_followup_pain = pain_followup_n > 0
gen valid_event_time = pain_group == 0 | ///
    (pain_group == 1 & event_time > 0 & event_interval > 0 & ///
     !mi(event_time, event_interval))
gen sample_main = baseline_nopain & complete_baseline & complete_followup & ///
    complete_analysis_followup & observed_followup_pain & valid_event_time

* Require the first report and the next scheduled wave to be moderate or severe.
if "`pain_definition'" == "persistent" {
    gen persistent_pain = 0 if pain_group == 1
    forvalues wave = 8/14 {
        local next = `wave' + 1
        replace persistent_pain = 1 if index_pain_wave == `wave' & ///
            inw`next' == 1 & inlist(r`next'painlv, 2, 3)
    }
    replace sample_main = 0 if pain_group == 1 & persistent_pain != 1
}

quietly count if sample_main
local hrs_sample = r(N)
foreach v in age_f sex_f edu_f wealth_f married_f smoke_f drink_f ///
    hibpe_f diabe_f hearte_f lunge_f arthre_f cancre_f {
    quietly count if sample_main & mi(`v')
    post miss ("HRS") ("`v'") (`hrs_sample') (r(N)) ///
        (100 * r(N) / `hrs_sample')
}

* Standardize domains to the analytic baseline distribution.
quietly summarize r7memory if sample_main
local hrs_memory_mean = r(mean)
local hrs_memory_sd   = r(sd)
quietly summarize r7orientation if sample_main
local hrs_orientation_mean = r(mean)
local hrs_orientation_sd   = r(sd)
quietly summarize r7calculation if sample_main
local hrs_calculation_mean = r(mean)
local hrs_calculation_sd   = r(sd)

forvalues i = 7/15 {
    gen r`i'memory_z = (r`i'memory - `hrs_memory_mean') / `hrs_memory_sd'
    gen r`i'orientation_z = ///
        (r`i'orientation - `hrs_orientation_mean') / `hrs_orientation_sd'
    gen r`i'calculation_z = ///
        (r`i'calculation - `hrs_calculation_mean') / `hrs_calculation_sd'
    egen r`i'domain_mean = rowmean(r`i'memory_z r`i'orientation_z ///
        r`i'calculation_z)
    replace r`i'domain_mean = . if ///
        mi(r`i'memory_z, r`i'orientation_z, r`i'calculation_z)
}

quietly summarize r7domain_mean if sample_main
local hrs_cognitive_mean = r(mean)
local hrs_cognitive_sd   = r(sd)
forvalues i = 7/15 {
    gen r`i'cognitive_z = ///
        (r`i'domain_mean - `hrs_cognitive_mean') / `hrs_cognitive_sd'
}

quietly count
post flow ("HRS") (1) ("Participants at wave 7") (r(N))
quietly count if eligible_age & complete_baseline
post flow ("HRS") (2) ("Aged 50 or older with complete baseline cognition") (r(N))
quietly count if eligible_age & complete_baseline & no_neurologic
post flow ("HRS") (3) ("No stroke or probable dementia at baseline") (r(N))
quietly count if eligible_age & complete_baseline & no_neurologic & r7pain == 0
post flow ("HRS") (4) ("No moderate-to-severe pain at baseline") (r(N))
quietly count if baseline_nopain & complete_baseline & complete_followup
post flow ("HRS") (5) ("At least one complete cognitive follow-up") (r(N))
quietly count if baseline_nopain & complete_baseline & complete_followup & ///
    observed_followup_pain
post flow ("HRS") (6) ("At least one classifiable follow-up pain assessment") (r(N))
quietly count if sample_main
post flow ("HRS") (7) ("Complete cognition and pain at a common follow-up") (r(N))

label define sex_lbl 0 "Male" 1 "Female", replace
label define edu_lbl 0 "Below high school" 1 "High school or above", replace
label define wealth_lbl 1 "Low" 2 "Intermediate" 3 "High", replace
label define yesno_lbl 0 "No" 1 "Yes", replace
label define marriage_lbl 0 "Not married" 1 "Married", replace
label define pain_lbl 0 "Comparison group" ///
    1 "First-report group", replace
label define age_group_lbl 0 "<70 years" 1 ">=70 years", replace

label values sex_f sex_lbl
label values edu_f edu_lbl
label values wealth_f wealth_lbl
label values married_f marriage_lbl
label values smoke_f drink_f hibpe_f diabe_f hearte_f lunge_f arthre_f ///
    cancre_f stroke_f dementia_f parkinson_f yesno_lbl
label values pain_group pain_lbl

foreach v in hibpe diabe hearte lunge arthre cancre {
    local label = proper("`v'")
    label var `v'_f "`label'"
}
label var hibpe_f  "Hypertension"
label var diabe_f  "Diabetes"
label var hearte_f "Heart disease"
label var lunge_f  "Chronic lung disease"
label var arthre_f "Arthritis"
label var cancre_f "Cancer"

local hrs_inw
local hrs_pain
local hrs_painlv
local hrs_age
local hrs_year
local hrs_cog
local hrs_cognitive
local hrs_memory
local hrs_memory_z
local hrs_orientation
local hrs_orientation_z
local hrs_calculation
local hrs_calculation_z
forvalues i = 7/15 {
    local hrs_inw           `hrs_inw' inw`i'
    local hrs_pain          `hrs_pain' r`i'pain
    local hrs_painlv        `hrs_painlv' r`i'painlv
    local hrs_age           `hrs_age' r`i'agey
    local hrs_year          `hrs_year' r`i'survey_year
    local hrs_cog           `hrs_cog' r`i'cog
    local hrs_cognitive     `hrs_cognitive' r`i'cognitive_z
    local hrs_memory        `hrs_memory' r`i'memory
    local hrs_memory_z      `hrs_memory_z' r`i'memory_z
    local hrs_orientation   `hrs_orientation' r`i'orientation
    local hrs_orientation_z `hrs_orientation_z' r`i'orientation_z
    local hrs_calculation   `hrs_calculation' r`i'calculation
    local hrs_calculation_z `hrs_calculation_z' r`i'calculation_z
}

keep hhidpn baseline_wave baseline_year age_f sex_f edu_f wealth_f ///
    married_f smoke_f drink_f hibpe_f diabe_f hearte_f lunge_f arthre_f ///
    cancre_f stroke_f dementia_f parkinson_f no_neurologic pain_group ///
    index_pain_wave index_pain_year last_nopain_wave last_nopain_year ///
    event_year event_time event_interval sample_main eligible_age ///
    baseline_nopain complete_baseline complete_followup ///
    complete_analysis_followup ///
    observed_followup_pain valid_event_time `hrs_inw' `hrs_pain' ///
    `hrs_painlv' `hrs_age' `hrs_year' `hrs_cog' `hrs_cognitive' ///
    `hrs_memory' `hrs_memory_z' `hrs_orientation' `hrs_orientation_z' ///
    `hrs_calculation' `hrs_calculation_z'
compress
save "$working_data/hrs_prepared_wide.dta", replace

keep if sample_main == 1
reshape long inw r@pain r@painlv r@agey r@survey_year r@cog ///
    r@cognitive_z r@memory r@memory_z r@orientation r@orientation_z ///
    r@calculation r@calculation_z, i(hhidpn) j(wave)

rename rpain pain
rename rpainlv pain_level
rename ragey age
rename rsurvey_year survey_year
rename rcog cognition_score
rename rcognitive_z cognitive_z
rename rmemory memory_score
rename rmemory_z memory_z
rename rorientation orientation_score
rename rorientation_z orientation_z
rename rcalculation calculation_score
rename rcalculation_z calculation_z

keep if inw == 1 & !mi(survey_year) & inlist(pain, 0, 1)
gen double time = survey_year - baseline_year
drop if time < 0
gen byte post_pain = pain_group == 1 & survey_year >= event_year
replace post_pain = 0 if pain_group == 0
gen double time_after_pain = max(time - event_time, 0) if pain_group == 1
replace time_after_pain = 0 if pain_group == 0
gen age_group = age_f >= 70 if !mi(age_f)
label values age_group age_group_lbl
gen str6 cohort = "HRS"
tostring hhidpn, gen(pid) format(%15.0f) force
gen double pid_num = hhidpn

label var cognitive_z       "Global cognition"
label var orientation_z     "Orientation"
label var calculation_z     "Attention and calculation"
label var memory_z          "Episodic memory"
label var cognition_score   "Global cognition score"
label var orientation_score "Orientation score"
label var calculation_score "Attention and calculation score"
label var memory_score      "Episodic memory score"
label var age_group         "Age group"
label var sex_f             "Sex"
label var edu_f             "Education"
label var wealth_f          "Non-housing financial wealth"
label var married_f         "Marital status"
label var smoke_f           "Current smoking"
label var drink_f           "Any alcohol use"
label var survey_year       "Calendar year of interview"
label var pain              "Pain status"
label var event_time        "Years from baseline to first moderate-to-severe pain report"
label var event_interval    "Years between last negative and first positive assessment"

isid pid wave
compress
save "$working_data/hrs_analysis_long.dta", replace

* ELSA

use "$raw_data/gh_elsa_h.dta", clear
keep if inw1 == 1

* Interview year and age.
forvalues i = 1/10 {
    gen int r`i'survey_year = r`i'iwy if !mi(r`i'iwy)
}
gen double baseline_year = r1survey_year

* Main analysis: mild pain is the comparison state; sensitivity: any pain is an event.
forvalues i = 1/10 {
    if "`pain_definition'" == "mild" {
        recode r`i'painlv (0=0) (1/3=1) (else=.), gen(r`i'pain)
    }
    else {
        recode r`i'painlv (0/1=0) (2/3=1) (else=.), gen(r`i'pain)
    }
}

* Construct the cognitive domains.
forvalues i = 1/10 {
    gen r`i'memory = r`i'tr20
    gen r`i'orientation = r`i'orient
    if `i' == 6 gen r`i'calculation = .
    else gen r`i'calculation = r`i'verbf
    replace r`i'calculation = 45 if r`i'calculation > 45 & ///
        !mi(r`i'calculation)

    egen r`i'cog = rowtotal(r`i'memory r`i'orientation ///
        r`i'calculation), missing
    egen r`i'cog_items = rownonmiss(r`i'memory r`i'orientation ///
        r`i'calculation)
    replace r`i'cog = . if r`i'cog_items < 3
    drop r`i'cog_items
}

* Baseline covariates.
gen baseline_wave = 1
gen age_f = r1agey
recode ragender (1=0) (2=1) (else=.), gen(sex_f)
recode raeducl (1=0) (2/3=1) (else=.), gen(edu_f)
xtile wealth_f = h1atotf, nq(3)
recode r1mstat (1/3=1) (4/8=0) (else=.), gen(married_f)
recode r1smoken (0=0) (1=1) (else=.), gen(smoke_f)
recode r1drink  (0=0) (1=1) (else=.), gen(drink_f)

foreach v in hibpe diabe hearte lunge arthre cancre {
    recode r1`v' (0=0) (1=1) (else=.), gen(`v'_f)
}
recode r1stroke  (0=0) (1=1) (else=.), gen(stroke_f)
recode r1alzdeme (0=0) (1=1) (else=.), gen(dementia_f)
recode r1parkine (0=0) (1=1) (else=.), gen(parkinson_f)

* Identify the first observed moderate-to-severe pain report.
egen pain_followup_n = rownonmiss(r2pain r3pain r4pain r5pain r6pain ///
    r7pain r8pain r9pain r10pain)
egen pain_group = rowmax(r2pain r3pain r4pain r5pain r6pain ///
    r7pain r8pain r9pain r10pain)

gen index_pain_wave = .
gen double index_pain_year = .
forvalues i = 2/10 {
    replace index_pain_wave = `i' if r`i'pain == 1 & mi(index_pain_wave)
    replace index_pain_year = r`i'survey_year if index_pain_wave == `i'
}

gen last_nopain_wave = .
gen double last_nopain_year = .
forvalues i = 1/9 {
    replace last_nopain_wave = `i' if r`i'pain == 0 & ///
        `i' < index_pain_wave & !mi(index_pain_wave)
    replace last_nopain_year = r`i'survey_year if last_nopain_wave == `i'
}

gen double event_year = index_pain_year if pain_group == 1
gen double event_time = event_year - baseline_year if pain_group == 1
gen double event_interval = index_pain_year - last_nopain_year ///
    if pain_group == 1

* Define the analytic sample.
local elsa_followup
local elsa_analysis_followup
forvalues i = 2/10 {
    gen fu_cog`i' = inw`i' == 1 & ///
        !mi(r`i'survey_year, r`i'memory, r`i'orientation, r`i'calculation)
    gen fu_analysis`i' = fu_cog`i' & inlist(r`i'pain, 0, 1)
    local elsa_followup `elsa_followup' fu_cog`i'
    local elsa_analysis_followup `elsa_analysis_followup' fu_analysis`i'
}
egen n_fu_cog = rowtotal(`elsa_followup')
egen n_fu_analysis = rowtotal(`elsa_analysis_followup')

gen eligible_age = age_f >= 50 & !mi(age_f)
gen no_neurologic = stroke_f == 0 & dementia_f == 0 & parkinson_f == 0
gen baseline_nopain = eligible_age & no_neurologic & r1pain == 0
gen complete_baseline = !mi(baseline_year, r1memory, ///
    r1orientation, r1calculation)
gen complete_followup = n_fu_cog > 0
gen complete_analysis_followup = n_fu_analysis > 0
gen observed_followup_pain = pain_followup_n > 0
gen valid_event_time = pain_group == 0 | ///
    (pain_group == 1 & event_time > 0 & event_interval > 0 & ///
     !mi(event_time, event_interval))
gen sample_main = baseline_nopain & complete_baseline & complete_followup & ///
    complete_analysis_followup & observed_followup_pain & valid_event_time

* Require the first report and the next scheduled wave to be moderate or severe.
if "`pain_definition'" == "persistent" {
    gen persistent_pain = 0 if pain_group == 1
    forvalues wave = 2/9 {
        local next = `wave' + 1
        replace persistent_pain = 1 if index_pain_wave == `wave' & ///
            inw`next' == 1 & inlist(r`next'painlv, 2, 3)
    }
    replace sample_main = 0 if pain_group == 1 & persistent_pain != 1
}

quietly count if sample_main
local elsa_sample = r(N)
foreach v in age_f sex_f edu_f wealth_f married_f smoke_f drink_f ///
    hibpe_f diabe_f hearte_f lunge_f arthre_f cancre_f {
    quietly count if sample_main & mi(`v')
    post miss ("ELSA") ("`v'") (`elsa_sample') (r(N)) ///
        (100 * r(N) / `elsa_sample')
}

* Standardize domains to the analytic baseline distribution.
quietly summarize r1memory if sample_main
local elsa_memory_mean = r(mean)
local elsa_memory_sd   = r(sd)
quietly summarize r1orientation if sample_main
local elsa_orientation_mean = r(mean)
local elsa_orientation_sd   = r(sd)
quietly summarize r1calculation if sample_main
local elsa_calculation_mean = r(mean)
local elsa_calculation_sd   = r(sd)

forvalues i = 1/10 {
    gen r`i'memory_z = (r`i'memory - `elsa_memory_mean') / `elsa_memory_sd'
    gen r`i'orientation_z = ///
        (r`i'orientation - `elsa_orientation_mean') / `elsa_orientation_sd'
    gen r`i'calculation_z = ///
        (r`i'calculation - `elsa_calculation_mean') / `elsa_calculation_sd'
    egen r`i'domain_mean = rowmean(r`i'memory_z r`i'orientation_z ///
        r`i'calculation_z)
    replace r`i'domain_mean = . if ///
        mi(r`i'memory_z, r`i'orientation_z, r`i'calculation_z)
}

quietly summarize r1domain_mean if sample_main
local elsa_cognitive_mean = r(mean)
local elsa_cognitive_sd   = r(sd)
forvalues i = 1/10 {
    gen r`i'cognitive_z = ///
        (r`i'domain_mean - `elsa_cognitive_mean') / `elsa_cognitive_sd'
}

quietly count
post flow ("ELSA") (1) ("Participants at wave 1") (r(N))
quietly count if eligible_age & complete_baseline
post flow ("ELSA") (2) ("Aged 50 or older with complete baseline cognition") (r(N))
quietly count if eligible_age & complete_baseline & no_neurologic
post flow ("ELSA") (3) ("No stroke, dementia, or Parkinson's disease at baseline") (r(N))
quietly count if eligible_age & complete_baseline & no_neurologic & r1pain == 0
post flow ("ELSA") (4) ("No moderate-to-severe pain at baseline") (r(N))
quietly count if baseline_nopain & complete_baseline & complete_followup
post flow ("ELSA") (5) ("At least one complete cognitive follow-up") (r(N))
quietly count if baseline_nopain & complete_baseline & complete_followup & ///
    observed_followup_pain
post flow ("ELSA") (6) ("At least one classifiable follow-up pain assessment") (r(N))
quietly count if sample_main
post flow ("ELSA") (7) ("Complete cognition and pain at a common follow-up") (r(N))

label define sex_lbl 0 "Male" 1 "Female", replace
label define edu_lbl 0 "Below high school" 1 "High school or above", replace
label define wealth_lbl 1 "Low" 2 "Intermediate" 3 "High", replace
label define yesno_lbl 0 "No" 1 "Yes", replace
label define marriage_lbl 0 "Not married" 1 "Married", replace
label define pain_lbl 0 "Comparison group" ///
    1 "First-report group", replace
label define age_group_lbl 0 "<70 years" 1 ">=70 years", replace

label values sex_f sex_lbl
label values edu_f edu_lbl
label values wealth_f wealth_lbl
label values married_f marriage_lbl
label values smoke_f drink_f hibpe_f diabe_f hearte_f lunge_f arthre_f ///
    cancre_f stroke_f dementia_f parkinson_f yesno_lbl
label values pain_group pain_lbl

label var hibpe_f  "Hypertension"
label var diabe_f  "Diabetes"
label var hearte_f "Heart disease"
label var lunge_f  "Chronic lung disease"
label var arthre_f "Arthritis"
label var cancre_f "Cancer"

local elsa_inw
local elsa_pain
local elsa_painlv
local elsa_age
local elsa_year
local elsa_cog
local elsa_cognitive
local elsa_memory
local elsa_memory_z
local elsa_orientation
local elsa_orientation_z
local elsa_calculation
local elsa_calculation_z
forvalues i = 1/10 {
    local elsa_inw           `elsa_inw' inw`i'
    local elsa_pain          `elsa_pain' r`i'pain
    local elsa_painlv        `elsa_painlv' r`i'painlv
    local elsa_age           `elsa_age' r`i'agey
    local elsa_year          `elsa_year' r`i'survey_year
    local elsa_cog           `elsa_cog' r`i'cog
    local elsa_cognitive     `elsa_cognitive' r`i'cognitive_z
    local elsa_memory        `elsa_memory' r`i'memory
    local elsa_memory_z      `elsa_memory_z' r`i'memory_z
    local elsa_orientation   `elsa_orientation' r`i'orientation
    local elsa_orientation_z `elsa_orientation_z' r`i'orientation_z
    local elsa_calculation   `elsa_calculation' r`i'calculation
    local elsa_calculation_z `elsa_calculation_z' r`i'calculation_z
}

keep idauniq baseline_wave baseline_year age_f sex_f edu_f wealth_f ///
    married_f smoke_f drink_f hibpe_f diabe_f hearte_f lunge_f arthre_f ///
    cancre_f stroke_f dementia_f parkinson_f no_neurologic pain_group ///
    index_pain_wave index_pain_year last_nopain_wave last_nopain_year ///
    event_year event_time event_interval sample_main eligible_age ///
    baseline_nopain complete_baseline complete_followup ///
    complete_analysis_followup ///
    observed_followup_pain valid_event_time `elsa_inw' `elsa_pain' ///
    `elsa_painlv' `elsa_age' `elsa_year' `elsa_cog' `elsa_cognitive' ///
    `elsa_memory' `elsa_memory_z' `elsa_orientation' ///
    `elsa_orientation_z' `elsa_calculation' `elsa_calculation_z'
compress
save "$working_data/elsa_prepared_wide.dta", replace

keep if sample_main == 1
reshape long inw r@pain r@painlv r@agey r@survey_year r@cog ///
    r@cognitive_z r@memory r@memory_z r@orientation r@orientation_z ///
    r@calculation r@calculation_z, i(idauniq) j(wave)

rename rpain pain
rename rpainlv pain_level
rename ragey age
rename rsurvey_year survey_year
rename rcog cognition_score
rename rcognitive_z cognitive_z
rename rmemory memory_score
rename rmemory_z memory_z
rename rorientation orientation_score
rename rorientation_z orientation_z
rename rcalculation calculation_score
rename rcalculation_z calculation_z

keep if inw == 1 & !mi(survey_year) & inlist(pain, 0, 1)
gen double time = survey_year - baseline_year
drop if time < 0
gen byte post_pain = pain_group == 1 & survey_year >= event_year
replace post_pain = 0 if pain_group == 0
gen double time_after_pain = max(time - event_time, 0) if pain_group == 1
replace time_after_pain = 0 if pain_group == 0
gen age_group = age_f >= 70 if !mi(age_f)
label values age_group age_group_lbl
gen str6 cohort = "ELSA"
tostring idauniq, gen(pid) format(%15.0f) force
gen double pid_num = idauniq

label var cognitive_z       "Global cognition"
label var orientation_z     "Orientation"
label var calculation_z     "Semantic fluency"
label var memory_z          "Episodic memory"
label var cognition_score   "Global cognition score"
label var orientation_score "Orientation score"
label var calculation_score "Semantic fluency score"
label var memory_score      "Episodic memory score"
label var age_group         "Age group"
label var sex_f             "Sex"
label var edu_f             "Education"
label var wealth_f          "Non-housing financial wealth"
label var married_f         "Marital status"
label var smoke_f           "Current smoking"
label var drink_f           "Any alcohol use"
label var survey_year       "Calendar year of interview"
label var pain              "Pain status"
label var event_time        "Years from baseline to first moderate-to-severe pain report"
label var event_interval    "Years between last negative and first positive assessment"

isid pid wave
compress
save "$working_data/elsa_analysis_long.dta", replace

* Combined analysis data

use "$working_data/hrs_analysis_long.dta", clear
append using "$working_data/elsa_analysis_long.dta"
encode cohort, gen(cohort_id)
sort cohort_id pid wave
isid cohort pid wave
compress
save "$working_data/two_cohorts_analysis_long.dta", replace

postclose flow
postclose miss

use `sample_flow', clear
if "`pain_definition'" == "persistent" {
    replace criterion = "Eligible controls or consecutive-pain cases" if step == 7
}
gen byte cohort_order = cond(cohort == "HRS", 1, 2)
sort cohort_order step
drop cohort_order
save "$working_data/sample_flow.dta", replace

use `covariate_missingness', clear
gen byte cohort_order = cond(cohort == "HRS", 1, 2)
sort cohort_order covariate
drop cohort_order
save "$working_data/covariate_missingness.dta", replace

* Multiple imputation and propensity score matching

clear all
set more off
set maxvar 30000
set varabbrev off
set seed 20260729
version 18

global root "`c(pwd)'"
global raw_data "$root/Input"
global working_data "$root/Output"
if "`pain_definition'" == "mild" {
    global working_data "$root/Output/mild_sensitivity"
}
if "`pain_definition'" == "persistent" {
    global working_data "$root/Output/persistent_sensitivity"
    capture mkdir "$working_data"
}

local M = 20

* Person-level variables used in imputation and matching

use "$working_data/two_cohorts_analysis_long.dta", clear
sort cohort_id pid_num wave
gen long mi_rowid = _n
bysort cohort pid: egen byte followup_waves = total( ///
    wave > baseline_wave & !mi(cognitive_z))
bysort cohort pid: egen double baseline_cognitive_z = max( ///
    cond(wave == baseline_wave, cognitive_z, .))
save "$working_data/analysis_long_indexed.dta", replace

local raw_covariates "sex_f edu_f wealth_f married_f smoke_f drink_f"
local raw_covariates "`raw_covariates' hibpe_f diabe_f hearte_f"
local raw_covariates "`raw_covariates' lunge_f arthre_f cancre_f"

local imp_covariates "sex_imp edu_imp wealth_imp married_imp smoke_imp drink_imp"
local imp_covariates "`imp_covariates' hibpe_imp diabe_imp hearte_imp"
local imp_covariates "`imp_covariates' lunge_imp arthre_imp cancre_imp"

local ps_covariates "age_f sex_imp edu_imp wealth_intermediate wealth_high"
local ps_covariates "`ps_covariates' married_imp smoke_imp drink_imp"
local ps_covariates "`ps_covariates' hibpe_imp diabe_imp hearte_imp"
local ps_covariates "`ps_covariates' lunge_imp arthre_imp cancre_imp"
local ps_covariates "`ps_covariates' orientation_z calculation_z memory_z"

local balance_by_m "$working_data/_psm_balance_by_m_temp.dta"
local matching_by_m "$working_data/_psm_summary_by_m_temp.dta"
local imputation_info "$working_data/_mi_imputation_temp.dta"
postfile bal str8 cohort int m str50 covariate ///
    double smd_before smd_after using "`balance_by_m'", replace
postfile match str8 cohort int m long eligible pain_group controls ///
    matched_pairs double caliper match_rate max_smd_before max_smd_after ///
    using "`matching_by_m'", replace
postfile miinfo str8 cohort str20 variable str20 method ///
    long missing_n total_n int imputations using "`imputation_info'", replace

capture erase "$working_data/_mi_stack_HRS.dta"
capture erase "$working_data/_mi_stack_ELSA.dta"
capture erase "$working_data/_psm_diagnostics_stack.dta"

* Cohort-specific chained multiple imputation

foreach study in HRS ELSA {
    use "$working_data/analysis_long_indexed.dta", clear
    bysort cohort pid: egen double last_cog_year = max( ///
        cond(!mi(cognitive_z), survey_year, .))
    keep if cohort == "`study'" & wave == baseline_wave
    isid pid

    tempfile coverage
    preserve
        keep pid event_year last_cog_year
        save `coverage'
    restore

    keep pid pain_group age_f sex_f edu_f wealth_f married_f smoke_f ///
        drink_f hibpe_f diabe_f hearte_f lunge_f arthre_f cancre_f ///
        cognition_score orientation_score calculation_score memory_score ///
        cognitive_z orientation_z calculation_z memory_z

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

    local total_n = _N
    if "`study'" == "HRS" {
        foreach item in "married_imp married_f logit" ///
                         "smoke_imp smoke_f logit" ///
                         "drink_imp drink_f logit" {
            gettoken imp item : item
            gettoken raw method : item
            quietly count if mi(`raw')
            post miinfo ("`study'") ("`raw'") ("`method'") ///
                (r(N)) (`total_n') (`M')
        }

        mi set mlong
        mi register imputed married_imp smoke_imp drink_imp
        mi register regular pid pain_group age_f sex_imp edu_imp wealth_imp ///
            hibpe_imp diabe_imp hearte_imp lunge_imp arthre_imp cancre_imp ///
            cognition_score orientation_score calculation_score memory_score ///
            cognitive_z orientation_z calculation_z memory_z

        mi impute chained ///
            (logit, augment) married_imp smoke_imp drink_imp ///
            = pain_group age_f i.sex_imp i.edu_imp i.wealth_imp ///
              i.hibpe_imp i.diabe_imp i.hearte_imp i.lunge_imp ///
              i.arthre_imp i.cancre_imp orientation_z calculation_z memory_z, ///
            add(`M') burnin(20) rseed(20260729) dots ///
            savetrace("$working_data/mi_trace_HRS.dta", replace)
    }
    else {
        foreach item in "edu_imp edu_f logit" ///
                         "wealth_imp wealth_f mlogit" ///
                         "married_imp married_f logit" ///
                         "drink_imp drink_f logit" {
            gettoken imp item : item
            gettoken raw method : item
            quietly count if mi(`raw')
            post miinfo ("`study'") ("`raw'") ("`method'") ///
                (r(N)) (`total_n') (`M')
        }

        mi set mlong
        mi register imputed edu_imp wealth_imp married_imp drink_imp
        mi register regular pid pain_group age_f sex_imp smoke_imp ///
            hibpe_imp diabe_imp hearte_imp lunge_imp arthre_imp cancre_imp ///
            cognition_score orientation_score calculation_score memory_score ///
            cognitive_z orientation_z calculation_z memory_z

        mi impute chained ///
            (mlogit, augment) wealth_imp ///
            (logit, augment) edu_imp married_imp drink_imp ///
            = pain_group age_f i.sex_imp i.smoke_imp ///
              i.hibpe_imp i.diabe_imp i.hearte_imp i.lunge_imp ///
              i.arthre_imp i.cancre_imp orientation_z calculation_z memory_z, ///
            add(`M') burnin(20) rseed(20260730) dots ///
            savetrace("$working_data/mi_trace_ELSA.dta", replace)
    }

    save "$working_data/mi_baseline_`study'.dta", replace

    * Matching is repeated within every imputed dataset

    forvalues m = 1/`M' {
        use "$working_data/mi_baseline_`study'.dta", clear
        mi extract `m', clear
        merge 1:1 pid using `coverage', assert(match) nogen

        gen byte wealth_intermediate = wealth_imp == 2
        gen byte wealth_high = wealth_imp == 3
        label var wealth_intermediate "Non-housing financial wealth: Intermediate"
        label var wealth_high "Non-housing financial wealth: High"

        quietly logit pain_group `ps_covariates'
        predict double logit_ps, xb
        quietly summarize logit_ps
        local caliper = .05 * r(sd)
        drop logit_ps

        set seed `=20260729 + `m''
        gen double match_order = runiform()
        sort match_order
        psmatch2 pain_group `ps_covariates', logit odds neighbor(1) ///
            caliper(`caliper') noreplacement common

        gen byte psm_sample = ///
            (pain_group == 1 & _support == 1 & !mi(_n1)) | ///
            (pain_group == 0 & _weight > 0 & !mi(_weight))
        gen long pair_id = _n1 if psm_sample & pain_group == 1
        replace pair_id = _id if psm_sample & pain_group == 0
        bysort pair_id: assert _N == 2 if psm_sample
        bysort pair_id: egen double pair_event_year = max(event_year) ///
            if psm_sample
        gen byte control_covered = pain_group == 0 & ///
            last_cog_year >= pair_event_year & ///
            !mi(last_cog_year, pair_event_year) if psm_sample
        bysort pair_id: egen byte pair_covered = max(control_covered) ///
            if psm_sample
        gen double propensity_score = invlogit(_pscore)

        quietly summarize pain_group
        local prevalence = r(mean)
        gen double iptw = `prevalence' / propensity_score if pain_group == 1
        replace iptw = (1 - `prevalence') / (1 - propensity_score) ///
            if pain_group == 0
        quietly summarize iptw, detail
        replace iptw = r(p1) if iptw < r(p1)
        replace iptw = r(p99) if iptw > r(p99) & !mi(iptw)

        quietly count if pain_group == 1
        local exposed = r(N)
        quietly count if pain_group == 0
        local controls = r(N)
        quietly count if psm_sample & pain_group == 1
        local matched_exposed = r(N)
        quietly count if psm_sample & pain_group == 0
        local matched_controls = r(N)
        assert `matched_exposed' == `matched_controls'

        local max_before = 0
        local max_after = 0
        foreach var of local ps_covariates {
            quietly summarize `var' if pain_group == 1
            local mean1 = r(mean)
            local var1 = r(Var)
            quietly summarize `var' if pain_group == 0
            local mean0 = r(mean)
            local var0 = r(Var)
            local smd_before = (`mean1' - `mean0') / ///
                sqrt((`var1' + `var0') / 2)

            quietly summarize `var' if psm_sample & pain_group == 1
            local mean1 = r(mean)
            local var1 = r(Var)
            quietly summarize `var' if psm_sample & pain_group == 0
            local mean0 = r(mean)
            local var0 = r(Var)
            local smd_after = (`mean1' - `mean0') / ///
                sqrt((`var1' + `var0') / 2)

            local var_label : variable label `var'
            if "`var_label'" == "" local var_label "`var'"
            if "`var'" == "age_f" local var_label "Age"
            if "`study'" == "ELSA" & "`var'" == "calculation_z" ///
                local var_label "Semantic fluency"
            local var_label = subinstr("`var_label'", ", n (%)", "", .)
            post bal ("`study'") (`m') ("`var_label'") ///
                (`smd_before') (`smd_after')

            if abs(`smd_before') > `max_before' & !mi(`smd_before') ///
                local max_before = abs(`smd_before')
            if abs(`smd_after') > `max_after' & !mi(`smd_after') ///
                local max_after = abs(`smd_after')
        }

        local match_rate = 100 * `matched_exposed' / `exposed'
        post match ("`study'") (`m') (_N) (`exposed') (`controls') ///
            (`matched_exposed') (`caliper') (`match_rate') ///
            (`max_before') (`max_after')

        label var age_f       "Age at baseline, mean (SD), years"
        label var sex_imp     "Sex, n (%)"
        label var edu_imp     "Educational level, n (%)"
        label var wealth_imp  "Non-housing financial wealth, n (%)"
        label var married_imp "Married, n (%)"
        label var smoke_imp   "Current smoking, n (%)"
        label var drink_imp   "Any alcohol use, n (%)"
        label var hibpe_imp   "Hypertension, n (%)"
        label var diabe_imp   "Diabetes, n (%)"
        label var hearte_imp  "Heart disease, n (%)"
        label var lunge_imp   "Chronic lung disease, n (%)"
        label var arthre_imp  "Arthritis, n (%)"
        label var cancre_imp  "Cancer, n (%)"

        if `m' == 1 {
            sort pid
            save "$working_data/psm_baseline_`study'.dta", replace

            dtable age_f i.sex_imp i.edu_imp i.wealth_imp i.married_imp ///
                i.smoke_imp i.drink_imp i.hibpe_imp i.diabe_imp ///
                i.hearte_imp i.lunge_imp i.arthre_imp i.cancre_imp ///
                orientation_z calculation_z memory_z if psm_sample, ///
                by(pain_group, tests) ///
                sample(, statistics(frequency) place(seplabels)) ///
                nformat(%9.3f mean sd fvpercent pvalue) ///
                sformat("(%s%%)" fvpercent)
            collect clear
        }

        preserve
            keep pid pain_group psm_sample propensity_score `imp_covariates'
            gen int m = `m'
            gen str8 cohort = "`study'"
            save "$working_data/_psm_diagnostics_current.dta", replace
            if `m' == 1 & "`study'" == "HRS" {
                save "$working_data/_psm_diagnostics_stack.dta", replace
            }
            else {
                append using "$working_data/_psm_diagnostics_stack.dta"
                save "$working_data/_psm_diagnostics_stack.dta", replace
            }
        restore

        keep pid `imp_covariates' wealth_intermediate wealth_high ///
            psm_sample pair_id pair_covered propensity_score iptw
        save "$working_data/_mi_ids_`study'.dta", replace

        use "$working_data/analysis_long_indexed.dta", clear
        keep if cohort == "`study'"
        merge m:1 pid using "$working_data/_mi_ids_`study'.dta", ///
            assert(match) nogen
        gen int m_index = `m'

        if `m' == 1 {
            save "$working_data/_mi_stack_`study'.dta", replace
        }
        else {
            append using "$working_data/_mi_stack_`study'.dta"
            save "$working_data/_mi_stack_`study'.dta", replace
        }
    }
}

postclose bal
postclose match
postclose miinfo

* Import the matched stacks as one MI dataset

use "$working_data/analysis_long_indexed.dta", clear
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
gen byte wealth_intermediate = wealth_imp == 2 if !mi(wealth_imp)
gen byte wealth_high = wealth_imp == 3 if !mi(wealth_imp)
gen byte psm_sample = .
gen long pair_id = .
gen byte pair_covered = .
gen double propensity_score = .
gen double iptw = .
gen int m_index = 0

append using "$working_data/_mi_stack_HRS.dta"
append using "$working_data/_mi_stack_ELSA.dta"
save "$working_data/_mi_flong_all.dta", replace

mi import flong, m(m_index) id(mi_rowid) ///
    imputed(edu_imp wealth_imp married_imp smoke_imp drink_imp ///
        wealth_intermediate wealth_high psm_sample pair_id pair_covered ///
        propensity_score iptw)
mi update
save "$working_data/two_cohorts_mi_psm_long.dta", replace

preserve
    mi extract 1, clear
    keep if psm_sample
    save "$working_data/two_cohorts_psm_analysis_long.dta", replace
    keep if cohort == "HRS"
    save "$working_data/hrs_psm_analysis_long.dta", replace
restore

preserve
    use "$working_data/two_cohorts_psm_analysis_long.dta", clear
    keep if cohort == "ELSA"
    save "$working_data/elsa_psm_analysis_long.dta", replace
restore

* Aggregate matching diagnostics across imputations

use "`balance_by_m'", clear
save "$working_data/psm_balance_by_imputation.dta", replace
collapse (mean) smd_before smd_after ///
    (min) smd_before_min=smd_before smd_after_min=smd_after ///
    (max) smd_before_max=smd_before smd_after_max=smd_after, ///
    by(cohort covariate)
gen byte cohort_order = cond(cohort == "HRS", 1, 2)
sort cohort_order covariate
drop cohort_order
label var cohort "Cohort"
label var covariate "Covariate"
label var smd_before "Mean SMD before matching"
label var smd_after "Mean SMD after matching"
save "$working_data/psm_balance.dta", replace

use "`matching_by_m'", clear
save "$working_data/psm_summary_by_imputation.dta", replace
collapse (firstnm) eligible pain_group controls ///
    (mean) matched_pairs_mean=matched_pairs caliper match_rate ///
        max_smd_before max_smd_after ///
    (median) matched_pairs=matched_pairs ///
    (min) matched_pairs_min=matched_pairs caliper_min=caliper ///
    (max) matched_pairs_max=matched_pairs caliper_max=caliper, ///
    by(cohort)
gen int imputations = `M'
gen byte cohort_order = cond(cohort == "HRS", 1, 2)
sort cohort_order
drop cohort_order
label var cohort "Cohort"
label var eligible "Eligible participants"
label var pain_group "Participants in pain group"
label var controls "No moderate/severe pain report"
label var matched_pairs "Median matched pairs"
label var matched_pairs_min "Minimum matched pairs"
label var matched_pairs_max "Maximum matched pairs"
label var caliper "Mean caliper on the logit scale"
label var match_rate "Mean matched pain group, %"
label var max_smd_before "Mean maximum absolute SMD before matching"
label var max_smd_after "Mean maximum absolute SMD after matching"
save "$working_data/psm_summary.dta", replace

use "$working_data/_psm_diagnostics_stack.dta", clear
sort cohort m pid
save "$working_data/psm_diagnostics_long.dta", replace

use "`imputation_info'", clear
gen double missing_percent = 100 * missing_n / total_n
label var cohort "Cohort"
label var variable "Imputed variable"
label var method "Conditional model"
label var missing_n "Participants with missing data"
label var missing_percent "Missing, %"
label var imputations "Number of imputations"
save "$working_data/mi_imputation_summary.dta", replace

capture erase "$working_data/_mi_stack_HRS.dta"
capture erase "$working_data/_mi_stack_ELSA.dta"
capture erase "$working_data/_mi_ids_HRS.dta"
capture erase "$working_data/_mi_ids_ELSA.dta"
capture erase "$working_data/_mi_flong_all.dta"
capture erase "$working_data/_psm_diagnostics_current.dta"
capture erase "$working_data/_psm_diagnostics_stack.dta"
capture erase "`balance_by_m'"
capture erase "`matching_by_m'"
capture erase "`imputation_info'"

* Lagged health indicators for supplementary analysis
tempfile eligible_ids hrs_health
use "$working_data/analysis_long_indexed.dta", clear
keep cohort pid
duplicates drop
isid cohort pid
save `eligible_ids'

use "$raw_data/randhrs1992_2020v2.dta", clear
local health_vars
forvalues wave = 7/15 {
    local health_vars `health_vars' r`wave'cesd r`wave'sleepr
}
keep hhidpn `health_vars'
reshape long r@cesd r@sleepr, i(hhidpn) j(wave)
rename rcesd cesd
rename rsleepr sleepr
bysort hhidpn (wave): gen double lag_cesd = cesd[_n-1]
bysort hhidpn (wave): gen byte lag_sleepr = sleepr[_n-1]
replace lag_cesd = cesd if wave == 7
replace lag_sleepr = sleepr if wave == 7
tostring hhidpn, gen(pid) format(%15.0f) force
gen str6 cohort = "HRS"
keep cohort pid wave lag_cesd lag_sleepr
save `hrs_health'

use "$raw_data/gh_elsa_h.dta", clear
local health_vars
forvalues wave = 1/10 {
    local health_vars `health_vars' r`wave'cesd r`wave'sleepr
}
keep idauniq `health_vars'
reshape long r@cesd r@sleepr, i(idauniq) j(wave)
rename rcesd cesd
rename rsleepr sleepr
bysort idauniq (wave): gen double lag_cesd = cesd[_n-1]
bysort idauniq (wave): gen byte lag_sleepr = sleepr[_n-1]
replace lag_cesd = cesd if wave == 1
replace lag_sleepr = sleepr if wave == 1
tostring idauniq, gen(pid) format(%15.0f) force
gen str6 cohort = "ELSA"
keep cohort pid wave lag_cesd lag_sleepr
append using `hrs_health'
replace lag_cesd = . if !inrange(lag_cesd, 0, 8)
replace lag_sleepr = . if !inlist(lag_sleepr, 0, 1)
merge m:1 cohort pid using `eligible_ids', keep(match) nogen
isid cohort pid wave
label var lag_cesd "Depressive symptoms at the preceding scheduled wave"
label var lag_sleepr "Restless sleep at the preceding scheduled wave"
save "$working_data/lagged_health_covariates.dta", replace
