* Table S1. Propensity score matching summary

version 18
clear all
set more off

global root "`c(pwd)'"

use "$root/Output/psm_summary.dta", clear
keep cohort eligible pain_group controls matched_pairs ///
    matched_pairs_min matched_pairs_max caliper match_rate ///
    max_smd_before max_smd_after

order cohort eligible pain_group controls matched_pairs ///
    matched_pairs_min matched_pairs_max caliper match_rate ///
    max_smd_before max_smd_after

label var cohort "Cohort"
label var eligible "Eligible participants"
label var pain_group "First moderate/severe report"
label var controls "No moderate/severe report"
label var matched_pairs "Matched pairs, median"
label var matched_pairs_min "Matched pairs, minimum"
label var matched_pairs_max "Matched pairs, maximum"
label var caliper "Caliper, mean"
label var match_rate "Matched pain group, %, mean"
label var max_smd_before "Maximum absolute SMD before, mean"
label var max_smd_after "Maximum absolute SMD after, mean"

export excel using "$root/Output/TableS1_matching_summary.xlsx", ///
    firstrow(varlabels) replace

putexcel set "$root/Output/TableS1_matching_summary.xlsx", modify
putexcel H2:H3, nformat("0.000")
putexcel I2:I3, nformat("0.0")
putexcel J2:K3, nformat("0.000")
putexcel save
