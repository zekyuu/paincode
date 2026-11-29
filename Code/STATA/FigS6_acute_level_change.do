* Figure S6. Trajectories allowing a level shift at the first observed moderate-to-severe pain report

version 18
clear all
set more off
set maxvar 30000
set varabbrev off

global root "`c(pwd)'"
global working_data "$root/Output"
global figures "$root/Output"

global controls "c.age_f i.sex_imp i.edu_imp i.wealth_imp"
global controls "$controls i.married_imp i.smoke_imp i.drink_imp"
global controls "$controls i.hibpe_imp i.diabe_imp i.hearte_imp"
global controls "$controls i.lunge_imp i.arthre_imp i.cancre_imp"

local studies "HRS ELSA"
local outcomes "cognitive_z orientation_z calculation_z memory_z"

tempfile acute_results acute_checks
postfile acute str8 study str16 outcome str45 outcome_label ///
    byte parameter_id str65 parameter double estimate lb ub p ///
    using `acute_results', replace
postfile acutecheck str8 study str16 outcome byte converged ///
    int imputations long observations_min observations_max ///
    using `acute_checks', replace

use "$working_data/two_cohorts_mi_psm_long.dta", clear

foreach study of local studies {
    preserve
        mi extract 1, clear
        keep if cohort == "`study'" & psm_sample == 1
        tempvar person
        egen `person' = tag(pid_num)
        quietly summarize event_time if pain_group == 1 & `person'
        local event_plot = round(r(mean))
        quietly summarize time
        local study_xmax = ceil(r(max) * 4) / 4
    restore

    foreach outcome of local outcomes {
        local outcome_label : variable label `outcome'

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
            gen byte post_pain = pain_group == 1 & time >= `event_plot'
            gen double time_after_pain = max(time - `event_plot', 0) ///
                if pain_group == 1
            replace time_after_pain = 0 if pain_group == 0
            gen byte series = 1 if pain_group == 0
            replace series = 2 if pain_group == 1 & post_pain == 0
            replace series = 3 if pain_group == 1 & post_pain == 1

            local extra = _N + 1
            set obs `extra'
            replace pain_group = 1 in L
            replace time = `event_plot' in L
            replace post_pain = 0 in L
            replace time_after_pain = 0 in L
            replace series = 2 in L
            sort pain_group time post_pain
            save `grid', replace

            local atlist
            forvalues i = 1/`=_N' {
                local atlist `"`atlist' at(pain_group=(`=pain_group[`i']') time=(`=time[`i']') post_pain=(`=post_pain[`i']') time_after_pain=(`=time_after_pain[`i']'))"'
            }
        restore

        quietly mi estimate, post esampvaryok dots: mixed `outcome' ///
            c.time##i.pain_group c.post_pain c.time_after_pain ///
            $controls if cohort == "`study'" & psm_sample == 1 ///
            || pid_num: c.time, covariance(unstructured) mle

        local M = e(M_mi)
        post acutecheck ("`study'") ("`outcome'") (1) (`M') ///
            (e(N_min_mi)) (e(N_max_mi))

        local expression1 "post_pain"
        local expression2 "time_after_pain"
        local label1 "Immediate change at first observed report"
        local label2 "Slope change after first observed report"
        forvalues k = 1/2 {
            quietly lincom `expression`k''
            post acute ("`study'") ("`outcome'") ("`outcome_label'") ///
                (`k') ("`label`k''") (r(estimate)) (r(lb)) (r(ub)) (r(p))
        }

        quietly margins if _mi_m > 0 & cohort == "`study'" & ///
            psm_sample == 1, `atlist' predict(xb) noesample post

        matrix mb = e(b)
        local n_margin = colsof(mb)

        preserve
            use `grid', clear
            assert _N == `n_margin'
            gen double estimate = .

            forvalues i = 1/`n_margin' {
                local estimate = el(mb, 1, `i')
                replace estimate = `estimate' in `i'
            }

            gen str8 study = "`study'"
            gen str16 outcome = "`outcome'"
            gen double event_plot = `event_plot'
            save "$working_data/acute_margins_`study'_`outcome'.dta", replace
        restore
    }
}
postclose acute
postclose acutecheck

use `acute_results', clear
replace outcome_label = "Semantic fluency" if ///
    study == "ELSA" & outcome == "calculation_z"
save "$working_data/acute_change_estimates.dta", replace

preserve
    gen str8 units = cond(parameter_id == 1, "SD", "SD/year")
    label var study "Cohort"
    label var outcome_label "Cognitive outcome"
    label var parameter "Parameter"
    label var estimate "Estimate"
    label var lb "95% CI lower"
    label var ub "95% CI upper"
    label var p "P value"
    label var units "Units"
    export excel study outcome_label parameter estimate lb ub p units ///
        using "$working_data/FigS6_acute_change_estimates.xlsx", ///
        firstrow(varlabels) replace
restore

use `acute_checks', clear
save "$working_data/acute_change_model_diagnostics.dta", replace
local panel = 0
local graphs
foreach study in HRS ELSA {
    local row_label = cond("`study'" == "HRS", "A", "B")

    foreach outcome in cognitive_z orientation_z calculation_z memory_z {
        local panel = `panel' + 1
        use "$working_data/acute_margins_`study'_`outcome'.dta", clear
        quietly summarize event_plot
        local event = r(mean)
        quietly summarize time
        local xmax = r(max)
        local xlast = floor(`xmax' / 5) * 5
        quietly summarize estimate
        local yrange = r(max) - r(min)
        local ystep = cond(`yrange' <= .60, .10, ///
            cond(`yrange' <= 1.50, .25, .50))
        local ymin = floor((r(min) - .03) / `ystep') * `ystep'
        local ymax = ceil((r(max) + .03) / `ystep') * `ystep'
        quietly summarize estimate if pain_group == 1 & ///
            abs(time - `event') < 1e-8 & post_pain == 0
        local before = r(mean)
        quietly summarize estimate if pain_group == 1 & ///
            abs(time - `event') < 1e-8 & post_pain == 1
        local after = r(mean)

        if "`outcome'" == "cognitive_z" {
            local ytitle "Global cognition z scores"
            local title "`row_label'1"
        }
        else if "`outcome'" == "orientation_z" {
            local ytitle "Orientation z scores"
            local title "`row_label'2"
        }
        else if "`outcome'" == "calculation_z" {
            local ytitle "Attention and calculation z scores"
            if "`study'" == "ELSA" local ytitle "Semantic fluency z scores"
            local title "`row_label'3"
        }
        else {
            local ytitle "Episodic memory z scores"
            local title "`row_label'4"
        }

        twoway ///
            (line estimate time if series == 1, sort ///
                lcolor("52 152 219") lwidth(medthick)) ///
            (line estimate time if series == 2, sort ///
                lcolor("238 54 54") lwidth(medthick)) ///
            (line estimate time if series == 3, sort ///
                lcolor("238 54 54") lwidth(medthick)) ///
            (pci `before' `event' `after' `event', ///
                lcolor("238 54 54") lwidth(medthick)) ///
            (scatter estimate time if pain_group == 1 & ///
                abs(time - `event') < 1e-8, ///
                msymbol(O) msize(small) mcolor("238 54 54")), ///
            xline(`event', lcolor("155 155 155") lpattern(dash) ///
                lwidth(thin)) ///
            title("`title'", position(11) justification(left) ///
                size(small) color(black)) ///
            xtitle("Years since baseline", size(vsmall)) ///
            ytitle("`ytitle'", size(vsmall)) ///
            xscale(range(0 `xmax') lcolor(black)) ///
            xlabel(0(5)`xlast', labsize(vsmall) nogrid) ///
            yscale(range(`ymin' `ymax') lcolor(black)) ///
            ylabel(`ymin'(`ystep')`ymax', format(%4.2f) angle(0) ///
                labsize(vsmall) nogrid) ///
            legend(off) ///
            graphregion(color(white) lcolor(white)) ///
            plotregion(color(white) lcolor(white) margin(small)) ///
            name(acute`panel', replace) nodraw

        local graphs "`graphs' acute`panel'"
    }
}

graph combine `graphs', cols(2) xsize(7.2) ysize(10.4) ///
    graphregion(color(white) lcolor(white)) imargin(tiny) ///
    name(acute_figure, replace)
graph export "$figures/FigS6_acute_change_sensitivity.pdf", replace
