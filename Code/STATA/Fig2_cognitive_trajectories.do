* Figure 2. Cognitive trajectories around the first observed moderate-to-severe pain report

version 18
clear all
set more off
global root "`c(pwd)'"
global working_data "$root/Output"
global figures "$root/Output"
set scheme s1mono

local panel = 0
local graphs
foreach study in HRS ELSA {
    local row_label = cond("`study'" == "HRS", "A", "B")

    foreach outcome in cognitive_z orientation_z calculation_z memory_z {
        local panel = `panel' + 1
        use "$working_data/margins_`study'_`outcome'.dta", clear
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
            (line estimate time if pain_group == 0, sort ///
                lcolor("52 152 219") lwidth(medthick)) ///
            (line estimate time if pain_group == 1, sort ///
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
            name(main`panel', replace) nodraw

        local graphs "`graphs' main`panel'"
    }
}

graph combine `graphs', cols(2) xsize(7.2) ysize(10.4) ///
    graphregion(color(white) lcolor(white)) imargin(tiny) ///
    name(main_figure, replace)
graph export "$figures/Fig2_pain_cognitive_trajectories.pdf", replace
