* ==============================================================================
* Stata 19 Script: High-vs-Low Categorical REML Meta-Analysis, LOO, Egger, Funnel
* Study Authors: Negin Sane, Maziar Afshar, Yousef Moradi
* Code Author:   Maziar Afshar (maziar.afshar@yahoo.com)
* Run from repository root:
*   do code/02_run_stata_high_low.do
* ==============================================================================
version 19
clear all
set more off

capture mkdir "outputs"
capture mkdir "outputs\stata_plots"
capture log close _all
log using "outputs\stata_high_low_log.txt", text replace

foreach ds in all_t cv_t all_i cv_i {
    display _n "============================================================"
    display "STATA 19 HIGH-VS-LOW VERIFICATION: `ds'"
    display "============================================================"
    clear
    import delimited "data\stata_hl\hl_`ds'.csv", varnames(1) bindquote(strict)
    list author_year total_n hr lower_ci upper_ci ln se

    meta set ln se, studylabel(author_year) studysize(total_n) eslabel(HR) random(reml)
    meta summarize, eform predinterval
    meta summarize, leaveoneout eform
    if _N >= 10 {
        meta bias, egger
        meta funnelplot, note("")
        graph export "outputs\stata_plots\funnel_`ds'.png", as(png) width(3000) replace
    }

    meta forestplot, ///
        columnopts(_id, title("Author, Year")) ///
        ciopts(color(gray)) ///
        markeropts(mcolor(gray)) ///
        gmarkeropts(mcolor(orange_red)) ///
        esrefline(lcolor(dkgreen) lpattern(dash)) ///
        omarkeropts(mcolor(dkgreen)) ///
        transform(`"HR"': exp) ///
        note("Random-effects REML model")
    graph export "outputs\stata_plots\forest_`ds'.png", as(png) width(3000) replace

    meta forestplot, leaveoneout ///
        transform(`"HR"': exp) ///
        ciopts(color(gray)) ///
        markeropts(mcolor(gray)) ///
        esrefline(lcolor(dkgreen) lpattern(dash))
    graph export "outputs\stata_plots\forest_`ds'_loo.png", as(png) width(3000) replace
}

log close _all
exit, clear
