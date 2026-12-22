# power.ctepd

## Power and sample size for clinical trials and epidemiology

“power.ctepd” is a R package for power and sample size calculations.
Documentation and examples are on the package website:
<https://statapps.github.io/power.ctepd/>

Please use the following steps to install ‘power.ctepd’ package:

1.  First, install the ‘remotes’ package. You can skip this step if you
    have ‘remotes’ installed in your R. Invoke R and then type

    ``` r

    install.packages("remotes")
    ```

2.  Install the “power.ctepd” package with the R command

    ``` r

    remotes::install_github("statapps/power.ctepd")
    ```

## Online calculator

Sample size and power for quantile regression can also be computed
without installing R, using the Shiny calculator at
<https://statapps-qreg-samplesize.share.connect.posit.cloud/> (the same
app is started locally by
[`run.rq.app()`](https://statapps.github.io/power.ctepd/reference/run.rq.app.md)).

## Paper

The methods for quantile regression are described in

Gong, Z. and Chen, B. E. (2026). Power and sample size for quantile
regression with homoscedastic and location–scale errors.
arXiv:2612.33825. [arXiv](https://arxiv.org/abs/2612.33825) \|
[PDF](https://github.com/statapps/power.ctepd/blob/master/paper/Gong26_submitted.pdf)

Version history,

1.  version 0.05 is the initial version, with support for one sample
    survival distribution (2016).
2.  version 0.06: add sample size for Simon’s pick winner design(2016).
3.  version 0.07: add sample size for case control SNP analysis (2017).
4.  version 0.08: add sample size for false discovery rate (FDR) with
    t-tests (2017).
5.  version 0.09: bug fixes (2026): smr.ca expected deaths (daily rates,
    person-years method); power.rq.test, kerneldens and quantile
    regression variance; ia.adj and hr \> 1 in power.2surv.test;
    arcSinCI and normCI limits; smallest n in n.pick.winner and
    power.fdr.tt; power.surv.test now reports the adjusted followup and
    renames median.dur to pyear.per.pt; R CMD check clean.
6.  version 0.11: smr.ca takes the calendar year of entry (year
    argument) and accepts sex as “male”/“female”; add sim.rq.power
    (Monte Carlo check of power.rq.test) and run.rq.app (Shiny
    calculator for quantile regression sample size); arcSinCI and normCI
    removed (moved to the lpl package); conditional power messages use
    message(); DESCRIPTION, CITATION and help pages updated for CRAN
    (2026).
