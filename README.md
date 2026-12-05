
<!-- README.md is generated from README.Rmd. Please edit that file -->

# ggKaplanMeier

<!-- badges: start -->
<!-- badges: end -->

Kaplan–Meier plots using the `ggplot2` package, with an overall
Stata-like style. Differences compared to `survminer::ggsurvplot()`
include:

- Transparent pointwise confidence interval and simultaneous confidence
  band areas are always drawn behind survival curves and never over
  them.

- Censor marks are drawn as customizable line segments instead of point
  symbols.

- The risk table title is spaced uniformly with the risk table rows.

- The Kaplan–Meier y-axis title remains fixed in place, unaffected by
  the width of risk table labels.

## Installation

You can install the development version of ggKaplanMeier from
[GitHub](https://github.com/hongconsulting/ggKaplanMeier) with:

``` r
remotes::install_github("hongconsulting/ggKaplanMeier")
```

## Example 1: NCCTG lung cancer data

``` r
library(ggKaplanMeier)
data <- survival::lung
fig1a <- ggKM(data$time * 12 / 365.2425, data$status - 1, breaks.t = seq(0, 30, 6), 
              colors = "#009F6B", title.s = "Overall survival", title.t = "Time (months)")
print(fig1a)
```

![](man/figures/README-example_1-1.png)<!-- -->

``` r
fig1b <- ggKM(data$time * 12 / 365.2425, data$status - 1, data$sex, breaks.t = seq(0, 30, 6), 
              legend.labels = c("Male", "Female"), title.s = "Overall survival", title.t = "Time (months)")
print(fig1b)
```

![](man/figures/README-example_1-2.png)<!-- -->

``` r
print(ggKM.surv.extra(fig1b))
```

![](man/figures/README-example_1-3.png)<!-- -->

## Example 2: Dukes stage B/C colon cancer study

``` r
library(ggKaplanMeier)
data <- survival::colon
fig1 <- ggKM(data$time * 12 / 365.2425, data$status, data$extent, 
             colors = c("#0087BD", "#009F6B", "#FEA500", "#C40233"), 
             legend.direction = "horizontal", legend.just = "center", 
             legend.labels = c("T1", "T2", "T3", "T4"), 
             legend.pos = c(0.5, 0.1), risk.table.prop = 0.2, 
             title.s = "Overall survival", title.t = "Time (months)")
print(fig1)
```

![](man/figures/README-example_2-1.png)<!-- -->

## Example 3: custom CI function

``` r
library(ggKaplanMeier)
data <- survival::lung
f.custom <- function() {
  fit <- survival::survfit(survival::Surv(.time, .status) ~ 1, 
                           conf.type = "arcsin")
  return(data.frame("time" = fit$time, "surv" = fit$surv, 
                    "lower" = fit$lower, "upper" = fit$upper))
}
fig1 <- ggKM(data$time * 12 / 365.2425, data$status - 1, data$sex, CI = f.custom, breaks.t = seq(0, 30, 6),
             legend.labels = c("Male", "Female"), title.s = "Overall survival", title.t = "Time (months)")
print(fig1)
```

![](man/figures/README-example_3-1.png)<!-- -->

## Example 4: pooled multiple imputation estimate versus single-dataset Kaplan–Meier estimate

The arm 0 curve is the pooled Kaplan–Meier estimate, by Rubin’s rules,
across 1000 bootstrap resamples of `survival::lung`, standing in for
multiply imputed datasets.

``` r
library(ggKaplanMeier)
data <- survival::lung
pooled <- lung_pooled()
fig1 <- ggKM.Xvs1(pooled$time, pooled$lower, pooled$surv, pooled$upper, 
                  pooled$atrisk, survtime1 = data$time * 12 / 365.2425,
                  survstatus1 = data$status - 1, breaks.t = seq(0, 30, 6),
                  legend.labels = c("Pooled bootstrap", "Observed"),
                  title.s = "Overall survival", title.t = "Time (months)")
print(fig1)
```

![](man/figures/README-example_4-1.png)<!-- -->

## Example 5: multistate model (Aalen–Johansen)

Probability of being in complete remission (CR) in an acute myeloid
leukaemia trial. Patients enter CR and may leave it by relapse or death.

``` r
library(ggKaplanMeier)
data <- survival::myeloid
data <- survival::tmerge(data[, c("id", "trt")], data, id = id,
                         death = event(futime, death), cr = event(crtime),
                         relapse = event(rltime))
data$event <- ifelse(data$death == 1, "death",
                     ifelse(data$relapse == 1, "relapse",
                            ifelse(data$cr == 1, "CR", "censor")))
fig1 <- ggAJ(data$id, data$tstart * 12 / 365.2425, data$tstop * 12 / 365.2425,
             data$event, as.numeric(data$trt == "B"), state = "CR",
             legend.labels = c("Arm A", "Arm B"),
             title.s = "Probability of being in CR", title.t = "Time (months)")
print(fig1)
```

![](man/figures/README-example_5-1.png)<!-- -->

## Further Reading

1.  Aalen, O.O. and Johansen, S., 1978. An empirical transition matrix
    for non-homogeneous Markov chains based on censored observations.
    *Scandinavian Journal of Statistics*, 5(3), pp. 141–150.
2.  Brookmeyer, R. and Crowley, J., 1982. A confidence interval for the
    median survival time. *Biometrics*, pp. 29–41.
3.  Cox, D.R., 1972. Regression Models and Life-Tables. *Journal of the
    Royal Statistical Society*, Series B. 34(2), pp. 187–220.
4.  Dorey, F.J. and Korn, E.L., 1987. Effective sample sizes for
    confidence intervals for survival probabilities. *Statistics in
    Medicine*, 6(6), pp. 679–687.
5.  Fay, M.P., Brittain, E.H. and Proschan, M.A., 2013. Pointwise
    confidence intervals for a survival distribution with small samples
    or heavy censoring. *Biostatistics*, 14(4), pp. 723–736.
6.  Greenwood, M., 1926. A report on the natural duration of cancer. In:
    *Reports on Public Health and Medical Subjects*, 33, pp. 1–26.
    London: Her Majesty’s Stationery Office, Ministry of Health.
7.  Hollander, M. and McKeague, I.W., 1997. Likelihood ratio-based
    confidence bands for survival functions. *Journal of the American
    Statistical Association*, 92(437), pp. 215–226.
8.  Klein, J.P., Logan, B., Harhoff, M. and Andersen, P.K., 2007.
    Analyzing survival curves at a fixed point in time. *Statistics in
    Medicine*, 26(24), pp. 4505–4519.
9.  Nair, V.N., 1984. Conﬁdence bands for survival functions with
    censored data: a comparative study. *Technometrics*, 26,
    pp. 265–275.
10. Rothman, K.J., 1978. Estimation of confidence limits for the
    cumulative probability of survival in life table analysis. *Journal
    of Chronic Diseases*, 31(8), pp. 557–560.
11. Temkin, N.R., 1978. An analysis for transient states with
    application to tumor shrinkage. *Biometrics*, 34(4), pp. 571–580.
12. Thomas, D.R. and Grunkemeier, G.L., 1975. Confidence interval
    estimation of survival probabilities for censored data. *Journal of
    the American Statistical Association*, 70(352), pp. 865–871.
