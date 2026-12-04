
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

## Example: NCCTG lung cancer data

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

## Example: Dukes stage B/C colon cancer study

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

## Example: custom CI function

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

## Example: pooled multiple imputation estimate versus single-dataset Kaplan–Meier estimate

The arm 0 curve is the pooled Kaplan–Meier estimate, by Rubin’s rules,
across 1000 bootstrap resamples of `survival::lung`, standing in for
multiply imputed datasets.

``` r
library(ggKaplanMeier)
data <- survival::lung
KMtime0 <- c(0.164, 0.361, 0.394, 0.427, 0.493, 0.854, 0.986, 1.019,
             1.741, 1.774, 1.938, 1.971, 2.004, 2.037, 2.136, 2.333,
             2.596, 2.661, 2.891, 3.023, 3.056, 3.121, 3.45, 3.515,
             3.614, 3.811, 3.877, 4.008, 4.304, 4.337, 4.435, 4.665,
             4.731, 4.764, 4.83, 5.027, 5.125, 5.355, 5.454, 5.487,
             5.585, 5.684, 5.717, 5.75, 5.782, 5.815, 5.881, 5.914,
             5.947, 5.98, 6.012, 6.078, 6.111, 6.177, 6.21, 6.275,
             6.308, 6.374, 6.44, 6.472, 6.538, 6.604, 6.637, 6.67,
             6.801, 6.834, 6.9, 6.932, 6.965, 7.162, 7.261, 7.294,
             7.327, 7.359, 7.392, 7.425, 7.524, 7.557, 7.721, 7.787,
             7.852, 7.885, 7.984, 8.049, 8.082, 8.279, 8.509, 8.739,
             8.772, 8.805, 8.838, 8.871, 8.937, 9.068, 9.167, 9.298,
             9.331, 9.364, 9.396, 9.462, 9.561, 9.594, 9.626, 9.725,
             9.856, 9.889, 9.955, 10.021, 10.054, 10.185, 10.349, 10.514,
             10.809, 10.908, 11.072, 11.171, 11.335, 11.433, 11.499, 11.532,
             11.598, 11.696, 11.861, 11.926, 11.959, 12.189, 12.353, 12.551,
             12.616, 12.715, 12.813, 12.945, 13.273, 13.569, 13.996, 14.062,
             14.095, 14.226, 14.522, 14.588, 14.785, 14.949, 15.015, 15.048,
             15.113, 15.54, 15.672, 16.789, 17.052, 17.085, 17.216, 17.38,
             17.512, 17.84, 18.07, 18.103, 18.333, 18.366, 18.629, 18.859,
             19.154, 19.319, 20.14, 20.501, 21.06, 21.126, 21.487, 21.52,
             22.571, 22.637, 23.163, 23.228, 23.918, 24.017, 24.148, 24.313,
             25.134, 25.988, 26.481, 26.744, 26.974, 27.598, 29.011, 31.705,
             33.183, 33.578)
KMlower0 <- c(1, 0.983, 0.958, 0.951, 0.931, 0.931, 0.918, 0.912,
              0.912, 0.9, 0.894, 0.888, 0.876, 0.871, 0.854, 0.849,
              0.843, 0.843, 0.832, 0.817, 0.812, 0.812, 0.795, 0.795,
              0.784, 0.779, 0.768, 0.768, 0.758, 0.747, 0.747, 0.743,
              0.737, 0.722, 0.717, 0.711, 0.711, 0.701, 0.677, 0.672,
              0.672, 0.667, 0.667, 0.662, 0.662, 0.657, 0.652, 0.637,
              0.627, 0.622, 0.622, 0.617, 0.617, 0.612, 0.607, 0.607,
              0.607, 0.602, 0.602, 0.602, 0.598, 0.582, 0.577, 0.577,
              0.572, 0.567, 0.561, 0.561, 0.561, 0.556, 0.551, 0.546,
              0.54, 0.54, 0.54, 0.54, 0.529, 0.524, 0.524, 0.524,
              0.524, 0.513, 0.513, 0.513, 0.507, 0.502, 0.502, 0.502,
              0.502, 0.496, 0.485, 0.479, 0.479, 0.479, 0.479, 0.472,
              0.467, 0.455, 0.455, 0.45, 0.438, 0.438, 0.438, 0.431,
              0.431, 0.431, 0.425, 0.413, 0.407, 0.407, 0.394, 0.388,
              0.388, 0.382, 0.382, 0.369, 0.363, 0.363, 0.357, 0.351,
              0.332, 0.332, 0.326, 0.326, 0.314, 0.308, 0.295, 0.295,
              0.295, 0.288, 0.288, 0.276, 0.276, 0.276, 0.276, 0.263,
              0.257, 0.257, 0.243, 0.237, 0.23, 0.224, 0.216, 0.216,
              0.216, 0.209, 0.195, 0.195, 0.187, 0.18, 0.166, 0.166,
              0.159, 0.159, 0.159, 0.152, 0.152, 0.144, 0.136, 0.128,
              0.128, 0.119, 0.119, 0.111, 0.095, 0.088, 0.088, 0.073,
              0.073, 0.066, 0.051, 0.051, 0.044, 0.031, 0.031, 0.024,
              0.017, 0.017, 0.01, 0.002, 0.002, 0.002, 0, 0,
              0, 0)
KMsurv0 <- c(1, 0.996, 0.982, 0.978, 0.964, 0.964, 0.956, 0.951,
             0.951, 0.942, 0.938, 0.933, 0.925, 0.92, 0.907, 0.903,
             0.899, 0.899, 0.89, 0.877, 0.873, 0.873, 0.859, 0.859,
             0.85, 0.846, 0.837, 0.837, 0.828, 0.819, 0.819, 0.815,
             0.81, 0.797, 0.792, 0.788, 0.788, 0.779, 0.757, 0.752,
             0.752, 0.748, 0.748, 0.743, 0.743, 0.739, 0.734, 0.72,
             0.711, 0.707, 0.707, 0.702, 0.702, 0.697, 0.693, 0.693,
             0.693, 0.688, 0.688, 0.688, 0.684, 0.67, 0.665, 0.665,
             0.66, 0.655, 0.65, 0.65, 0.65, 0.645, 0.64, 0.635,
             0.63, 0.63, 0.63, 0.63, 0.62, 0.615, 0.615, 0.615,
             0.615, 0.605, 0.605, 0.605, 0.6, 0.595, 0.595, 0.595,
             0.595, 0.589, 0.579, 0.573, 0.573, 0.573, 0.573, 0.568,
             0.562, 0.551, 0.551, 0.546, 0.534, 0.534, 0.534, 0.528,
             0.528, 0.528, 0.522, 0.511, 0.505, 0.505, 0.493, 0.486,
             0.486, 0.48, 0.48, 0.468, 0.462, 0.462, 0.456, 0.45,
             0.431, 0.431, 0.425, 0.425, 0.413, 0.407, 0.394, 0.394,
             0.394, 0.388, 0.388, 0.375, 0.375, 0.375, 0.375, 0.361,
             0.355, 0.355, 0.341, 0.335, 0.328, 0.321, 0.314, 0.314,
             0.314, 0.306, 0.292, 0.292, 0.284, 0.277, 0.262, 0.262,
             0.254, 0.254, 0.254, 0.246, 0.246, 0.238, 0.23, 0.221,
             0.221, 0.213, 0.213, 0.204, 0.187, 0.178, 0.178, 0.16,
             0.16, 0.151, 0.133, 0.133, 0.125, 0.106, 0.106, 0.097,
             0.087, 0.087, 0.078, 0.067, 0.067, 0.067, 0.05, 0.05,
             0.05, 0)
KMupper0 <- c(1, 1, 1, 1, 0.998, 0.998, 0.993, 0.99,
              0.99, 0.985, 0.982, 0.979, 0.973, 0.97, 0.961, 0.958,
              0.954, 0.954, 0.948, 0.937, 0.934, 0.934, 0.923, 0.923,
              0.917, 0.913, 0.906, 0.906, 0.898, 0.891, 0.891, 0.887,
              0.883, 0.872, 0.868, 0.864, 0.864, 0.857, 0.837, 0.833,
              0.833, 0.829, 0.829, 0.824, 0.824, 0.82, 0.816, 0.803,
              0.795, 0.791, 0.791, 0.787, 0.787, 0.783, 0.779, 0.779,
              0.779, 0.774, 0.774, 0.774, 0.77, 0.757, 0.753, 0.753,
              0.748, 0.744, 0.739, 0.739, 0.739, 0.735, 0.73, 0.725,
              0.72, 0.72, 0.72, 0.72, 0.711, 0.706, 0.706, 0.706,
              0.706, 0.697, 0.697, 0.697, 0.692, 0.687, 0.687, 0.687,
              0.687, 0.683, 0.673, 0.668, 0.668, 0.668, 0.668, 0.663,
              0.658, 0.647, 0.647, 0.642, 0.631, 0.631, 0.631, 0.625,
              0.625, 0.625, 0.62, 0.608, 0.603, 0.603, 0.591, 0.585,
              0.585, 0.579, 0.579, 0.567, 0.561, 0.561, 0.555, 0.549,
              0.531, 0.531, 0.524, 0.524, 0.512, 0.506, 0.494, 0.494,
              0.494, 0.488, 0.488, 0.474, 0.474, 0.474, 0.474, 0.46,
              0.453, 0.453, 0.44, 0.433, 0.426, 0.419, 0.411, 0.411,
              0.411, 0.403, 0.389, 0.389, 0.382, 0.374, 0.358, 0.358,
              0.349, 0.349, 0.349, 0.341, 0.341, 0.332, 0.323, 0.315,
              0.315, 0.306, 0.306, 0.298, 0.278, 0.268, 0.268, 0.247,
              0.247, 0.236, 0.216, 0.216, 0.205, 0.182, 0.182, 0.171,
              0.158, 0.158, 0.145, 0.131, 0.131, 0.131, 0.113, 0.113,
              0.113, 0)
KMatrisk0 <- c(228, 227, 223.9, 222.9, 219.9, 219.9, 217.9, 216.8,
               216.8, 214.8, 213.8, 212.8, 210.8, 209.8, 206.9, 205.9,
               204.9, 204.9, 202.9, 199, 198, 198, 193.9, 193.9,
               191.9, 190.9, 188.9, 188.9, 186.9, 184.8, 184.8, 183.9,
               182.9, 179.8, 178.8, 177.8, 177.8, 175.8, 170.8, 169.7,
               169.7, 167.7, 166.7, 164.7, 164.7, 163.7, 161.7, 158.6,
               156.6, 155.6, 155.6, 154.6, 153.6, 151.6, 150.7, 150.7,
               149.7, 147.8, 146.9, 146.9, 144.8, 141.8, 139.8, 138.8,
               137.8, 136.8, 135.8, 135.8, 134.8, 133.9, 131.8, 129.7,
               128.7, 128.7, 127.7, 125.6, 123.6, 122.6, 121.6, 120.7,
               120.7, 118.7, 116.7, 116.7, 115.7, 114.7, 113.6, 112.6,
               111.6, 110.6, 107.6, 106.6, 105.6, 104.6, 103.6, 102.6,
               100.6, 98.7, 98.7, 97.7, 95.7, 93.6, 93.6, 92.5,
               91.5, 90.5, 88.5, 85.5, 84.5, 84.5, 82.5, 80.6,
               80.6, 78.5, 78.5, 76.5, 75.5, 75.5, 74.6, 73.6,
               70.5, 70.5, 68.5, 68.5, 66.6, 64.5, 62.6, 60.5,
               60.5, 58.4, 58.4, 56.5, 56.5, 55.5, 54.6, 52.6,
               51.6, 51.6, 49.7, 47.7, 46.8, 45.8, 44.7, 43.7,
               43.7, 42.7, 40.7, 38.8, 37.8, 36.8, 34.8, 34.8,
               32.8, 32.8, 31.8, 30.8, 29.8, 27.9, 26.9, 25.9,
               25.9, 24, 24, 23, 21, 20, 20, 18,
               18, 17, 15, 15, 14, 12, 12, 10,
               9, 9, 8, 6, 5, 5, 3, 2,
               2, 0)
fig1 <- ggKM.Xvs1(KMtime0, KMlower0, KMsurv0, KMupper0, KMatrisk0,
                  survtime1 = data$time * 12 / 365.2425,
                  survstatus1 = data$status - 1, breaks.t = seq(0, 30, 6),
                  legend.labels = c("Pooled bootstrap", "Observed"),
                  title.s = "Overall survival", title.t = "Time (months)")
print(fig1)
```

![](man/figures/README-example_4-1.png)<!-- -->

## Example: multistate model (Aalen–Johansen)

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
