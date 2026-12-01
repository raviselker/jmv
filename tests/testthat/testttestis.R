testthat::context('ttestIS')

# Behaviours, and the tests that cover them:
#
# Statistics
#   ttestIS: Student's t, df and p
#   ttestIS: Welch's t, df and p
#   ttestIS: Mann-Whitney U and p
#   ttestIS: Bayes factor and its error
#   ttestIS: Bayes factor with another prior width
#   ttestIS: one-sided p when group 1 is expected to be greater
#   ttestIS: one-sided p when group 1 is expected to be smaller
#   ttestIS: mean difference and its standard error
#   ttestIS: confidence interval of the mean difference
#   ttestIS: confidence interval of the mean difference at another width
#   ttestIS: Cohen's d and its confidence interval
#   ttestIS: Cohen's d confidence interval at another width
#   ttestIS: Welch's Cohen's d uses the average of the two variances
#   ttestIS: Hodges-Lehmann median difference and its confidence interval
#   rank-biserial correlation TODO
#   ttestIS: group descriptives
#   ttestIS: Levene's test
#   ttestIS: Shapiro-Wilk test of the residuals
# Output shape
#   ttestIS: one row per dependent variable, in the order given
#   ttestIS: the hypothesis note names the groups in level order
#   ttestIS: syntax lists the dependent variables only in the formula
# Data handling
#   ttestIS: missing values are excluded per dependent variable by default
#   ttestIS: listwise exclusion drops rows missing in any dependent variable
#   ttestIS: the order of the group's levels sets the sign of the difference
#   ttestIS: variable names with spaces
# Rejections and notices
#   ttestIS: rejects a grouping variable with more than two levels
#   ttestIS: rejects data with no complete rows under listwise exclusion
#   ttestIS: footnote when a group has no observations
#   Mann-Whitney footnote when a group has no observations TODO
#   ttestIS: footnote for infinite values
#   ttestIS: footnote when all observations are tied
#   ttestIS: Levene's footnote when a group has no variance
#   ttestIS: Shapiro-Wilk footnote with fewer than three observations
#   Not tested: "Grouping variable must not also be a dependent variable"
#     can't be reached from R (vars must be numeric, group a factor), but
#     may be in jamovi with a nominal integer variable
# Plots
#   ttestIS: draws the descriptives plot
#   ttestIS: draws the Q-Q plot

# Two groups of four, used throughout this file:
#   a: 1, 2, 3, 4    mean 2.5, variance 5/3
#   b: 2, 6, 10, 14  mean 8,   variance 80/3
#   difference in means 2.5 - 8 = -5.5
#   pooled variance (3 * 5/3 + 3 * 80/3) / 6 = 85/6
twoGroups <- data.frame(
    score = c(1, 2, 3, 4, 2, 6, 10, 14),
    group = factor(rep(c("a", "b"), each = 4))
)

testthat::test_that('All options in the ttestIS work (sunny)', {
    suppressWarnings(RNGversion("3.5.0"))
    set.seed(1337)
    df <- data.frame(
        `dep 1` = rnorm(100),
        `dep 2` = rnorm(100),
        `group 1` = sample(letters[1:2], size = 100, replace = TRUE),
        check.names = FALSE
    )

    r <- jmv::ttestIS(
        df,
        vars = c("dep 1", "dep 2"),
        group = "group 1",
        bf = TRUE,
        welchs = TRUE,
        mann = TRUE,
        norm = TRUE,
        eqv = TRUE,
        meanDiff = TRUE,
        ci = TRUE,
        effectSize = TRUE,
        ciES = TRUE,
        desc = TRUE
    )

    # Test main t-test table
    ttestTable <- r$ttest$asDF
    testthat::expect_equal(c('dep 1', 'dep 2'), ttestTable[['var[stud]']])
    testthat::expect_equal(c(-1.207, 0.586), ttestTable[['stat[stud]']], tolerance = 1e-3)
    testthat::expect_equal(c(98, 98), ttestTable[['df[stud]']])
    testthat::expect_equal(c(0.23, 0.559), ttestTable[['p[stud]']], tolerance = 1e-3)
    testthat::expect_equal(c(-0.258, 0.119), ttestTable[['md[stud]']], tolerance = 1e-3)
    testthat::expect_equal(c(0.214, 0.203), ttestTable[['sed[stud]']], tolerance = 1e-3)
    testthat::expect_equal(c(-0.682, -0.284), ttestTable[['cil[stud]']], tolerance = 1e-3)
    testthat::expect_equal(c(0.166, 0.522), ttestTable[['ciu[stud]']], tolerance = 1e-3)
    testthat::expect_equal(c(-0.243, 0.118), ttestTable[['es[stud]']], tolerance = 1e-3)
    testthat::expect_equal(c(-0.638, -0.277), ttestTable[['ciles[stud]']], tolerance = 1e-3)
    testthat::expect_equal(c(0.153, 0.512), ttestTable[['ciues[stud]']], tolerance = 1e-3)
    testthat::expect_equal(c(0.404, 0.247), ttestTable[['stat[bf]']], tolerance = 1e-3)
    testthat::expect_equal(c(0, 0), ttestTable[['err[bf]']], tolerance = 1e-3)
    testthat::expect_equal(c(-1.217, 0.591), ttestTable[['stat[welc]']], tolerance = 1e-3)
    testthat::expect_equal(c(96.62, 96.547), ttestTable[['df[welc]']], tolerance = 1e-3)
    testthat::expect_equal(c(0.226, 0.556), ttestTable[['p[welc]']], tolerance = 1e-3)
    testthat::expect_equal(c(-0.258, 0.119), ttestTable[['md[welc]']], tolerance = 1e-3)
    testthat::expect_equal(c(0.212, 0.201), ttestTable[['sed[welc]']], tolerance = 1e-3)
    testthat::expect_equal(c(-0.678, -0.281), ttestTable[['cil[welc]']], tolerance = 1e-3)
    testthat::expect_equal(c(0.163, 0.519), ttestTable[['ciu[welc]']], tolerance = 1e-3)
    testthat::expect_equal(c(-0.244, 0.118), ttestTable[['es[welc]']], tolerance = 1e-3)
    testthat::expect_equal(c(1022, 1222), ttestTable[['stat[mann]']], tolerance = 1e-3)
    testthat::expect_equal(c(0.136, 0.917), ttestTable[['p[mann]']], tolerance = 1e-3)
    testthat::expect_equal(c(-0.328, 0.019), ttestTable[['md[mann]']], tolerance = 1e-3)
    testthat::expect_equal(c(-0.738, -0.37), ttestTable[['cil[mann]']], tolerance = 1e-3)
    testthat::expect_equal(c(0.115, 0.422), ttestTable[['ciu[mann]']], tolerance = 1e-3)
    testthat::expect_equal(c(0.174, -0.013), ttestTable[['es[mann]']], tolerance = 1e-3)

    # Test normality tests table
    normTable <- r$assum$norm$asDF
    testthat::expect_equal(c('dep 1', 'dep 2'), normTable[['name']])
    testthat::expect_equal(c(0.99, 0.973), normTable[['w']], tolerance = 1e-3)
    testthat::expect_equal(c(0.685, 0.039), normTable[['p']], tolerance = 1e-3)

    # Test Levene's tests table
    eqvTable <- r$assum$eqv$asDF
    testthat::expect_equal(c('dep 1', 'dep 2'), eqvTable[['name']])
    testthat::expect_equal(c(0.001, 0.004), eqvTable[['f']], tolerance = 1e-3)
    testthat::expect_equal(c(1, 1), eqvTable[['df']])
    testthat::expect_equal(c(98, 98), eqvTable[['df2']])
    testthat::expect_equal(c(0.97, 0.951), eqvTable[['p']], tolerance = 1e-3)

    # Test descriptives table
    descTable <- r$desc$asDF
    testthat::expect_equal(c('dep 1', 'dep 2'), descTable[['dep']])
    testthat::expect_equal(c('a', 'a'), descTable[['group[1]']])
    testthat::expect_equal(c(55, 55), descTable[['num[1]']])
    testthat::expect_equal(c(0.121, 0.095), descTable[['mean[1]']], tolerance = 1e-3)
    testthat::expect_equal(c(0.051, -0.134), descTable[['med[1]']], tolerance = 1e-3)
    testthat::expect_equal(c(1.102, 1.045), descTable[['sd[1]']], tolerance = 1e-3)
    testthat::expect_equal(c(0.149, 0.141), descTable[['se[1]']], tolerance = 1e-3)
    testthat::expect_equal(c('b', 'b'), descTable[['group[2]']])
    testthat::expect_equal(c(45, 45), descTable[['num[2]']])
    testthat::expect_equal(c(0.379, -0.024), descTable[['mean[2]']], tolerance = 1e-3)
    testthat::expect_equal(c(0.45, -0.054), descTable[['med[2]']], tolerance = 1e-3)
    testthat::expect_equal(c(1.013, 0.965), descTable[['sd[2]']], tolerance = 1e-3)
    testthat::expect_equal(c(0.151, 0.144), descTable[['se[2]']], tolerance = 1e-3)
})

# Statistics

testthat::test_that("ttestIS: Student's t, df and p", {
    # GIVEN two groups of four
    # WHEN Student's t-test is run (the default)
    r <- jmv::ttestIS(twoGroups, vars = "score", group = "group")

    # THEN t is the difference in means over its standard error
    #   se = sqrt(85/6 * (1/4 + 1/4)) = sqrt(85/12)
    #   t  = -5.5 / sqrt(85/12) = -2.066540
    testthat::expect_equal(cellValue(r$ttest, "score", "stat[stud]"), -2.066540, tolerance = 1e-6)

    # AND df is n1 + n2 - 2 = 6
    testthat::expect_equal(cellValue(r$ttest, "score", "df[stud]"), 6)

    # AND p is two-sided
    #   Reference: 2 * pt(-2.0665402, 6) in R 4.6.0
    testthat::expect_equal(cellValue(r$ttest, "score", "p[stud]"), 0.08429003, tolerance = 1e-6)
})

testthat::test_that("ttestIS: Welch's t, df and p", {
    # GIVEN two groups with unequal variances
    # WHEN Welch's t-test is run
    r <- jmv::ttestIS(twoGroups, vars = "score", group = "group", students = FALSE, welchs = TRUE)

    # THEN t is the difference in means over its standard error
    #   se = sqrt(5/3 / 4 + 80/3 / 4) = sqrt(85/12)
    #   t  = -5.5 / sqrt(85/12) = -2.066540
    testthat::expect_equal(cellValue(r$ttest, "score", "stat[welc]"), -2.066540, tolerance = 1e-6)

    # AND df follows Welch-Satterthwaite
    #   df = (85/12)^2 / ((5/12)^2 / 3 + (80/12)^2 / 3) = 3.373541
    testthat::expect_equal(cellValue(r$ttest, "score", "df[welc]"), 3.373541, tolerance = 1e-6)

    # AND p is two-sided
    #   Reference: 2 * pt(-2.0665402, 3.3735409) in R 4.6.0
    testthat::expect_equal(cellValue(r$ttest, "score", "p[welc]"), 0.1205399, tolerance = 1e-6)
})

testthat::test_that("ttestIS: Mann-Whitney U and p", {
    # GIVEN two groups of four
    # WHEN the Mann-Whitney U test is run
    r <- jmv::ttestIS(twoGroups, vars = "score", group = "group", students = FALSE, mann = TRUE)

    # THEN U is the smaller of the two Us
    #   pairs where a > b: none; ties: a's 2 with b's 2, counting 1/2
    #   U for a = 0.5 + ... = 2.5 (2 and 3 and 4 each beat b's 2: 0 + 0.5 + 1 + 1)
    #   U for b = 4 * 4 - 2.5 = 13.5
    testthat::expect_equal(cellValue(r$ttest, "score", "stat[mann]"), 2.5)

    # AND p is two-sided
    #   Reference: wilcox.test(c(1, 2, 3, 4), c(2, 6, 10, 14)) in R 4.6.0
    testthat::expect_equal(cellValue(r$ttest, "score", "p[mann]"), 0.1428571, tolerance = 1e-6)
})

testthat::test_that("ttestIS: Bayes factor and its error", {
    # GIVEN two groups of four
    # WHEN the Bayes factor is requested, with the default prior width 0.707
    r <- jmv::ttestIS(twoGroups, vars = "score", group = "group", students = FALSE, bf = TRUE)

    # THEN BF10 and its error match BayesFactor
    #   Reference: ttestBF(x = c(1, 2, 3, 4), y = c(2, 6, 10, 14), rscale = 0.707)
    #   in BayesFactor 0.9.12.4.8
    testthat::expect_equal(cellValue(r$ttest, "score", "stat[bf]"), 1.423835, tolerance = 1e-6)
    testthat::expect_equal(cellValue(r$ttest, "score", "err[bf]"), 5.939603e-05, tolerance = 1e-6)
})

testthat::test_that("ttestIS: Bayes factor with another prior width", {
    # GIVEN two groups of four
    # WHEN the Bayes factor is requested with prior width 1
    r <- jmv::ttestIS(twoGroups, vars = "score", group = "group", students = FALSE, bf = TRUE, bfPrior = 1)

    # THEN BF10 and its error match BayesFactor
    #   Reference: ttestBF(x = c(1, 2, 3, 4), y = c(2, 6, 10, 14), rscale = 1)
    #   in BayesFactor 0.9.12.4.8
    testthat::expect_equal(cellValue(r$ttest, "score", "stat[bf]"), 1.412042, tolerance = 1e-6)
    testthat::expect_equal(cellValue(r$ttest, "score", "err[bf]"), 0.0001548034, tolerance = 1e-6)
})

testthat::test_that("ttestIS: one-sided p when group 1 is expected to be greater", {
    # GIVEN two groups of four, where a is smaller
    # WHEN the hypothesis is that a is greater than b
    r <- jmv::ttestIS(twoGroups, vars = "score", group = "group", hypothesis = "oneGreater")

    # THEN p is the upper tail of t = -2.066540 on 6 df
    #   Reference: pt(-2.0665402, 6, lower.tail = FALSE) in R 4.6.0
    testthat::expect_equal(cellValue(r$ttest, "score", "p[stud]"), 0.9578550, tolerance = 1e-6)
})

testthat::test_that("ttestIS: one-sided p when group 1 is expected to be smaller", {
    # GIVEN two groups of four, where a is smaller
    # WHEN the hypothesis is that a is smaller than b
    r <- jmv::ttestIS(twoGroups, vars = "score", group = "group", hypothesis = "twoGreater")

    # THEN p is the lower tail of t = -2.066540 on 6 df, half the two-sided p
    #   Reference: pt(-2.0665402, 6) in R 4.6.0
    testthat::expect_equal(cellValue(r$ttest, "score", "p[stud]"), 0.04214502, tolerance = 1e-6)
})

testthat::test_that("ttestIS: mean difference and its standard error", {
    # GIVEN two groups of four
    # WHEN the mean difference is requested
    r <- jmv::ttestIS(twoGroups, vars = "score", group = "group", meanDiff = TRUE)

    # THEN it is mean a - mean b = 2.5 - 8 = -5.5
    testthat::expect_equal(cellValue(r$ttest, "score", "md[stud]"), -5.5)

    # AND its standard error is sqrt(85/6 * (1/4 + 1/4)) = sqrt(85/12) = 2.661453
    testthat::expect_equal(cellValue(r$ttest, "score", "sed[stud]"), 2.661453, tolerance = 1e-6)
})

testthat::test_that("ttestIS: confidence interval of the mean difference", {
    # GIVEN two groups of four
    # WHEN the 95% confidence interval of the mean difference is requested
    r <- jmv::ttestIS(twoGroups, vars = "score", group = "group", meanDiff = TRUE, ci = TRUE)

    # THEN it is -5.5 +/- qt(0.975, 6) * sqrt(85/12)
    #   Reference: t.test(c(1, 2, 3, 4), c(2, 6, 10, 14), var.equal = TRUE) in R 4.6.0
    testthat::expect_equal(cellValue(r$ttest, "score", "cil[stud]"), -12.01234, tolerance = 1e-6)
    testthat::expect_equal(cellValue(r$ttest, "score", "ciu[stud]"), 1.012341, tolerance = 1e-6)
})

testthat::test_that("ttestIS: confidence interval of the mean difference at another width", {
    # GIVEN two groups of four
    # WHEN the 90% confidence interval of the mean difference is requested
    r <- jmv::ttestIS(twoGroups, vars = "score", group = "group", meanDiff = TRUE, ci = TRUE, ciWidth = 90)

    # THEN it is -5.5 +/- qt(0.95, 6) * sqrt(85/12)
    #   Reference: t.test(c(1, 2, 3, 4), c(2, 6, 10, 14), var.equal = TRUE,
    #   conf.level = 0.9) in R 4.6.0
    testthat::expect_equal(cellValue(r$ttest, "score", "cil[stud]"), -10.67168, tolerance = 1e-6)
    testthat::expect_equal(cellValue(r$ttest, "score", "ciu[stud]"), -0.3283166, tolerance = 1e-6)
})

testthat::test_that("ttestIS: Cohen's d and its confidence interval", {
    # GIVEN two groups of four
    # WHEN Cohen's d and its 95% confidence interval are requested
    r <- jmv::ttestIS(twoGroups, vars = "score", group = "group", effectSize = TRUE, ciES = TRUE)

    # THEN d is the difference in means over the pooled standard deviation
    #   d = -5.5 / sqrt(85/6) = -1.461265
    testthat::expect_equal(cellValue(r$ttest, "score", "es[stud]"), -1.461265, tolerance = 1e-6)

    # AND its confidence interval matches SPSS (to 1e-5: SPSS finds the
    # limits to about 1e-7)
    #   Reference: T-TEST GROUPS=group('a' 'b') /VARIABLES=score /ES DISPLAY(TRUE)
    #   STANDARDIZER(SD) /CRITERIA=CI(.95) in SPSS 31
    testthat::expect_equal(cellValue(r$ttest, "score", "ciles[stud]"), -3.021925, tolerance = 1e-5)
    testthat::expect_equal(cellValue(r$ttest, "score", "ciues[stud]"), 0.1864454, tolerance = 1e-5)
})

testthat::test_that("ttestIS: Cohen's d confidence interval at another width", {
    # GIVEN two groups of four
    # WHEN Cohen's d and its 90% confidence interval are requested
    r <- jmv::ttestIS(twoGroups, vars = "score", group = "group", effectSize = TRUE, ciES = TRUE, ciWidthES = 90)

    # THEN the confidence interval matches SPSS (to 1e-5: SPSS finds the
    # limits to about 1e-7)
    #   Reference: T-TEST GROUPS=group('a' 'b') /VARIABLES=score /ES DISPLAY(TRUE)
    #   STANDARDIZER(SD) /CRITERIA=CI(.90) in SPSS 31
    testthat::expect_equal(cellValue(r$ttest, "score", "ciles[stud]"), -2.757768, tolerance = 1e-5)
    testthat::expect_equal(cellValue(r$ttest, "score", "ciues[stud]"), -0.06514698, tolerance = 1e-5)
})

testthat::test_that("ttestIS: Welch's Cohen's d uses the average of the two variances", {
    # GIVEN groups of three and four
    #   a: 1, 2, 3        mean 2, variance 1
    #   b: 2, 6, 10, 14   mean 8, variance 80/3
    data <- data.frame(
        score = c(1, 2, 3, 2, 6, 10, 14),
        group = factor(c("a", "a", "a", "b", "b", "b", "b"))
    )

    # WHEN Cohen's d is requested for Welch's t-test
    r <- jmv::ttestIS(data, vars = "score", group = "group", students = FALSE, welchs = TRUE, effectSize = TRUE)

    # THEN d divides by the root of the average variance, not the pooled one
    #   d = (2 - 8) / sqrt((1 + 80/3) / 2) = -1.613199
    testthat::expect_equal(cellValue(r$ttest, "score", "es[welc]"), -1.613199, tolerance = 1e-6)
})

testthat::test_that("ttestIS: Hodges-Lehmann median difference and its confidence interval", {
    # GIVEN two groups of four
    # WHEN the Mann-Whitney U test is run with the median difference and its CI
    r <- jmv::ttestIS(twoGroups, vars = "score", group = "group", students = FALSE, mann = TRUE, meanDiff = TRUE, ci = TRUE)

    # THEN the difference is the median of all 16 differences a - b
    #   Reference: wilcox.test(c(1, 2, 3, 4), c(2, 6, 10, 14), conf.int = TRUE) in R 4.6.0
    testthat::expect_equal(cellValue(r$ttest, "score", "md[mann]"), -5.5, tolerance = 1e-6)

    # AND its confidence interval matches R
    testthat::expect_equal(cellValue(r$ttest, "score", "cil[mann]"), -13, tolerance = 1e-6)
    testthat::expect_equal(cellValue(r$ttest, "score", "ciu[mann]"), 2, tolerance = 1e-6)
})

testthat::test_that("ttestIS: group descriptives", {
    # GIVEN two groups of four
    # WHEN the descriptives are requested
    r <- jmv::ttestIS(twoGroups, vars = "score", group = "group", desc = TRUE)

    # THEN each group's N, mean and median are shown
    testthat::expect_equal(cellValue(r$desc, "score", "group[1]"), "a")
    testthat::expect_equal(cellValue(r$desc, "score", "num[1]"), 4)
    testthat::expect_equal(cellValue(r$desc, "score", "mean[1]"), 2.5)
    testthat::expect_equal(cellValue(r$desc, "score", "med[1]"), 2.5)
    testthat::expect_equal(cellValue(r$desc, "score", "group[2]"), "b")
    testthat::expect_equal(cellValue(r$desc, "score", "num[2]"), 4)
    testthat::expect_equal(cellValue(r$desc, "score", "mean[2]"), 8)
    testthat::expect_equal(cellValue(r$desc, "score", "med[2]"), 8)

    # AND the SD is the root of the variance, and the SE is SD / sqrt(4)
    #   a: sqrt(5/3) = 1.290994, 1.290994 / 2 = 0.6454972
    #   b: sqrt(80/3) = 5.163978, 5.163978 / 2 = 2.581989
    testthat::expect_equal(cellValue(r$desc, "score", "sd[1]"), 1.290994, tolerance = 1e-6)
    testthat::expect_equal(cellValue(r$desc, "score", "se[1]"), 0.6454972, tolerance = 1e-6)
    testthat::expect_equal(cellValue(r$desc, "score", "sd[2]"), 5.163978, tolerance = 1e-6)
    testthat::expect_equal(cellValue(r$desc, "score", "se[2]"), 2.581989, tolerance = 1e-6)
})

testthat::test_that("ttestIS: Levene's test", {
    # GIVEN two groups of four
    # WHEN Levene's test is requested
    r <- jmv::ttestIS(twoGroups, vars = "score", group = "group", eqv = TRUE)

    # THEN F is the ANOVA F of the absolute deviations from each group's mean
    #   a: 1.5, 0.5, 0.5, 1.5 (mean 1); b: 6, 2, 2, 6 (mean 4); overall mean 2.5
    #   between SS = 4 * 1.5^2 + 4 * 1.5^2 = 18 on 1 df
    #   within SS = 4 * 0.5^2 + 4 * 2^2 = 17 on 6 df
    #   F = 18 / (17/6) = 6.352941
    testthat::expect_equal(cellValue(r$assum$eqv, "score", "f"), 6.352941, tolerance = 1e-6)
    testthat::expect_equal(cellValue(r$assum$eqv, "score", "df"), 1)
    testthat::expect_equal(cellValue(r$assum$eqv, "score", "df2"), 6)

    # AND p is the upper tail of F on 1 and 6 df
    #   Reference: pf(18 / (17/6), 1, 6, lower.tail = FALSE) in R 4.6.0
    testthat::expect_equal(cellValue(r$assum$eqv, "score", "p"), 0.04525627, tolerance = 1e-6)
})

testthat::test_that("ttestIS: Shapiro-Wilk test of the residuals", {
    # GIVEN two groups of four
    # WHEN the normality test is requested
    r <- jmv::ttestIS(twoGroups, vars = "score", group = "group", norm = TRUE)

    # THEN it tests the residuals from each group's mean
    #   a: -1.5, -0.5, 0.5, 1.5; b: -6, -2, 2, 6
    #   Reference: shapiro.test(c(-1.5, -0.5, 0.5, 1.5, -6, -2, 2, 6)) in R 4.6.0
    testthat::expect_equal(cellValue(r$assum$norm, "score", "w"), 0.9758965, tolerance = 1e-6)
    testthat::expect_equal(cellValue(r$assum$norm, "score", "p"), 0.9398352, tolerance = 1e-6)
})

# Output shape

testthat::test_that("ttestIS: one row per dependent variable, in the order given", {
    # GIVEN two dependent variables
    data <- data.frame(twoGroups, other = c(4, 3, 2, 1, 14, 10, 6, 2))

    # WHEN both are tested, other first
    r <- jmv::ttestIS(data, vars = c("other", "score"), group = "group")

    # THEN the table has a row for each, in that order
    testthat::expect_equal(r$ttest$asDF[["var[stud]"]], c("other", "score"))
})

testthat::test_that("ttestIS: the hypothesis note names the groups in level order", {
    # GIVEN two groups of four
    # WHEN the hypothesis is that group 1 is greater
    r <- jmv::ttestIS(twoGroups, vars = "score", group = "group", hypothesis = "oneGreater")

    # THEN the note says a > b
    testthat::expect_equal(r$ttest$notes$hyp$note, "Hₐ μ <sub>a</sub> > μ <sub>b</sub>")
})

testthat::test_that("ttestIS: syntax lists the dependent variables only in the formula", {
    # GIVEN two dependent variables and a grouping variable
    data <- data.frame(twoGroups, other = c(4, 3, 2, 1, 14, 10, 6, 2))
    # (the analysis object, as jamovi creates it: the R function doesn't
    # return it, and only it gives the syntax)
    options <- jmv:::ttestISOptions$new(vars = c("score", "other"), group = "group")
    analysis <- jmv:::ttestISClass$new(options = options, data = data)

    # WHEN generating the R syntax
    syntax <- analysis$asSource()

    # THEN the variables appear in the formula
    testthat::expect_match(syntax, "formula = score + other ~ group", fixed = TRUE)

    # BUT not again as vars
    testthat::expect_false(grepl("vars = ", syntax, fixed = TRUE))
})

# Data handling

testthat::test_that("ttestIS: missing values are excluded per dependent variable by default", {
    # GIVEN two dependent variables, where other is missing for b's 14
    data <- data.frame(twoGroups, other = c(4, 3, 2, 1, 14, 10, 6, NA))

    # WHEN both are tested
    r <- jmv::ttestIS(data, vars = c("score", "other"), group = "group")

    # THEN score still uses all 8 rows: df = 8 - 2
    testthat::expect_equal(cellValue(r$ttest, "score", "df[stud]"), 6)
})

testthat::test_that("ttestIS: listwise exclusion drops rows missing in any dependent variable", {
    # GIVEN two dependent variables, where other is missing for b's 14
    data <- data.frame(twoGroups, other = c(4, 3, 2, 1, 14, 10, 6, NA))

    # WHEN both are tested with listwise exclusion
    r <- jmv::ttestIS(data, vars = c("score", "other"), group = "group", miss = "listwise")

    # THEN score loses that row too: df = 7 - 2 = 5
    testthat::expect_equal(cellValue(r$ttest, "score", "df[stud]"), 5)

    # AND t uses b = 2, 6, 10 (mean 6, variance 16)
    #   pooled variance (3 * 5/3 + 2 * 16) / 5 = 7.4
    #   t = (2.5 - 6) / sqrt(7.4 * (1/4 + 1/3)) = -1.684588
    testthat::expect_equal(cellValue(r$ttest, "score", "stat[stud]"), -1.684588, tolerance = 1e-6)
})

testthat::test_that("ttestIS: the order of the group's levels sets the sign of the difference", {
    # GIVEN two groups of four, with b as the first level
    data <- twoGroups
    data$group <- factor(data$group, levels = c("b", "a"))

    # WHEN the t-test is run
    r <- jmv::ttestIS(data, vars = "score", group = "group", meanDiff = TRUE)

    # THEN the difference is b - a = 8 - 2.5 = 5.5, and t is positive
    testthat::expect_equal(cellValue(r$ttest, "score", "md[stud]"), 5.5)
    testthat::expect_equal(cellValue(r$ttest, "score", "stat[stud]"), 2.066540, tolerance = 1e-6)
})

testthat::test_that("ttestIS: variable names with spaces", {
    # GIVEN two groups of four, in variables with spaces in their names
    data <- data.frame(
        `my score` = twoGroups$score,
        `my group` = twoGroups$group,
        check.names = FALSE
    )

    # WHEN the t-test is run
    r <- jmv::ttestIS(data, vars = "my score", group = "my group")

    # THEN the result is the same as with plain names
    testthat::expect_equal(cellValue(r$ttest, "my score", "stat[stud]"), -2.066540, tolerance = 1e-6)
})

# Rejections and notices

testthat::test_that("ttestIS: rejects a grouping variable with more than two levels", {
    # GIVEN a grouping variable with three levels
    data <- data.frame(score = c(1, 7, 4), group = factor(c("a", "b", "c")))

    # WHEN the t-test is run
    # THEN it is rejected
    testthat::expect_error(
        jmv::ttestIS(data, vars = "score", group = "group"),
        "Grouping variable 'group' must have exactly 2 levels",
        fixed = TRUE
    )
})

testthat::test_that("ttestIS: rejects data with no complete rows under listwise exclusion", {
    # GIVEN two dependent variables that are never both present
    data <- data.frame(
        score = c(1, NA, 3, NA),
        other = c(NA, 2, NA, 4),
        group = factor(c("a", "a", "b", "b"))
    )

    # WHEN both are tested with listwise exclusion
    # THEN it is rejected
    testthat::expect_error(
        jmv::ttestIS(data, vars = c("score", "other"), group = "group", miss = "listwise"),
        "Grouping variable 'group' has fewer than 2 levels after missing values are excluded",
        fixed = TRUE
    )
})

testthat::test_that("ttestIS: footnote when a group has no observations", {
    # GIVEN a group whose values are all missing
    data <- data.frame(score = c(1, 2, 3, NA, NA), group = factor(c("a", "a", "a", "b", "b")))

    # WHEN the t-test is run
    r <- jmv::ttestIS(data, vars = "score", group = "group")

    # THEN t is NaN, with a footnote
    cell <- r$ttest$getCell(rowKey = "score", "stat[stud]")
    testthat::expect_true(is.nan(cell$value))
    testthat::expect_equal(unlist(cell$footnotes), "One or both groups do not contain enough observations")
})

testthat::test_that("ttestIS: footnote for infinite values", {
    # GIVEN a dependent variable with an infinite value
    data <- data.frame(score = c(1, 2, 3, Inf, 2, 6, 10, 14), group = twoGroups$group)

    # WHEN the t-test is run
    r <- jmv::ttestIS(data, vars = "score", group = "group")

    # THEN t is NaN, with a footnote
    cell <- r$ttest$getCell(rowKey = "score", "stat[stud]")
    testthat::expect_true(is.nan(cell$value))
    testthat::expect_equal(unlist(cell$footnotes), "Variable contains infinite values")
})

testthat::test_that("ttestIS: footnote when all observations are tied", {
    # GIVEN a dependent variable with the same value in every row
    data <- data.frame(score = rep(3, 8), group = twoGroups$group)

    # WHEN the t-test is run
    r <- jmv::ttestIS(data, vars = "score", group = "group")

    # THEN t is NaN, with a footnote
    cell <- r$ttest$getCell(rowKey = "score", "stat[stud]")
    testthat::expect_true(is.nan(cell$value))
    testthat::expect_equal(unlist(cell$footnotes), "All observations are tied")
})

testthat::test_that("ttestIS: Levene's footnote when a group has no variance", {
    # GIVEN groups that are each constant
    data <- data.frame(score = c(3, 3, 3, 3, 5, 5, 5, 5), group = twoGroups$group)

    # WHEN Levene's test is requested
    r <- jmv::ttestIS(data, vars = "score", group = "group", eqv = TRUE)

    # THEN F is NaN, with a footnote
    cell <- r$assum$eqv$getCell(rowKey = "score", "f")
    testthat::expect_true(is.nan(cell$value))
    testthat::expect_equal(unlist(cell$footnotes), "F-statistic could not be calculated")
})

testthat::test_that("ttestIS: Shapiro-Wilk footnote with fewer than three observations", {
    # GIVEN one observation per group
    data <- data.frame(score = c(1, 2), group = factor(c("a", "b")))

    # WHEN the normality test is requested
    r <- jmv::ttestIS(data, vars = "score", group = "group", norm = TRUE)

    # THEN W is NaN, with a footnote
    cell <- r$assum$norm$getCell(rowKey = "score", "w")
    testthat::expect_true(is.nan(cell$value))
    testthat::expect_equal(unlist(cell$footnotes), "Too few samples to compute statistic (N < 3)")
})

# Plots

testthat::test_that("ttestIS: draws the descriptives plot", {
    # GIVEN two groups of four
    # WHEN the descriptives plot is requested
    r <- jmv::ttestIS(twoGroups, vars = "score", group = "group", plots = TRUE)

    # THEN it renders
    expectRenders(r$plots[[1]]$desc)
})

testthat::test_that("ttestIS: draws the Q-Q plot", {
    # GIVEN two groups of four
    # WHEN the Q-Q plot is requested
    r <- jmv::ttestIS(twoGroups, vars = "score", group = "group", qq = TRUE)

    # THEN it renders
    expectRenders(r$plots[[1]]$qq)
})
