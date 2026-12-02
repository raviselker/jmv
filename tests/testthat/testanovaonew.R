data('ToothGrowth', package='datasets')

# Three groups of unequal size, used throughout this file:
#   score  a: 2, 4, 6            b: 5, 6, 8, 9          c: 7, 9, 10, 11, 13
#   y2     a: 1.5, 2.5, missing  b: 3.0, 4.5, 4.0, 6.5  c: 5.0, 9.5, 3.5, 8.0, 12.0
owData <- data.frame(
    score = c(2, 4, 6, 5, 6, 8, 9, 7, 9, 10, 11, 13),
    y2 = c(1.5, 2.5, NA, 3.0, 4.5, 4.0, 6.5, 5.0, 9.5, 3.5, 8.0, 12.0),
    g = factor(rep(c("a", "b", "c"), c(3, 4, 5)))
)

# Statistics

testthat::test_that('All options in the anovaOneW work (sunny)', {
    dat <- ToothGrowth
    dat$dose <- factor(dat$dose)

    r <- jmv::anovaOneW(
        dat,
        deps = "len",
        group = "dose",
        fishers = TRUE,
        desc = TRUE,
        norm = TRUE,
        eqv = TRUE,
        phMethod = "gamesHowell",
        phTest = TRUE
    )

    # Test anova table
    main <-r$anova$asDF
    testthat::expect_equal(67.416, main$`F[fisher]`, tolerance = 1e-5)
    testthat::expect_equal(68.401, main$`F[welch]`, tolerance = 1e-5)
    testthat::expect_equal(2, main$`df1[fisher]`)
    testthat::expect_equal(2, main$`df1[welch]`)
    testthat::expect_equal(57, main$`df2[fisher]`)
    testthat::expect_equal(37.743, main$`df2[welch]`, tolerance = 1e-5)
    testthat::expect_equal(9.5333e-16, main$`p[fisher]`, tolerance = 1e-5)
    testthat::expect_equal(2.8124e-13, main$`p[welch]`, tolerance = 1e-5)

    # Test descriptives table
    desc <- r$desc$asDF
    ns <- as.numeric(tapply(dat$len, dat$dose, length))
    means <- as.numeric(tapply(dat$len, dat$dose, mean))
    sds <- as.numeric(tapply(dat$len, dat$dose, sd))
    ses <- sds / sqrt(ns)

    testthat::expect_equal(ns, desc$num, tolerance = 1e-5)
    testthat::expect_equal(means, desc$mean, tolerance = 1e-5)
    testthat::expect_equal(sds, desc$sd, tolerance = 1e-5)
    testthat::expect_equal(ses, desc$se, tolerance = 1e-5)

    # Test normality table
    norm <- r$assump$norm$asDF
    testthat::expect_equal(0.967, norm$w, tolerance = 1e-3)
    testthat::expect_equal(0.108, norm$p, tolerance = 1e-3)

    # Test levene's table
    levene <- r$assump$eqv$asDF
    testthat::expect_equal(0.73276, levene$F, tolerance = 1e-5)
    testthat::expect_equal(2, levene$df1, tolerance = 1e-5)
    testthat::expect_equal(57, levene$df2, tolerance = 1e-5)
    testthat::expect_equal(0.48505, levene$p, tolerance = 1e-5)

    # Test post-hoc table
    postHoc <- r$postHoc[[1]]
    testthat::expect_equal(-9.13, postHoc$getCell(rowKey="0.5", "1[md]")$value, tolerance = 1e-5)
    testthat::expect_equal(-6.4766, postHoc$getCell(rowKey="0.5", "1[t]")$value, tolerance = 1e-5)
    testthat::expect_equal(37.9864, postHoc$getCell(rowKey="0.5", "1[df]")$value, tolerance = 1e-5)
    testthat::expect_equal(3.76225e-07, postHoc$getCell(rowKey="0.5", "1[p]")$value, tolerance = 1e-10)

    testthat::expect_equal(-15.495, postHoc$getCell(rowKey="0.5", "2[md]")$value, tolerance = 1e-5)
    testthat::expect_equal(-11.799, postHoc$getCell(rowKey="0.5", "2[t]")$value, tolerance = 1e-5)
    testthat::expect_equal(36.8826, postHoc$getCell(rowKey="0.5", "2[df]")$value, tolerance = 1e-5)
    testthat::expect_equal(0, postHoc$getCell(rowKey="0.5", "2[p]")$value, tolerance = 1e-10)

    testthat::expect_equal(-6.365, postHoc$getCell(rowKey="1", "2[md]")$value, tolerance = 1e-5)
    testthat::expect_equal(-4.9005, postHoc$getCell(rowKey="1", "2[t]")$value, tolerance = 1e-5)
    testthat::expect_equal(37.101, postHoc$getCell(rowKey="1", "2[df]")$value, tolerance = 1e-5)
    testthat::expect_equal(5.5686e-05, postHoc$getCell(rowKey="1", "2[p]")$value, tolerance = 1e-9)
})

testthat::test_that("anovaOneW: Fisher's and Welch's F", {
    # GIVEN score in three groups with unequal variances
    # WHEN both tests are requested
    r <- jmv::anovaOneW(owData, deps = "score", group = "g", fishers = TRUE)
    table <- r$anova

    # THEN Fisher's pools the variances and Welch's doesn't
    #   Reference: ONEWAY /STATISTICS WELCH in SPSS 31
    testthat::expect_equal(cellValue(table, "score", "F[fisher]"), 8.1710526, tolerance = 1e-6)
    testthat::expect_equal(cellValue(table, "score", "df2[fisher]"), 9)
    testthat::expect_equal(cellValue(table, "score", "p[fisher]"), 0.0094798, tolerance = 1e-5)
    testthat::expect_equal(cellValue(table, "score", "F[welch]"), 6.9081614, tolerance = 1e-6)
    testthat::expect_equal(cellValue(table, "score", "df1[welch]"), 2)
    testthat::expect_equal(cellValue(table, "score", "df2[welch]"), 5.2845012, tolerance = 1e-6)
    testthat::expect_equal(cellValue(table, "score", "p[welch]"), 0.0335349, tolerance = 1e-5)
})

testthat::test_that("anovaOneW: group descriptives", {
    # GIVEN score in three groups
    # WHEN the descriptives are requested
    r <- jmv::anovaOneW(owData, deps = "score", group = "g", desc = TRUE)
    table <- r$desc$asDF

    # THEN each group has its N, mean, SD and SE
    testthat::expect_equal(table$num, c(3, 4, 5))
    testthat::expect_equal(table$mean, c(4, 7, 10))
    testthat::expect_equal(table$sd, sqrt(c(8 / 2, 10 / 3, 20 / 4)))
    testthat::expect_equal(table$se, sqrt(c(8 / 2, 10 / 3, 20 / 4) / c(3, 4, 5)))
})

testthat::test_that("anovaOneW: Levene's test", {
    # GIVEN score in three groups
    # WHEN Levene's test is requested
    r <- jmv::anovaOneW(owData, deps = "score", group = "g", eqv = TRUE)
    table <- r$assump$eqv

    # THEN it is based on the means
    #   Reference: ONEWAY /STATISTICS HOMOGENEITY (based on mean) in SPSS 31
    testthat::expect_equal(cellValue(table, "score", "F"), 0.05521472, tolerance = 1e-6)
    testthat::expect_equal(cellValue(table, "score", "df2"), 9)
    testthat::expect_equal(cellValue(table, "score", "p"), 0.9465999, tolerance = 1e-6)
})

testthat::test_that("anovaOneW: Tukey post hoc tests", {
    # GIVEN score in three groups
    # WHEN Tukey's post hoc tests are requested
    r <- jmv::anovaOneW(owData, deps = "score", group = "g", phMethod = "tukey", phTest = TRUE)
    table <- r$postHoc[[1]]

    # THEN each pair has its difference, t on the pooled SE (Tukey-Kramer)
    # and p
    #   Reference: ONEWAY /POSTHOC=TUKEY in SPSS 31
    testthat::expect_equal(cellValue(table, "a", "b[md]"), -3)
    testthat::expect_equal(cellValue(table, "a", "b[t]"), -3 / 1.5693830, tolerance = 1e-6)
    testthat::expect_equal(cellValue(table, "a", "b[df]"), 9)
    testthat::expect_equal(cellValue(table, "a", "b[p]"), 0.19086425, tolerance = 1e-6)
    testthat::expect_equal(cellValue(table, "a", "c[p]"), 0.00788087, tolerance = 1e-5)
    testthat::expect_equal(cellValue(table, "b", "c[p]"), 0.12909006, tolerance = 1e-6)
})

testthat::test_that("anovaOneW: Games-Howell post hoc tests", {
    # GIVEN score in three groups
    # WHEN Games-Howell post hoc tests are requested
    r <- jmv::anovaOneW(owData, deps = "score", group = "g", phMethod = "gamesHowell", phTest = TRUE)
    table <- r$postHoc[[1]]

    # THEN each pair has t on its own SE, Welch's df and p
    #   a vs c: SE sqrt(4 / 3 + 5 / 5), df (7/3)^2 / ((4/3)^2 / 2 + 1 / 4)
    #   Reference: ONEWAY /POSTHOC=GH in SPSS 31
    testthat::expect_equal(cellValue(table, "a", "c[t]"), -6 / 1.5275252, tolerance = 1e-6)
    testthat::expect_equal(cellValue(table, "a", "c[df]"), (7 / 3)^2 / ((4 / 3)^2 / 2 + 1 / 4), tolerance = 1e-6)
    testthat::expect_equal(cellValue(table, "a", "b[p]"), 0.21416053, tolerance = 1e-6)
    testthat::expect_equal(cellValue(table, "a", "c[p]"), 0.02709468, tolerance = 1e-5)
    testthat::expect_equal(cellValue(table, "b", "c[p]"), 0.13632380, tolerance = 1e-6)
})

testthat::test_that("anovaOneW: significant post hoc differences are flagged", {
    # GIVEN score in three groups, where only a and c differ (p = .0079)
    # WHEN flags are requested
    r <- jmv::anovaOneW(owData, deps = "score", group = "g", phMethod = "tukey", phFlag = TRUE)

    # THEN a - c has two stars and a - b none
    testthat::expect_equal(r$postHoc[[1]]$getCell(rowKey = "a", "c[md]")$symbols, "**")
    testthat::expect_length(r$postHoc[[1]]$getCell(rowKey = "a", "b[md]")$symbols, 0)
})

# Data handling

testthat::test_that("anovaOneW: missing values are excluded per dependent variable", {
    # GIVEN score, complete, and y2, missing in one case of a
    # WHEN both are analysed analysis by analysis
    r <- jmv::anovaOneW(owData, deps = c("score", "y2"), group = "g", fishers = TRUE, phMethod = "gamesHowell", phTest = TRUE)

    # THEN score uses all 12 cases and y2 its 11
    #   Reference: ONEWAY /MISSING ANALYSIS in SPSS 31
    testthat::expect_equal(cellValue(r$anova, "score", "F[fisher]"), 8.1710526, tolerance = 1e-6)
    testthat::expect_equal(cellValue(r$anova, "y2", "F[fisher]"), 3.7636702, tolerance = 1e-6)
    testthat::expect_equal(cellValue(r$anova, "y2", "F[welch]"), 7.5884175, tolerance = 1e-6)
    testthat::expect_equal(cellValue(r$postHoc[[2]], "a", "c[p]"), 0.04300833, tolerance = 1e-5)
})

testthat::test_that("anovaOneW: missing values excluded listwise", {
    # GIVEN score, complete, and y2, missing in one case of a
    # WHEN both are analysed listwise
    r <- jmv::anovaOneW(owData, deps = c("score", "y2"), group = "g", fishers = TRUE, miss = "listwise")

    # THEN score also leaves out that case
    #   Reference: ONEWAY /MISSING LISTWISE in SPSS 31
    testthat::expect_equal(cellValue(r$anova, "score", "F[fisher]"), 9.0681818, tolerance = 1e-6)
    testthat::expect_equal(cellValue(r$anova, "score", "df2[fisher]"), 8)
    testthat::expect_equal(cellValue(r$anova, "y2", "F[fisher]"), 3.7636702, tolerance = 1e-6)
})

testthat::test_that("anovaOneW: names with spaces, symbols and other scripts", {
    # GIVEN score in three groups, with spaces, symbols and non-Latin
    # letters in the variable and level names
    data <- owData[c("score", "g")]
    names(data) <- c("my scöre~ツ", "the gröup: a+b")
    levels(data[[2]]) <- c("a 月", "b (ш)", "c, ツ")

    # WHEN the ANOVA is run with post hoc tests
    r <- jmv::anovaOneW(data, deps = "my scöre~ツ", group = "the gröup: a+b", fishers = TRUE, phMethod = "tukey")

    # THEN the results are named after them
    testthat::expect_equal(cellValue(r$anova, "my scöre~ツ", "F[fisher]"), 8.1710526, tolerance = 1e-6)
    testthat::expect_equal(cellValue(r$postHoc[[1]], "a 月", "c, ツ[md]"), -6)
})

# Rejections

testthat::test_that("anovaOneW: rejects a group with no observations", {
    # GIVEN groups a, b and c, with b's cases left out but its level kept
    data <- owData[owData$g != "b", ]

    # WHEN the ANOVA is run
    # THEN it is rejected, naming the empty level
    testthat::expect_error(
        jmv::anovaOneW(data, deps = "score", group = "g"),
        "Factor 'g' contains levels with no observations: 'b'"
    )
})

# Plots

testthat::test_that("anovaOneW: descriptives plot", {
    # GIVEN score in three groups
    # WHEN the descriptives plot is requested
    r <- jmv::anovaOneW(owData, deps = "score", group = "g", descPlot = TRUE)

    # THEN it renders
    expectRenders(r$plots[[1]]$desc)
})

testthat::test_that("anovaOneW: Q-Q plot", {
    # GIVEN score in three groups
    # WHEN the Q-Q plot is requested
    r <- jmv::anovaOneW(owData, deps = "score", group = "g", qq = TRUE)

    # THEN it renders
    expectRenders(r$plots[[1]]$qq)
})
