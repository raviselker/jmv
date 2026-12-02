# Two dependent variables, a 3 x 2 design with unequal cells and a
# covariate, used throughout this file
#          x  y
#     a    3  2
#     b    4  3
#     c    4  4
mcData <- data.frame(
    y1 = c(4.1, 5.3, 3.8, 6.0, 5.1, 7.2, 6.4, 5.9, 8.1, 7.0, 6.6, 8.8, 9.1, 7.7, 8.4, 6.9, 9.5, 10.2, 5.2, 7.4),
    y2 = c(2.0, 2.9, 1.7, 3.1, 2.2, 2.8, 3.9, 3.0, 4.4, 2.6, 3.5, 4.1, 5.0, 3.3, 4.6, 2.9, 4.8, 5.6, 2.4, 3.8),
    f = factor(c("a", "a", "a", "a", "b", "b", "b", "b", "b", "b", "c", "c", "c", "c", "c", "c", "c", "c", "a", "b")),
    h = factor(c("x", "y", "x", "y", "x", "y", "x", "y", "x", "y", "x", "y", "x", "y", "x", "y", "x", "y", "x", "x")),
    z = c(1.2, 2.0, 0.8, 2.5, 1.6, 3.1, 2.2, 1.9, 3.4, 2.7, 1.5, 3.0, 3.6, 2.1, 2.9, 1.1, 3.8, 4.2, 1.0, 2.4)
)

runFull <- function(...) {
    jmv::mancova(mcData, deps = c("y1", "y2"), factors = c("f", "h"), covs = "z", ...)
}

# Statistics

testthat::test_that('All options in the mancova work (sunny)', {
    suppressWarnings(RNGversion("3.5.0"))
    set.seed(100)

    df <- data.frame(
        `dep 1` = rnorm(100, 0, 1),
        `dep 2` = rnorm(100, 0, 0.1),
        `dep 3` = rnorm(100, 1, 1),
        `dep 4` = rnorm(100, 1, 0.1),
        `cov 1` = rnorm(100),
        `factor 1` = sample(LETTERS[20:21], 100, replace = TRUE),
        `factor 2` = sample(letters[1:3], 100, replace = TRUE),
        check.names = FALSE,
        stringsAsFactors = TRUE
    )

    r <- jmv::mancova(
        data = df,
        deps = c("dep 1","dep 2","dep 3","dep 4"),
        factors = c("factor 1","factor 2"),
        covs ="cov 1",
        boxM = TRUE,
        shapiro = TRUE
    )

    # Test multivariate table
    multivarTable <- r$multivar$asDF
    testthat::expect_equal(
        c('factor 1', 'factor 2', 'factor 1:factor 2', 'cov 1'), multivarTable[['term[pillai]']]
    )
    testthat::expect_equal(
        c('Pillai\'s Trace', 'Pillai\'s Trace', 'Pillai\'s Trace', 'Pillai\'s Trace'),
        multivarTable[['test[pillai]']]
    )
    testthat::expect_equal(
        c(0.069, 0.067, 0.106, 0.041), multivarTable[['stat[pillai]']], tolerance = 1e-3
    )
    testthat::expect_equal(
        c(1.677, 0.794, 1.276, 0.973), multivarTable[['f[pillai]']], tolerance = 1e-3
    )
    testthat::expect_equal(c(4, 8, 8, 4), multivarTable[['df1[pillai]']])
    testthat::expect_equal(c(90, 182, 182, 90), multivarTable[['df2[pillai]']])
    testthat::expect_equal(
        c(0.162, 0.609, 0.259, 0.426), multivarTable[['p[pillai]']], tolerance = 1e-3
    )
    testthat::expect_equal(
        c('factor 1', 'factor 2', 'factor 1:factor 2', 'cov 1'), multivarTable[['term[wilks]']]
    )
    testthat::expect_equal(
        c('Wilks\' Lambda', 'Wilks\' Lambda', 'Wilks\' Lambda', 'Wilks\' Lambda'),
        multivarTable[['test[wilks]']]
    )
    testthat::expect_equal(
        c(0.931, 0.934, 0.896, 0.959), multivarTable[['stat[wilks]']], tolerance = 1e-3
    )
    testthat::expect_equal(
        c(1.677, 0.785, 1.27, 0.973), multivarTable[['f[wilks]']], tolerance = 1e-3
    )
    testthat::expect_equal(c(4, 8, 8, 4), multivarTable[['df1[wilks]']])
    testthat::expect_equal(c(90, 180, 180, 90), multivarTable[['df2[wilks]']])
    testthat::expect_equal(
        c(0.162, 0.616, 0.261, 0.426), multivarTable[['p[wilks]']], tolerance = 1e-3
    )
    testthat::expect_equal(
        c('factor 1', 'factor 2', 'factor 1:factor 2', 'cov 1'), multivarTable[['term[hotel]']]
    )
    testthat::expect_equal(
        c('Hotelling\'s Trace', 'Hotelling\'s Trace', 'Hotelling\'s Trace', 'Hotelling\'s Trace'),
        multivarTable[['test[hotel]']]
    )
    testthat::expect_equal(
        c(0.075, 0.07, 0.114, 0.043), multivarTable[['stat[hotel]']], tolerance = 1e-3
    )
    testthat::expect_equal(
        c(1.677, 0.776, 1.265, 0.973), multivarTable[['f[hotel]']], tolerance = 1e-3
    )
    testthat::expect_equal(c(4, 8, 8, 4), multivarTable[['df1[hotel]']])
    testthat::expect_equal(c(90, 178, 178, 90), multivarTable[['df2[hotel]']])
    testthat::expect_equal(
        c(0.162, 0.624, 0.264, 0.426), multivarTable[['p[hotel]']], tolerance = 1e-3
    )
    testthat::expect_equal(
        c('factor 1', 'factor 2', 'factor 1:factor 2', 'cov 1'), multivarTable[['term[roy]']]
    )
    testthat::expect_equal(
        c('Roy\'s Largest Root', 'Roy\'s Largest Root', 'Roy\'s Largest Root', 'Roy\'s Largest Root'),
        multivarTable[['test[roy]']]
    )
    testthat::expect_equal(
        c(0.075, 0.038, 0.086, 0.043), multivarTable[['stat[roy]']], tolerance = 1e-3
    )
    testthat::expect_equal(
        c(1.677, 0.874, 1.947, 0.973), multivarTable[['f[roy]']], tolerance = 1e-3
    )
    testthat::expect_equal(c(4, 4, 4, 4), multivarTable[['df1[roy]']])
    testthat::expect_equal(c(90, 91, 91, 90), multivarTable[['df2[roy]']])
    testthat::expect_equal(
        c(0.162, 0.483, 0.109, 0.426), multivarTable[['p[roy]']], tolerance = 1e-3
    )

    # Test univariate table
    univarTable <- r$univar$asDF
    testthat::expect_equal(
        c(
            4.64, 0.011, 0.165, 0, 3.101, 0.008, 0.274, 0.015, 0.767, 0.045, 1.156, 0.013, 0.404,
            0.004, 2.752, 0.012, 94.232, 0.559, 102.583, 1.116
        ),
        univarTable[['ss']],
        tolerance = 1e-3
    )
    testthat::expect_equal(
        c(1, 1, 1, 1, 2, 2, 2, 2, 2, 2, 2, 2, 1, 1, 1, 1, 93, 93, 93, 93), univarTable[['df']]
    )
    testthat::expect_equal(
        c(
            4.64, 0.011, 0.165, 0, 1.55, 0.004, 0.137, 0.008, 0.383, 0.023, 0.578, 0.007, 0.404,
            0.004, 2.752, 0.012, 1.013, 0.006, 1.103, 0.012
        ),
        univarTable[['ms']],
        tolerance = 1e-3
    )
    testthat::expect_equal(
        c(
            4.579, 1.799, 0.15, 0.001, 1.53, 0.694, 0.124, 0.644, 0.378, 3.774, 0.524, 0.547, 0.399,
            0.603, 2.495, 1.01, NA, NA, NA, NA
        ),
        univarTable[['F']],
        tolerance = 1e-3
    )
    testthat::expect_equal(
        c(
            0.035, 0.183, 0.7, 0.977, 0.222, 0.502, 0.883, 0.528, 0.686, 0.027, 0.594, 0.58, 0.529,
            0.439, 0.118, 0.318, NA, NA, NA, NA
        ),
        univarTable[['p']],
        tolerance = 1e-3
    )

    # Test Box's M test table
    boxMTable <- r$assump$boxM$asDF
    testthat::expect_equal(38.74, boxMTable[['chi']], tolerance = 1e-3)
    testthat::expect_equal(50, boxMTable[['df']], tolerance = 1e-3)
    testthat::expect_equal(0.876, boxMTable[['p']], tolerance = 1e-3)

    # Test Shapiro-Wilk test table
    shapiro <- r$assump$shapiro$asDF
    testthat::expect_equal(0.978, shapiro[['w']], tolerance = 1e-3)
    testthat::expect_equal(0.097, shapiro[['p']], tolerance = 1e-3)
})

testthat::test_that("mancova: the four multivariate statistics", {
    # GIVEN y1 and y2 on f, h, their interaction and z
    # WHEN the MANCOVA is run
    r <- runFull()
    table <- r$multivar

    # THEN each term has Pillai's, Wilks', Hotelling's and Roy's statistics,
    # tested sequentially in the order f, h, z, f:h
    #   Reference: GLM /METHOD=SSTYPE(1) /DESIGN=f h z f*h in SPSS 31
    testthat::expect_equal(r$multivar$asDF$`term[pillai]`, c("f", "h", "f:h", "z"))
    testthat::expect_equal(cellValue(table, "f", "stat[pillai]"), 0.98552600, tolerance = 1e-6)
    testthat::expect_equal(cellValue(table, "f", "f[pillai]"), 6.3145226, tolerance = 1e-6)
    testthat::expect_equal(cellValue(table, "f", "df2[pillai]"), 26)
    testthat::expect_equal(cellValue(table, "f", "p[pillai]"), 0.0010897352, tolerance = 1e-6)
    testthat::expect_equal(cellValue(table, "f", "stat[wilks]"), 0.051257713, tolerance = 1e-6)
    testthat::expect_equal(cellValue(table, "f", "f[wilks]"), 20.501572, tolerance = 1e-6)
    testthat::expect_equal(cellValue(table, "f", "df2[wilks]"), 24)
    testthat::expect_equal(cellValue(table, "f", "stat[hotel]"), 17.791636, tolerance = 1e-6)
    testthat::expect_equal(cellValue(table, "f", "f[hotel]"), 48.926999, tolerance = 1e-6)
    testthat::expect_equal(cellValue(table, "f", "df2[hotel]"), 22)
    testthat::expect_equal(cellValue(table, "f", "stat[roy]"), 17.751209, tolerance = 1e-6)
    testthat::expect_equal(cellValue(table, "f", "f[roy]"), 115.38286, tolerance = 1e-6)
    testthat::expect_equal(cellValue(table, "f", "df1[roy]"), 2)
    testthat::expect_equal(cellValue(table, "h", "p[pillai]"), 0.055745990, tolerance = 1e-6)
    testthat::expect_equal(cellValue(table, "z", "stat[pillai]"), 0.89276871, tolerance = 1e-6)
    testthat::expect_equal(cellValue(table, "f:h", "p[wilks]"), 0.20627303, tolerance = 1e-6)
})

testthat::test_that("mancova: univariate tests", {
    # GIVEN y1 and y2 on f, h, their interaction and z
    # WHEN the MANCOVA is run
    r <- runFull()
    table <- r$univar

    # THEN each term has its sequential sums of squares for each variable
    #   Reference: GLM /METHOD=SSTYPE(1) in SPSS 31
    testthat::expect_equal(cellValue(table, "fy1", "ss"), 38.583214, tolerance = 1e-6)
    testthat::expect_equal(cellValue(table, "fy1", "df"), 2)
    testthat::expect_equal(cellValue(table, "fy1", "F"), 115.33409, tolerance = 1e-6)
    testthat::expect_equal(cellValue(table, "zy2", "ss"), 8.0977311, tolerance = 1e-6)
    testthat::expect_equal(cellValue(table, "zy2", "p"), 1.2730468e-05, tolerance = 1e-6)
    testthat::expect_equal(cellValue(table, "hy2", "F"), 1.5841767, tolerance = 1e-6)
    testthat::expect_equal(cellValue(table, "Residualsy1", "ss"), 2.1744733, tolerance = 1e-6)
    testthat::expect_equal(cellValue(table, "Residualsy1", "df"), 13)
    testthat::expect_equal(cellValue(table, "Residualsy1", "ms"), 2.1744733 / 13, tolerance = 1e-6)
})

testthat::test_that("mancova: Box's M test", {
    # GIVEN y1 and y2 in the three groups of f, of 5, 7 and 8 cases
    # WHEN Box's M is requested
    r <- jmv::mancova(mcData, deps = c("y1", "y2"), factors = "f", boxM = TRUE)
    table <- r$assump$boxM

    # THEN it is the χ² approximation
    #   Reference: heplots::boxM() in heplots 1.8.7
    testthat::expect_equal(cellValue(table, 1, "chi"), 5.9289155, tolerance = 1e-6)
    testthat::expect_equal(cellValue(table, 1, "df"), 6)
    testthat::expect_equal(cellValue(table, 1, "p"), 0.43120001, tolerance = 1e-6)
})

# Data handling

testthat::test_that("mancova: a case missing a value is left out", {
    # GIVEN the data, with y2 missing in the first case
    data <- mcData
    data$y2[1] <- NA

    # WHEN the MANCOVA is run
    r <- jmv::mancova(data, deps = c("y1", "y2"), factors = c("f", "h"), covs = "z")

    # THEN it is the one without that case
    expected <- jmv::mancova(mcData[-1, ], deps = c("y1", "y2"), factors = c("f", "h"), covs = "z")
    testthat::expect_equal(r$multivar$asDF, expected$multivar$asDF)
    testthat::expect_equal(r$univar$asDF, expected$univar$asDF)
})

testthat::test_that("mancova: names with spaces, symbols and other scripts", {
    # GIVEN the data with spaces, symbols and non-Latin letters in the
    # variable and level names
    data <- mcData
    names(data) <- c("my scöre~ツ", "y^2 * ш", "the gröup: a+b", "h (月)", "cov-1 / 月")
    levels(data[[3]]) <- c("a 月", "b (ш)", "c, ツ")

    # WHEN the MANCOVA is run with Box's M
    r <- jmv::mancova(
        data, deps = c("my scöre~ツ", "y^2 * ш"), factors = c("the gröup: a+b", "h (月)"),
        covs = "cov-1 / 月", boxM = TRUE
    )

    # THEN the results are named after them
    testthat::expect_equal(r$multivar$asDF$`term[pillai]`, c("the gröup: a+b", "h (月)", "the gröup: a+b:h (月)", "cov-1 / 月"))
    testthat::expect_equal(r$multivar$asDF$`stat[pillai]`[1], 0.98552600, tolerance = 1e-6)
    testthat::expect_equal(r$univar$asDF$dep[1:2], c("my scöre~ツ", "y^2 * ш"))
    testthat::expect_equal(r$univar$asDF$ss[1], 38.583214, tolerance = 1e-6)
})

# Rejections

testthat::test_that("mancova: rejects dependent variables that are collinear", {
    # GIVEN y2 that is twice y1
    data <- mcData
    data$y2 <- 2 * data$y1

    # WHEN the MANCOVA is run
    # THEN it is rejected
    testthat::expect_error(
        jmv::mancova(data, deps = c("y1", "y2"), factors = "f"),
        "Dependent variables are very highly correlated"
    )
})

testthat::test_that("mancova: rejects a model with no residual df", {
    # GIVEN 6 cases, one in each cell of f and h
    data <- mcData[c(1, 2, 5, 6, 11, 12), ]

    # WHEN the MANCOVA is run with the interaction
    # THEN it is rejected
    testthat::expect_error(
        jmv::mancova(data, deps = c("y1", "y2"), factors = c("f", "h")),
        "Not enough degrees of freedom to estimate all the model effects"
    )
})

# Plots

testthat::test_that("mancova: Q-Q plot", {
    # GIVEN y1 and y2 on f, h and z
    # WHEN the Q-Q plot is requested
    r <- runFull(qqPlot = TRUE)

    # THEN it renders
    expectRenders(r$assump$qqPlot)
})

# Shared code

testthat::test_that("mancova: Box's M keeps cells apart whose level names run together", {
    # GIVEN a 2 x 2 design with levels "1" and "11", where pasting the levels
    # of cells (1, 11) and (11, 1) would give the same "111"
    set.seed(2)
    data <- expand.grid(f1=c("1", "11"), f2=c("1", "11"))[rep(1:4, each=8), ]
    data$y1 <- rnorm(32) + (data$f1 == "11") * (data$f2 == "1") * 3
    data$y2 <- rnorm(32)

    # WHEN computing Box's M
    results <- jmv::mancova(data, deps=c("y1", "y2"), factors=c("f1", "f2"), boxM=TRUE)

    # THEN all 4 cells are used: df = (4 - 1) * 2 * 3 / 2 = 9, matching heplots::boxM()
    boxM <- results$assump$boxM$asDF
    testthat::expect_equal(boxM$df, 9)
    testthat::expect_equal(boxM$chi, 5.410, tolerance = 1e-3)
    testthat::expect_equal(boxM$p, 0.797, tolerance = 1e-3)
})
