# Twelve cases, y missing in the last, used throughout this file; x, y and
# z rise together, w falls, and y and z have ties
corrData <- data.frame(
    x = c(2.1, 3.4, 1.9, 5.6, 4.2, 6.8, 3.3, 7.1, 5.0, 8.2, 4.4, 6.0),
    y = c(10, 12, 9, 15, 12, 18, 11, 17, 16, 20, 13, NA),
    z = c(1, 3, 2, 4, 3, 5, 2, 6, 5, 7, 3, 4),
    w = c(5, 3, 6, 2, 4, 1, 5, 2, 3, 1, 4, 2)
)

# Statistics

testthat::test_that('All options in the corrMatrix work (sunny)', {
    df <- data.frame(
        `var 1` = c(8, 51, 2, 74, 1, 91, 5, 25, 1, 59, 5, 32, 7),
        `var 2` = c(2, NA, NaN, 3, -1, -2, 1, 1, -2, 2, -2, -3, 3),
        `var 3` = c(0, 4, 19, 5, 9, 15, 1, 4, 19, 10, 13, 7, 5),
        check.names = FALSE
    )

    r <- jmv::corrMatrix(
        data = df,
        vars = c("var 1", "var 2","var 3"),
        spearman = TRUE,
        kendall = TRUE,
        n = TRUE,
        ci = TRUE
    )

    # Test correlation table
    corTable <- r$matrix

    # Test Pearson's r
    testthat::expect_equal(
        0.0834, as.numeric(corTable$getCell(rowKey="var 2", "var 1[r]")$value), tolerance = 1e-5
    )
    testthat::expect_equal(
        -0.0247, as.numeric(corTable$getCell(rowKey="var 3", "var 1[r]")$value), tolerance = 1e-4
    )
    testthat::expect_equal(
        -0.647, as.numeric(corTable$getCell(rowKey="var 3", "var 2[r]")$value), tolerance = 1e-3
    )

    # Test Pearson's r degrees of freedom
    testthat::expect_equal(9, as.numeric(corTable$getCell(rowKey="var 2", "var 1[rdf]")$value))
    testthat::expect_equal(11, as.numeric(corTable$getCell(rowKey="var 3", "var 1[rdf]")$value))
    testthat::expect_equal(9, as.numeric(corTable$getCell(rowKey="var 3", "var 2[rdf]")$value))

    # Test Pearson's r p-value
    testthat::expect_equal(
        0.807, as.numeric(corTable$getCell(rowKey="var 2", "var 1[rp]")$value), tolerance = 1e-3
    )
    testthat::expect_equal(
        0.936, as.numeric(corTable$getCell(rowKey="var 3", "var 1[rp]")$value), tolerance = 1e-3
    )
    testthat::expect_equal(
        0.0315, as.numeric(corTable$getCell(rowKey="var 3", "var 2[rp]")$value), tolerance = 1e-4
    )

    # Test Pearson's r confidence interval upper limit
    testthat::expect_equal(
        0.651, as.numeric(corTable$getCell(rowKey="var 2", "var 1[rciu]")$value), tolerance = 1e-3
    )
    testthat::expect_equal(
        0.534, as.numeric(corTable$getCell(rowKey="var 3", "var 1[rciu]")$value), tolerance = 1e-3
    )
    testthat::expect_equal(
        -0.0766, as.numeric(corTable$getCell(rowKey="var 3", "var 2[rciu]")$value), tolerance = 1e-4
    )

    # Test Pearson's r confidence interval lower limit
    testthat::expect_equal(
        -0.544, as.numeric(corTable$getCell(rowKey="var 2", "var 1[rcil]")$value), tolerance = 1e-3
    )
    testthat::expect_equal(
        -0.568, as.numeric(corTable$getCell(rowKey="var 3", "var 1[rcil]")$value), tolerance = 1e-3
    )
    testthat::expect_equal(
        -0.898, as.numeric(corTable$getCell(rowKey="var 3", "var 2[rcil]")$value), tolerance = 1e-3
    )

    # Test Spearman's rho
    testthat::expect_equal(
        0.193, as.numeric(corTable$getCell(rowKey="var 2", "var 1[rho]")$value), tolerance = 1e-3
    )
    testthat::expect_equal(
        -0.225, as.numeric(corTable$getCell(rowKey="var 3", "var 1[rho]")$value), tolerance = 1e-3
    )
    testthat::expect_equal(
        -0.569, as.numeric(corTable$getCell(rowKey="var 3", "var 2[rho]")$value), tolerance = 1e-3
    )

    # Test Spearman's rho degrees of freedom
    testthat::expect_equal(9, as.numeric(corTable$getCell(rowKey="var 2", "var 1[rhodf]")$value))
    testthat::expect_equal(11, as.numeric(corTable$getCell(rowKey="var 3", "var 1[rhodf]")$value))
    testthat::expect_equal(9, as.numeric(corTable$getCell(rowKey="var 3", "var 2[rhodf]")$value))

    # Test Spearman's rho p-value
    testthat::expect_equal(
        0.570, as.numeric(corTable$getCell(rowKey="var 2", "var 1[rhop]")$value), tolerance = 1e-3
    )
    testthat::expect_equal(
        0.459, as.numeric(corTable$getCell(rowKey="var 3", "var 1[rhop]")$value), tolerance = 1e-3
    )
    testthat::expect_equal(
        0.0674, as.numeric(corTable$getCell(rowKey="var 3", "var 2[rhop]")$value), tolerance = 1e-4
    )

    # Test Kendall's tau
    testthat::expect_equal(
        0.177, as.numeric(corTable$getCell(rowKey="var 2", "var 1[tau]")$value), tolerance = 1e-3
    )
    testthat::expect_equal(
        -0.119, as.numeric(corTable$getCell(rowKey="var 3", "var 1[tau]")$value), tolerance = 1e-3
    )
    testthat::expect_equal(
        -0.408, as.numeric(corTable$getCell(rowKey="var 3", "var 2[tau]")$value), tolerance = 1e-3
    )

    # Test Kendall's tau p-value
    testthat::expect_equal(
        0.472, as.numeric(corTable$getCell(rowKey="var 2", "var 1[taup]")$value), tolerance = 1e-3
    )
    testthat::expect_equal(
        0.579, as.numeric(corTable$getCell(rowKey="var 3", "var 1[taup]")$value), tolerance = 1e-3
    )
    testthat::expect_equal(
        0.0942, as.numeric(corTable$getCell(rowKey="var 3", "var 2[taup]")$value), tolerance = 1e-4
    )

    # Test N
    testthat::expect_equal(11, as.numeric(corTable$getCell(rowKey="var 2", "var 1[n]")$value))
    testthat::expect_equal(13, as.numeric(corTable$getCell(rowKey="var 3", "var 1[n]")$value))
    testthat::expect_equal(11, as.numeric(corTable$getCell(rowKey="var 3", "var 2[n]")$value))
})

testthat::test_that("corrMatrix: Pearson's r, df and p", {
    # GIVEN x, y, z and w
    # WHEN the correlation matrix is requested
    r <- jmv::corrMatrix(corrData, vars = c("x", "y", "z", "w"))
    table <- r$matrix

    # THEN each pair has r, its df and p, using the cases both have
    #   Reference: CORRELATIONS /MISSING=PAIRWISE in SPSS 31
    testthat::expect_equal(cellValue(table, "y", "x[r]"), 0.97624535, tolerance = 1e-6)
    testthat::expect_equal(cellValue(table, "y", "x[rdf]"), 9)
    testthat::expect_equal(cellValue(table, "y", "x[rp]"), 2.7761696e-07, tolerance = 1e-6)
    testthat::expect_equal(cellValue(table, "w", "x[r]"), -0.92724984, tolerance = 1e-6)
    testthat::expect_equal(cellValue(table, "w", "x[rdf]"), 10)
    testthat::expect_equal(cellValue(table, "w", "x[rp]"), 1.4191241e-05, tolerance = 1e-6)
    testthat::expect_equal(cellValue(table, "w", "z[r]"), -0.86271635, tolerance = 1e-6)
    testthat::expect_equal(cellValue(table, "w", "z[rp]"), 0.00030359619, tolerance = 1e-6)
})

testthat::test_that("corrMatrix: CI of Pearson's r at 95% and 90%", {
    # GIVEN x and y
    # WHEN the CI is requested at 95% and 90%
    r95 <- jmv::corrMatrix(corrData, vars = c("x", "y", "w"), ci = TRUE)
    r90 <- jmv::corrMatrix(corrData, vars = c("x", "y"), ci = TRUE, ciWidth = 90)

    # THEN it is the Fisher z interval
    #   Reference: CORRELATIONS /CI CILEVEL(95) and (90) in SPSS 31
    testthat::expect_equal(cellValue(r95$matrix, "y", "x[rcil]"), 0.90828480, tolerance = 1e-6)
    testthat::expect_equal(cellValue(r95$matrix, "y", "x[rciu]"), 0.99400563, tolerance = 1e-6)
    testthat::expect_equal(cellValue(r95$matrix, "w", "x[rcil]"), -0.97976783, tolerance = 1e-6)
    testthat::expect_equal(cellValue(r95$matrix, "w", "x[rciu]"), -0.75525994, tolerance = 1e-6)
    testthat::expect_equal(cellValue(r90$matrix, "y", "x[rcil]"), 0.92592536, tolerance = 1e-6)
    testthat::expect_equal(cellValue(r90$matrix, "y", "x[rciu]"), 0.99251508, tolerance = 1e-6)
})

testthat::test_that("corrMatrix: Spearman's rho", {
    # GIVEN x, y, z and w
    # WHEN Spearman's rho is requested
    r <- jmv::corrMatrix(corrData, vars = c("x", "y", "z", "w"), pearson = FALSE, spearman = TRUE)
    table <- r$matrix

    # THEN it is the correlation of the ranks, ties given their mean rank
    #   Reference: NONPAR CORR /PRINT=SPEARMAN in SPSS 31
    testthat::expect_equal(cellValue(table, "y", "x[rho]"), 0.97950140, tolerance = 1e-6)
    testthat::expect_equal(cellValue(table, "y", "x[rhodf]"), 9)
    testthat::expect_equal(cellValue(table, "y", "x[rhop]"), 1.4367376e-07, tolerance = 1e-6)
    testthat::expect_equal(cellValue(table, "w", "z[rho]"), -0.89587218, tolerance = 1e-6)
    testthat::expect_equal(cellValue(table, "w", "z[rhop]"), 8.0757776e-05, tolerance = 1e-6)
})

testthat::test_that("corrMatrix: Kendall's tau-b", {
    # GIVEN x, y, z and w
    # WHEN Kendall's tau-b is requested
    r <- jmv::corrMatrix(corrData, vars = c("x", "y", "z", "w"), pearson = FALSE, kendall = TRUE)
    table <- r$matrix

    # THEN it is corrected for ties
    #   Reference: NONPAR CORR /PRINT=KENDALL in SPSS 31
    testthat::expect_equal(cellValue(table, "y", "x[tau]"), 0.91746980, tolerance = 1e-6)
    testthat::expect_equal(cellValue(table, "y", "x[taup]"), 9.4481294e-05, tolerance = 1e-6)
    testthat::expect_equal(cellValue(table, "w", "z[tau]"), -0.78994386, tolerance = 1e-6)
    testthat::expect_equal(cellValue(table, "w", "z[taup]"), 0.00086233554, tolerance = 1e-6)
})

testthat::test_that("corrMatrix: N of each pair", {
    # GIVEN 12 cases, y missing in one
    # WHEN N is requested
    r <- jmv::corrMatrix(corrData, vars = c("x", "y", "z"), n = TRUE)

    # THEN pairs with y have 11 cases and the others 12
    testthat::expect_equal(cellValue(r$matrix, "y", "x[n]"), 11)
    testthat::expect_equal(cellValue(r$matrix, "z", "x[n]"), 12)
})

# Hypotheses and flags

testthat::test_that("corrMatrix: one-sided p for a positive correlation", {
    # GIVEN x and y, which rise together, and w, which falls
    # WHEN a positive correlation is the alternative
    r <- jmv::corrMatrix(corrData, vars = c("x", "y", "w"), hypothesis = "pos")
    table <- r$matrix

    # THEN p is half the two-sided p for x and y, and close to 1 for x and w
    #   Reference: CORRELATIONS /PRINT=ONETAIL in SPSS 31 (x and y)
    testthat::expect_equal(cellValue(table, "y", "x[rp]"), 1.3880848e-07, tolerance = 1e-6)
    testthat::expect_equal(cellValue(table, "w", "x[rp]"), 1 - 1.4191241e-05 / 2, tolerance = 1e-6)

    # AND a note states the hypothesis
    testthat::expect_equal(table$notes$hyp$note, "Hₐ is positive correlation")
})

testthat::test_that("corrMatrix: one-sided p for a negative correlation", {
    # GIVEN x and w, which fall together
    # WHEN a negative correlation is the alternative
    r <- jmv::corrMatrix(corrData, vars = c("x", "w"), hypothesis = "neg")

    # THEN p is half the two-sided p
    testthat::expect_equal(cellValue(r$matrix, "w", "x[rp]"), 1.4191241e-05 / 2, tolerance = 1e-6)
    testthat::expect_equal(r$matrix$notes$hyp$note, "Hₐ is negative correlation")
})

testthat::test_that("corrMatrix: significant correlations are flagged", {
    # GIVEN x and y, with p < .001
    # WHEN flags are requested
    r <- jmv::corrMatrix(corrData, vars = c("x", "y"), flag = TRUE)

    # THEN r has three stars, and a note explains them
    testthat::expect_equal(r$matrix$getCell(rowKey = "y", "x[r]")$symbols, "***")
    testthat::expect_equal(r$matrix$notes$flag$note, "* p < .05, ** p < .01, *** p < .001")
})

# Data handling

testthat::test_that("corrMatrix: an ordinal variable has rho and tau but not r", {
    # GIVEN x and an ordinal version of z
    data <- corrData
    data$z <- factor(data$z, ordered = TRUE)

    # WHEN all three correlations are requested
    r <- jmv::corrMatrix(data, vars = c("x", "z"), spearman = TRUE, kendall = TRUE)
    table <- r$matrix

    # THEN rho and tau are those of the numeric z, and r is empty with a footnote
    #   Reference: NONPAR CORR in SPSS 31
    testthat::expect_equal(cellValue(table, "z", "x[rho]"), 0.94874538, tolerance = 1e-6)
    testthat::expect_equal(cellValue(table, "z", "x[tau]"), 0.85811633, tolerance = 1e-6)
    testthat::expect_equal(table$footnotes, "Pearson correlation cannot be calculated for non-numeric values")
})

testthat::test_that("corrMatrix: a constant variable has no correlation, even with flags", {
    # GIVEN x and a constant, whose correlations are undefined
    data <- data.frame(x = corrData$x, constant = 3)

    # WHEN all correlations are requested with flags
    # THEN there is no error (the flags used to fail on the missing p)
    testthat::expect_no_error(
        r <- jmv::corrMatrix(data, vars = c("x", "constant"), spearman = TRUE, kendall = TRUE, flag = TRUE)
    )

    # AND the correlations are empty
    testthat::expect_true(is.na(cellValue(r$matrix, "constant", "x[r]")))
    testthat::expect_true(is.na(cellValue(r$matrix, "constant", "x[rho]")))
})

testthat::test_that("corrMatrix: names with spaces, symbols and other scripts", {
    # GIVEN x, y and w, with spaces, symbols and non-Latin letters in their
    # names
    data <- corrData[c("x", "y", "w")]
    names(data) <- c("my scöre~ツ", "y^2 * ш", "cov-1 / 月")

    # WHEN the correlation matrix is requested
    r <- jmv::corrMatrix(data, vars = names(data), spearman = TRUE)

    # THEN the cells are named after the variables, with their correlations
    testthat::expect_equal(cellValue(r$matrix, "y^2 * ш", "my scöre~ツ[r]"), 0.97624535, tolerance = 1e-6)
    testthat::expect_equal(cellValue(r$matrix, "cov-1 / 月", "y^2 * ш[rho]"), -0.94474059, tolerance = 1e-6)
})

# Plots

testthat::test_that("corrMatrix: plot with densities and statistics", {
    # GIVEN x, y and w
    # WHEN the plot is requested with densities and statistics
    r <- jmv::corrMatrix(corrData, vars = c("x", "y", "w"), plots = TRUE, plotDens = TRUE, plotStats = TRUE)

    # THEN it renders
    expectRenders(r$plot)
})
