# Three groups of unequal size, used throughout this file:
#   a: 2, 4, 6             n 3, mean 4,  sum of squares 8
#   b: 5, 6, 8, 9          n 4, mean 7,  sum of squares 10
#   c: 7, 9, 10, 11, 13    n 5, mean 10, sum of squares 20
#   grand mean 90 / 12 = 7.5
#   between SS 3 * 3.5^2 + 4 * 0.5^2 + 5 * 2.5^2 = 69 on 2 df, MS 34.5
#   within SS 8 + 10 + 20 = 38 on 9 df, MS 38 / 9 = 4.222222
threeGroups <- data.frame(
    score = c(2, 4, 6, 5, 6, 8, 9, 7, 9, 10, 11, 13),
    group = factor(rep(c("a", "b", "c"), c(3, 4, 5)))
)

# A 2 x 2 design with unequal cell sizes, so the types of sums of squares
# differ, used for the two-way tests:
#   a1 b1: 1, 3        n 2, mean 2
#   a1 b2: 4, 5, 6     n 3, mean 5
#   a2 b1: 5, 6, 7     n 3, mean 6
#   a2 b2: 9 to 12     n 4, mean 10.5
#   residual SS 2 + 2 + 2 + 5 = 11 on 8 df, total SS 122.9167
twoWay <- data.frame(
    score = c(1, 3, 4, 5, 6, 5, 6, 7, 9, 10, 11, 12),
    a = factor(rep(c("a1", "a2"), c(5, 7))),
    b = factor(c("b1", "b1", "b2", "b2", "b2", "b1", "b1", "b1", "b2", "b2", "b2", "b2"))
)

data('ToothGrowth')

testthat::test_that('All options in the ANOVA work (sunny)', {
    r <- jmv::ANOVA(
        formula = len ~ supp + dose + supp:dose,
        data = ToothGrowth,
        effectSize = c("eta", "partEta", "omega"),
        modelTest = TRUE,
        homo = TRUE,
        norm = TRUE,
        contrasts = list(
            list(var="supp", type="deviation"),
            list(var="dose", type="simple")
        ),
        postHoc = ~ supp + dose + supp:dose,
        postHocCorr = c(
            "tukey",
            "scheffe",
            "bonf",
            "holm",
            "none"
        ),
        postHocES = "d",
        postHocEsCi = TRUE,
        emMeans = ~ supp:dose,
        emmPlots = FALSE,
        emmTables = TRUE
    )

    # Test main anova table
    main <- as.data.frame(r$main)

    testthat::expect_equal(
        c(2740.103, 205.35, 2426.434, 108.319, 712.106),
        main$ss,
        tolerance=1e-6
    )
    testthat::expect_equal(
        c(5, 1, 2, 2, 54),
        main$df
    )
    testthat::expect_equal(
        c(548.021, 205.35, 1213.217, 54.159, 13.187),
        main$ms,
        tolerance=1e-6
    )
    testthat::expect_equal(
        c(41.557, 15.572, 92, 4.107, NA),
        main$F,
        tolerance=1e-5
    )
    testthat::expect_equal(
        c(0, 0.00023, 0, 0.02186, NA),
        main$p,
        tolerance=1e-5
    )
    testthat::expect_equal(
        c(NA, 0.059, 0.703, 0.031, NA),
        main$etaSq,
        tolerance=1e-3
    )
    testthat::expect_equal(
        c(NA, 0.224, 0.773, 0.132, NA),
        main$etaSqP,
        tolerance=1e-3
    )
    testthat::expect_equal(
        c(NA, 0.055, 0.693, 0.024, NA),
        main$omegaSq,
        tolerance=1e-3
    )

    # Test homogeneity assumption test table
    homo <- r$assump$homo$asDF

    testthat::expect_equal(1.940, homo$F, tolerance=1e-4)
    testthat::expect_equal(5, homo$df1)
    testthat::expect_equal(54, homo$df2)
    testthat::expect_equal(0.1027, homo$p, tolerance=1e-4)

    # Test normality assumption test table
    norm <- r$assump$norm$asDF

    testthat::expect_equal(0.98499, norm$`s[sw]`, tolerance=1e-5)
    testthat::expect_equal(0.66942, norm$`p[sw]`, tolerance=1e-5)

    # Test contrast tables
    c1 <- r$contrasts[[1]]$asDF

    testthat::expect_equal("VC - OJ, VC", c1$contrast)
    testthat::expect_equal(-1.85, c1$est)
    testthat::expect_equal(0.469, c1$se, tolerance=1e-3)
    testthat::expect_equal(-3.946, c1$t, tolerance=1e-4)
    testthat::expect_equal(0.000231, c1$p, tolerance=1e-6)

    c2 <- r$contrasts[[2]]$asDF

    testthat::expect_equal(c("1000 - 500", "2000 - 500"), c2$contrast)
    testthat::expect_equal(c(9.13, 15.495), c2$est)
    testthat::expect_equal(c(1.148, 1.148), c2$se, tolerance=1e-3)
    testthat::expect_equal(c(7.951, 13.493), c2$t, tolerance=1e-4)
    testthat::expect_equal(c(0, 0), c2$p, tolerance=1e-6)

    # Test post-hoc tables
    ph1 <- r$postHoc[[1]]$asDF
    testthat::expect_equal("OJ", ph1$supp1)
    testthat::expect_equal("VC", ph1$supp2)
    testthat::expect_equal(3.7, ph1$md)
    testthat::expect_equal(0.938, ph1$se, tolerance=1e-3)
    testthat::expect_equal(54, ph1$df)
    testthat::expect_equal(3.946, ph1$t, tolerance=1e-4)
    testthat::expect_equal(0.000231, ph1$pnone, tolerance=1e-6)
    testthat::expect_equal(0.000231, ph1$ptukey, tolerance=1e-6)
    testthat::expect_equal(0.000231, ph1$pscheffe, tolerance=1e-6)
    testthat::expect_equal(0.000231, ph1$pbonferroni, tolerance=1e-6)
    testthat::expect_equal(0.000231, ph1$pholm, tolerance=1e-6)
    testthat::expect_equal(1.0189, ph1$d, tolerance=1e-4)
    testthat::expect_equal(0.4652, ph1$dlower, tolerance=1e-4)
    testthat::expect_equal(1.5726, ph1$dupper, tolerance=1e-5)

    ph2 <- r$postHoc[[2]]$asDF
    testthat::expect_equal(c("500", "500", "1000"), ph2$dose1)
    testthat::expect_equal(c("1000", "2000", "2000"), ph2$dose2)
    testthat::expect_equal(c(-9.13, -15.495, -6.365), ph2$md)
    testthat::expect_equal(c(1.148, 1.148, 1.148), ph2$se, tolerance=1e-3)
    testthat::expect_equal(c(54, 54, 54), ph2$df)
    testthat::expect_equal(c(-7.951, -13.493, -5.543), ph2$t, tolerance=1e-4)
    testthat::expect_equal(c(1e-10, 0, 9.121e-07), ph2$pnone, tolerance=1e-10)
    testthat::expect_equal(c(4e-10, 0, 2.7076e-06), ph2$ptukey, tolerance=1e-10)
    testthat::expect_equal(c(8e-10, 0, 5.2332e-06), ph2$pscheffe, tolerance=1e-10)
    testthat::expect_equal(c(4e-10, 0, 2.7363e-06), ph2$pbonferroni, tolerance=1e-10)
    testthat::expect_equal(c(2e-10, 0, 9.121e-07), ph2$pholm, tolerance=1e-10)
    testthat::expect_equal(c(-2.514, -4.267, -1.753), ph2$d, tolerance=1e-4)
    testthat::expect_equal(c(-3.312, -5.306, -2.471), ph2$dlower, tolerance=1e-4)
    testthat::expect_equal(c(-1.716, -3.228, -1.034), ph2$dupper, tolerance=1e-4)

    ph3 <- r$postHoc[[3]]$asDF
    testthat::expect_equal(
        c("OJ", "OJ", "OJ", "OJ", "OJ", "OJ", "OJ", "OJ", "OJ", "OJ", "OJ", "OJ", "VC", "VC", "VC"),
        ph3$supp1
    )
    testthat::expect_equal(
        c(
            "500", "500", "500", "500", "500", "1000", "1000", "1000", "1000", "2000", "2000",
            "2000", "500", "500", "1000"
        ),
        ph3$dose1
    )
    testthat::expect_equal(
        c("OJ", "OJ", "VC", "VC", "VC", "OJ", "VC", "VC", "VC", "VC", "VC", "VC", "VC", "VC", "VC"),
        ph3$supp2
    )
    testthat::expect_equal(
        c(
            "1000", "2000", "500", "1000", "2000", "2000", "500", "1000", "2000", "500", "1000",
            "2000", "1000", "2000", "2000"
        ),
        ph3$dose2
    )
    testthat::expect_equal(
        c(
            -9.47, -12.83, 5.25, -3.54, -12.91, -3.36, 14.72, 5.93, -3.44, 18.08, 9.29, -0.08,
            -8.79, -18.16, -9.37
        ),
        ph3$md
    )
    testthat::expect_equal(
        c(
            1.624, 1.624, 1.624, 1.624, 1.624, 1.624, 1.624, 1.624, 1.624, 1.624, 1.624, 1.624,
            1.624, 1.624, 1.624
        ),
        ph3$se,
        tolerance=1e-3
    )
    testthat::expect_equal(
        c(54, 54, 54, 54, 54, 54, 54, 54, 54, 54, 54, 54, 54, 54, 54),
        ph3$df
    )
    testthat::expect_equal(
        c(
            -5.831, -7.9, 3.233, -2.18, -7.949, -2.069, 9.064, 3.651, -2.118, 11.133, 5.72, -0.049,
            -5.413, -11.182, -5.77
        ),
        ph3$t,
        tolerance=1e-4
    )
    testthat::expect_equal(
        c(0, 0, 0.002, 0.034, 0, 0.043, 0, 0.001, 0.039, 0, 0, 0.961, 0, 0, 0),
        ph3$pnone,
        tolerance=1e-3
    )
    testthat::expect_equal(
        c(0, 0, 0.024, 0.264, 0, 0.319, 0, 0.007, 0.294, 0, 0, 1, 0, 0, 0),
        ph3$ptukey,
        tolerance=1e-3
    )
    testthat::expect_equal(
        c(0, 0, 0.081, 0.456, 0, 0.517, 0, 0.032, 0.49, 0, 0, 1, 0, 0, 0),
        ph3$pscheffe,
        tolerance=1e-3
    )
    testthat::expect_equal(
        c(0, 0, 0.031, 0.505, 0, 0.65, 0, 0.009, 0.582, 0, 0, 1, 0, 0, 0),
        ph3$pbonferroni,
        tolerance=1e-3
    )
    testthat::expect_equal(
        c(0, 0, 0.01, 0.135, 0, 0.135, 0, 0.004, 0.135, 0, 0, 0.961, 0, 0, 0),
        ph3$pholm,
        tolerance=1e-3
    )
    testthat::expect_equal(
        c(
            -2.608, -3.533, 1.446, -0.975, -3.555, -0.925, 4.054, 1.633, -0.947, 4.979, 2.558,
            -0.022, -2.421, -5.001, -2.58
        ),
        ph3$d,
        tolerance=1e-4
    )
    testthat::expect_equal(
        c(
            -3.636, -4.659, 0.507, -1.891, -4.684, -1.839, 2.864, 0.683, -1.862, 3.665, 1.535,
            -0.919, -3.431, -6.318, -3.606
        ),
        ph3$dlower,
        tolerance=1e-4
    )
    testthat::expect_equal(
        c(
            -1.58, -2.407, 2.385, -0.059, -2.426, -0.011, 5.243, 2.583, -0.032, 6.293, 3.582,
            0.875, -1.41, -3.684, -1.555
        ),
        ph3$dupper,
        tolerance=1e-3
    )

    # Test note in post-hoc tables
    testthat::expect_equal(
        "Comparisons are based on estimated marginal means",
        r$postHoc[[1]]$notes$note$note
    )

    # Test marginal means tables
    emm <- r$emm[[1]]$emmTable$asDF

    testthat::expect_equal(
        c("500", "500", "1000", "1000", "2000", "2000"),
        emm$dose
    )
    testthat::expect_equal(
        c("OJ", "VC", "OJ", "VC", "OJ", "VC"),
        emm$supp
    )
    testthat::expect_equal(
        c(13.23, 7.98, 22.7, 16.77, 26.06, 26.14),
        emm$mean,
    )
    testthat::expect_equal(
        c(1.148, 1.148, 1.148, 1.148, 1.148, 1.148),
        emm$se,
        tolerance=1e-3
    )
    testthat::expect_equal(
        c(10.928, 5.678, 20.398, 14.468, 23.758, 23.838),
        emm$lower,
        tolerance=1e-4
    )
    testthat::expect_equal(
        c(15.532, 10.282, 25.002, 19.072, 28.362, 28.442),
        emm$upper,
        tolerance=1e-4
    )
})

# Statistics

testthat::test_that("ANOVA: sums of squares, F and p", {
    # GIVEN three groups of three, four and five
    # WHEN a one-way ANOVA is run
    r <- jmv::ANOVA(threeGroups, dep = "score", factors = "group")

    # THEN the group row has the between-groups SS, df and MS
    testthat::expect_equal(cellValue(r$main, "group", "ss"), 69, tolerance = 1e-6)
    testthat::expect_equal(cellValue(r$main, "group", "df"), 2)
    testthat::expect_equal(cellValue(r$main, "group", "ms"), 34.5, tolerance = 1e-6)

    # AND the residuals row has the within-groups SS, df and MS
    testthat::expect_equal(cellValue(r$main, "", "ss"), 38, tolerance = 1e-6)
    testthat::expect_equal(cellValue(r$main, "", "df"), 9)
    testthat::expect_equal(cellValue(r$main, "", "ms"), 4.222222, tolerance = 1e-6)

    # AND F is the ratio of the two MS
    #   F = 34.5 / (38 / 9) = 8.171053
    testthat::expect_equal(cellValue(r$main, "group", "F"), 8.171053, tolerance = 1e-6)

    # AND p is the upper tail of F on 2 and 9 df
    #   Reference: pf(8.171053, 2, 9, lower.tail = FALSE) in R 4.6.0
    testthat::expect_equal(cellValue(r$main, "group", "p"), 0.0094798, tolerance = 1e-6)
})

testthat::test_that("ANOVA: type 1 sums of squares", {
    # GIVEN a 2 x 2 design with unequal cell sizes
    # WHEN the ANOVA uses type 1 sums of squares
    r <- jmv::ANOVA(twoWay, dep = "score", factors = c("a", "b"), ss = "1")

    # THEN each term's SS is added in order: a, then b, then a:b
    #   Reference: UNIANOVA score BY a b /METHOD=SSTYPE(1) /DESIGN=a b a*b in SPSS 31
    testthat::expect_equal(cellValue(r$main, 1, "ss"), 66.40238, tolerance = 1e-6)
    testthat::expect_equal(cellValue(r$main, 2, "ss"), 43.92605, tolerance = 1e-6)
    testthat::expect_equal(cellValue(r$main, 3, "ss"), 1.588235, tolerance = 1e-6)
})

testthat::test_that("ANOVA: type 2 sums of squares", {
    # GIVEN a 2 x 2 design with unequal cell sizes
    # WHEN the ANOVA uses type 2 sums of squares
    r <- jmv::ANOVA(twoWay, dep = "score", factors = c("a", "b"), ss = "2")

    # THEN each main effect is adjusted for the other, but not for a:b
    #   Reference: UNIANOVA score BY a b /METHOD=SSTYPE(2) /DESIGN=a b a*b in SPSS 31
    testthat::expect_equal(cellValue(r$main, 1, "ss"), 69.46891, tolerance = 1e-6)
    testthat::expect_equal(cellValue(r$main, 2, "ss"), 43.92605, tolerance = 1e-6)
    testthat::expect_equal(cellValue(r$main, 3, "ss"), 1.588235, tolerance = 1e-6)
})

testthat::test_that("ANOVA: type 3 sums of squares", {
    # GIVEN a 2 x 2 design with unequal cell sizes
    # WHEN the ANOVA uses type 3 sums of squares (the default)
    r <- jmv::ANOVA(twoWay, dep = "score", factors = c("a", "b"))

    # THEN each term is adjusted for all the others
    #   Reference: UNIANOVA score BY a b /METHOD=SSTYPE(3) /DESIGN=a b a*b in SPSS 31
    testthat::expect_equal(cellValue(r$main, 1, "ss"), 63.70588, tolerance = 1e-6)
    testthat::expect_equal(cellValue(r$main, 2, "ss"), 39.70588, tolerance = 1e-6)
    testthat::expect_equal(cellValue(r$main, 3, "ss"), 1.588235, tolerance = 1e-6)

    # AND the residuals are the same for every type: 11 on 8 df
    testthat::expect_equal(cellValue(r$main, 4, "ss"), 11, tolerance = 1e-6)
    testthat::expect_equal(cellValue(r$main, 4, "df"), 8)
})

testthat::test_that("ANOVA: eta squared and omega squared", {
    # GIVEN three groups of three, four and five
    # WHEN eta squared and omega squared are requested
    r <- jmv::ANOVA(threeGroups, dep = "score", factors = "group", effectSize = c("eta", "omega"))

    # THEN eta squared is the between SS over the total SS
    #   eta squared = 69 / (69 + 38) = 0.6448598
    testthat::expect_equal(cellValue(r$main, "group", "etaSq"), 0.6448598, tolerance = 1e-6)

    # AND omega squared corrects it for the error variance
    #   omega squared = (69 - 2 * 38/9) / (107 + 38/9) = 0.5444555
    testthat::expect_equal(cellValue(r$main, "group", "omegaSq"), 0.5444555, tolerance = 1e-6)
})

testthat::test_that("ANOVA: partial eta squared", {
    # GIVEN a 2 x 2 design with unequal cell sizes
    # WHEN partial eta squared is requested
    r <- jmv::ANOVA(twoWay, dep = "score", factors = c("a", "b"), effectSize = "partEta")

    # THEN each term's SS is divided by itself plus the residual SS
    #   a:   63.70588 / (63.70588 + 11) = 0.8527559
    #   b:   39.70588 / (39.70588 + 11) = 0.7830626
    #   a:b: 1.588235 / (1.588235 + 11) = 0.1261682
    #   Reference: UNIANOVA score BY a b /PRINT=ETASQ /DESIGN=a b a*b in SPSS 31
    testthat::expect_equal(cellValue(r$main, 1, "etaSqP"), 0.8527559, tolerance = 1e-6)
    testthat::expect_equal(cellValue(r$main, 2, "etaSqP"), 0.7830626, tolerance = 1e-6)
    testthat::expect_equal(cellValue(r$main, 3, "etaSqP"), 0.1261682, tolerance = 1e-6)
})

testthat::test_that("ANOVA: Levene's test", {
    # GIVEN three groups of three, four and five
    # WHEN Levene's test is requested
    r <- jmv::ANOVA(threeGroups, dep = "score", factors = "group", homo = TRUE)

    # THEN F is the ANOVA F of the absolute residuals
    #   a: 2, 0, 2 (mean 4/3); b: 2, 1, 1, 2 (mean 1.5); c: 3, 1, 0, 1, 3 (mean 1.6)
    #   between SS 0.1333333 on 2 df, within SS 10.86667 on 9 df
    #   F = (0.1333333 / 2) / (10.86667 / 9) = 0.05521472
    testthat::expect_equal(cellValue(r$assump$homo, 1, "F"), 0.05521472, tolerance = 1e-6)
    testthat::expect_equal(cellValue(r$assump$homo, 1, "df1"), 2)
    testthat::expect_equal(cellValue(r$assump$homo, 1, "df2"), 9)

    # AND p matches SPSS's Levene's test based on the mean
    #   Reference: UNIANOVA score BY group /PRINT=HOMOGENEITY in SPSS 31
    testthat::expect_equal(cellValue(r$assump$homo, 1, "p"), 0.9465999, tolerance = 1e-6)
})

testthat::test_that("ANOVA: Shapiro-Wilk test of the residuals", {
    # GIVEN three groups of three, four and five
    # WHEN the normality test is requested
    r <- jmv::ANOVA(threeGroups, dep = "score", factors = "group", norm = TRUE)

    # THEN it tests the residuals from each group's mean
    #   Reference: shapiro.test(c(-2, 0, 2, -2, -1, 1, 2, -3, -1, 0, 1, 3)) in R 4.6.0
    testthat::expect_equal(cellValue(r$assump$norm, 1, "s[sw]"), 0.9650165, tolerance = 1e-6)
    testthat::expect_equal(cellValue(r$assump$norm, 1, "p[sw]"), 0.852287, tolerance = 1e-6)
})

testthat::test_that("ANOVA: deviation contrasts", {
    # GIVEN three groups with means 4, 7 and 10
    # WHEN deviation contrasts are requested
    r <- jmv::ANOVA(threeGroups, dep = "score", factors = "group", contrasts = list(list(var = "group", type = "deviation")))

    # THEN each level but the first is compared to the mean of the means, 7
    #   b: 7 - 7 = 0; c: 10 - 7 = 3
    #   Reference: UNIANOVA score BY group /CONTRAST(group)=DEVIATION(1) in SPSS 31
    testthat::expect_equal(cellValue(r$contrasts[[1]], 1, "est"), 0, tolerance = 1e-6)
    testthat::expect_equal(cellValue(r$contrasts[[1]], 2, "est"), 3, tolerance = 1e-6)
    testthat::expect_equal(cellValue(r$contrasts[[1]], 1, "se"), 0.8481401, tolerance = 1e-6)
    testthat::expect_equal(cellValue(r$contrasts[[1]], 2, "se"), 0.8055875, tolerance = 1e-6)
    testthat::expect_equal(cellValue(r$contrasts[[1]], 2, "p"), 0.004741290, tolerance = 1e-6)
})

testthat::test_that("ANOVA: simple contrasts", {
    # GIVEN three groups with means 4, 7 and 10
    # WHEN simple contrasts are requested
    r <- jmv::ANOVA(threeGroups, dep = "score", factors = "group", contrasts = list(list(var = "group", type = "simple")))

    # THEN each level is compared to the first
    #   b - a = 3; c - a = 6
    #   Reference: UNIANOVA score BY group /CONTRAST(group)=SIMPLE(1) in SPSS 31
    testthat::expect_equal(cellValue(r$contrasts[[1]], 1, "est"), 3, tolerance = 1e-6)
    testthat::expect_equal(cellValue(r$contrasts[[1]], 2, "est"), 6, tolerance = 1e-6)
    testthat::expect_equal(cellValue(r$contrasts[[1]], 1, "se"), 1.569383, tolerance = 1e-6)
    testthat::expect_equal(cellValue(r$contrasts[[1]], 2, "p"), 0.003118158, tolerance = 1e-6)
})

testthat::test_that("ANOVA: simple contrasts against the last level", {
    # GIVEN three groups with means 4, 7 and 10
    # WHEN simple contrasts against the last level are requested
    r <- jmv::ANOVA(threeGroups, dep = "score", factors = "group", contrasts = list(list(var = "group", type = "simple_k")))

    # THEN each level is compared to the last
    #   a - c = -6; b - c = -3
    #   Reference: UNIANOVA score BY group /CONTRAST(group)=SIMPLE in SPSS 31
    testthat::expect_equal(cellValue(r$contrasts[[1]], 1, "est"), -6, tolerance = 1e-6)
    testthat::expect_equal(cellValue(r$contrasts[[1]], 2, "est"), -3, tolerance = 1e-6)
    testthat::expect_equal(cellValue(r$contrasts[[1]], 2, "se"), 1.378405, tolerance = 1e-6)
    testthat::expect_equal(cellValue(r$contrasts[[1]], 2, "p"), 0.05750812, tolerance = 1e-6)
})

testthat::test_that("ANOVA: difference contrasts", {
    # GIVEN three groups with means 4, 7 and 10
    # WHEN difference contrasts are requested
    r <- jmv::ANOVA(threeGroups, dep = "score", factors = "group", contrasts = list(list(var = "group", type = "difference")))

    # THEN each level is compared to the mean of the levels before it
    #   b - a = 3; c - (4 + 7) / 2 = 4.5
    #   Reference: UNIANOVA score BY group /CONTRAST(group)=DIFFERENCE in SPSS 31
    testthat::expect_equal(cellValue(r$contrasts[[1]], 1, "est"), 3, tolerance = 1e-6)
    testthat::expect_equal(cellValue(r$contrasts[[1]], 2, "est"), 4.5, tolerance = 1e-6)
    testthat::expect_equal(cellValue(r$contrasts[[1]], 2, "se"), 1.208381, tolerance = 1e-6)
    testthat::expect_equal(cellValue(r$contrasts[[1]], 2, "p"), 0.004741290, tolerance = 1e-6)
})

testthat::test_that("ANOVA: Helmert contrasts", {
    # GIVEN three groups with means 4, 7 and 10
    # WHEN Helmert contrasts are requested
    r <- jmv::ANOVA(threeGroups, dep = "score", factors = "group", contrasts = list(list(var = "group", type = "helmert")))

    # THEN each level is compared to the mean of the levels after it
    #   a - (7 + 10) / 2 = -4.5; b - c = -3
    #   Reference: UNIANOVA score BY group /CONTRAST(group)=HELMERT in SPSS 31
    testthat::expect_equal(cellValue(r$contrasts[[1]], 1, "est"), -4.5, tolerance = 1e-6)
    testthat::expect_equal(cellValue(r$contrasts[[1]], 2, "est"), -3, tolerance = 1e-6)
    testthat::expect_equal(cellValue(r$contrasts[[1]], 1, "se"), 1.372009, tolerance = 1e-6)
    testthat::expect_equal(cellValue(r$contrasts[[1]], 1, "p"), 0.009531355, tolerance = 1e-6)
})

testthat::test_that("ANOVA: repeated contrasts", {
    # GIVEN three groups with means 4, 7 and 10
    # WHEN repeated contrasts are requested
    r <- jmv::ANOVA(threeGroups, dep = "score", factors = "group", contrasts = list(list(var = "group", type = "repeated")))

    # THEN each level is compared to the next
    #   a - b = -3; b - c = -3
    #   Reference: UNIANOVA score BY group /CONTRAST(group)=REPEATED in SPSS 31
    testthat::expect_equal(cellValue(r$contrasts[[1]], 1, "est"), -3, tolerance = 1e-6)
    testthat::expect_equal(cellValue(r$contrasts[[1]], 2, "est"), -3, tolerance = 1e-6)
    testthat::expect_equal(cellValue(r$contrasts[[1]], 1, "se"), 1.569383, tolerance = 1e-6)
    testthat::expect_equal(cellValue(r$contrasts[[1]], 1, "p"), 0.08823828, tolerance = 1e-6)
})

testthat::test_that("ANOVA: polynomial contrasts", {
    # GIVEN three groups with means 4, 7 and 10, rising evenly
    # WHEN polynomial contrasts are requested
    r <- jmv::ANOVA(threeGroups, dep = "score", factors = "group", contrasts = list(list(var = "group", type = "polynomial")))

    # THEN the linear contrast uses the orthonormal weights -1, 0, 1 over sqrt(2)
    #   (10 - 4) / sqrt(2) = 4.242641
    #   Reference: UNIANOVA score BY group /CONTRAST(group)=POLYNOMIAL in SPSS 31
    testthat::expect_equal(cellValue(r$contrasts[[1]], "linear", "est"), 4.242641, tolerance = 1e-6)
    testthat::expect_equal(cellValue(r$contrasts[[1]], "linear", "se"), 1.061097, tolerance = 1e-6)
    testthat::expect_equal(cellValue(r$contrasts[[1]], "linear", "p"), 0.003118158, tolerance = 1e-6)

    # AND the quadratic contrast is 0, as the means lie on a line
    testthat::expect_equal(cellValue(r$contrasts[[1]], "quadratic", "est"), 0, tolerance = 1e-6)
})

testthat::test_that("ANOVA: post hoc differences without correction", {
    # GIVEN three groups with means 4, 7 and 10
    # WHEN post hoc tests without correction are requested
    r <- jmv::ANOVA(threeGroups, dep = "score", factors = "group", postHoc = ~group, postHocCorr = "none")

    # THEN a - b is -3, with se sqrt(38/9 * (1/3 + 1/4)) = 1.569383
    testthat::expect_equal(cellValue(r$postHoc[[1]], 1, "md"), -3, tolerance = 1e-6)
    testthat::expect_equal(cellValue(r$postHoc[[1]], 1, "se"), 1.569383, tolerance = 1e-6)

    # AND t is md / se on the residual df
    #   t = -3 / 1.569383 = -1.911579
    testthat::expect_equal(cellValue(r$postHoc[[1]], 1, "t"), -1.911579, tolerance = 1e-6)
    testthat::expect_equal(cellValue(r$postHoc[[1]], 1, "df"), 9)

    # AND p is two-sided
    #   Reference: 2 * pt(-1.911579, 9) in R 4.6.0
    testthat::expect_equal(cellValue(r$postHoc[[1]], 1, "pnone"), 0.08823828, tolerance = 1e-6)
})

testthat::test_that("ANOVA: Tukey post hoc p", {
    # GIVEN three groups of three, four and five
    # WHEN Tukey post hoc tests are requested (the default)
    r <- jmv::ANOVA(threeGroups, dep = "score", factors = "group", postHoc = ~group)

    # THEN p follows the Tukey-Kramer test
    #   Reference: UNIANOVA score BY group /POSTHOC=group(TUKEY) in SPSS 31
    testthat::expect_equal(cellValue(r$postHoc[[1]], 1, "ptukey"), 0.1908643, tolerance = 1e-6)
    testthat::expect_equal(cellValue(r$postHoc[[1]], 2, "ptukey"), 0.007880875, tolerance = 1e-6)
    testthat::expect_equal(cellValue(r$postHoc[[1]], 3, "ptukey"), 0.1290901, tolerance = 1e-6)
})

testthat::test_that("ANOVA: Scheffe post hoc p", {
    # GIVEN three groups of three, four and five
    # WHEN Scheffe post hoc tests are requested
    r <- jmv::ANOVA(threeGroups, dep = "score", factors = "group", postHoc = ~group, postHocCorr = "scheffe")

    # THEN p follows Scheffe's test
    #   Reference: UNIANOVA score BY group /POSTHOC=group(SCHEFFE) in SPSS 31
    testthat::expect_equal(cellValue(r$postHoc[[1]], 1, "pscheffe"), 0.2157969, tolerance = 1e-6)
    testthat::expect_equal(cellValue(r$postHoc[[1]], 2, "pscheffe"), 0.01010160, tolerance = 1e-6)
    testthat::expect_equal(cellValue(r$postHoc[[1]], 3, "pscheffe"), 0.1491421, tolerance = 1e-6)
})

testthat::test_that("ANOVA: Bonferroni post hoc p", {
    # GIVEN three groups of three, four and five
    # WHEN Bonferroni post hoc tests are requested
    r <- jmv::ANOVA(threeGroups, dep = "score", factors = "group", postHoc = ~group, postHocCorr = "bonf")

    # THEN p is the uncorrected p times the 3 comparisons
    #   3 * 0.08823828 = 0.2647148
    #   3 * 0.003118158 = 0.009354474
    testthat::expect_equal(cellValue(r$postHoc[[1]], 1, "pbonferroni"), 0.2647148, tolerance = 1e-6)
    testthat::expect_equal(cellValue(r$postHoc[[1]], 2, "pbonferroni"), 0.009354474, tolerance = 1e-6)
})

testthat::test_that("ANOVA: Holm post hoc p", {
    # GIVEN three groups of three, four and five
    # WHEN Holm post hoc tests are requested
    r <- jmv::ANOVA(threeGroups, dep = "score", factors = "group", postHoc = ~group, postHocCorr = "holm")

    # THEN the uncorrected p's, smallest first, are multiplied by 3, 2 and 1,
    # and never fall below the one before
    #   a - c: 3 * 0.003118158 = 0.009354474
    #   b - c: 2 * 0.05750812  = 0.1150162
    #   a - b: 1 * 0.08823828, raised to 0.1150162
    testthat::expect_equal(cellValue(r$postHoc[[1]], 1, "pholm"), 0.1150162, tolerance = 1e-6)
    testthat::expect_equal(cellValue(r$postHoc[[1]], 2, "pholm"), 0.009354474, tolerance = 1e-6)
    testthat::expect_equal(cellValue(r$postHoc[[1]], 3, "pholm"), 0.1150162, tolerance = 1e-6)
})

testthat::test_that("ANOVA: post hoc Cohen's d and its confidence interval", {
    # GIVEN three groups of three, four and five
    # WHEN Cohen's d and its 95% CI are requested for the post hoc tests
    r <- jmv::ANOVA(threeGroups, dep = "score", factors = "group", postHoc = ~group, postHocES = "d", postHocEsCi = TRUE)

    # THEN d is the difference over the residual SD
    #   d = -3 / sqrt(38/9) = -1.459993
    testthat::expect_equal(cellValue(r$postHoc[[1]], 1, "d"), -1.459993, tolerance = 1e-6)

    # AND its CI allows for the uncertainty in the SD on 9 df
    #   se(d) = sqrt((1.569383 / sqrt(38/9))^2 + 1.459993^2 / (2 * 9)) = 0.8377081
    #   d +/- qt(0.975, 9) * 0.8377081
    testthat::expect_equal(cellValue(r$postHoc[[1]], 1, "dlower"), -3.355020, tolerance = 1e-6)
    testthat::expect_equal(cellValue(r$postHoc[[1]], 1, "dupper"), 0.4350339, tolerance = 1e-6)
})

testthat::test_that("ANOVA: post hoc Cohen's d confidence interval at another width", {
    # GIVEN three groups of three, four and five
    # WHEN Cohen's d and its 90% CI are requested for the post hoc tests
    r <- jmv::ANOVA(threeGroups, dep = "score", factors = "group", postHoc = ~group, postHocES = "d", postHocEsCi = TRUE, postHocEsCiWidth = 90)

    # THEN the CI is d +/- qt(0.95, 9) * 0.8377081
    testthat::expect_equal(cellValue(r$postHoc[[1]], 1, "dlower"), -2.995606, tolerance = 1e-6)
    testthat::expect_equal(cellValue(r$postHoc[[1]], 1, "dupper"), 0.07562024, tolerance = 1e-6)
})

testthat::test_that("ANOVA: estimated marginal means", {
    # GIVEN three groups of three, four and five
    # WHEN the marginal means of group are requested
    r <- jmv::ANOVA(threeGroups, dep = "score", factors = "group", emMeans = ~group, emmTables = TRUE)
    table <- r$emm[[1]]$emmTable

    # THEN each is the group's mean, with se sqrt(38/9 / n)
    #   a: 4, sqrt(38/9 / 3) = 1.186342
    testthat::expect_equal(cellValue(table, 1, "mean"), 4, tolerance = 1e-6)
    testthat::expect_equal(cellValue(table, 1, "se"), 1.186342, tolerance = 1e-6)

    # AND the CI is the mean +/- qt(0.975, 9) * se
    #   Reference: UNIANOVA score BY group /EMMEANS=TABLES(group) in SPSS 31
    testthat::expect_equal(cellValue(table, 1, "lower"), 1.316308, tolerance = 1e-6)
    testthat::expect_equal(cellValue(table, 1, "upper"), 6.683692, tolerance = 1e-6)
})

testthat::test_that("ANOVA: estimated marginal means at another CI width", {
    # GIVEN three groups of three, four and five
    # WHEN the marginal means of group are requested with a 90% CI
    r <- jmv::ANOVA(threeGroups, dep = "score", factors = "group", emMeans = ~group, emmTables = TRUE, ciWidthEmm = 90)

    # THEN the CI is 4 +/- qt(0.95, 9) * 1.186342
    testthat::expect_equal(cellValue(r$emm[[1]]$emmTable, 1, "lower"), 1.825301, tolerance = 1e-6)
    testthat::expect_equal(cellValue(r$emm[[1]]$emmTable, 1, "upper"), 6.174699, tolerance = 1e-6)
})

testthat::test_that("ANOVA: marginal means weigh each cell equally by default", {
    # GIVEN a 2 x 2 design with unequal cell sizes
    # WHEN the marginal means of a are requested
    r <- jmv::ANOVA(twoWay, dep = "score", factors = c("a", "b"), emMeans = ~a, emmTables = TRUE)

    # THEN each is the mean of its cell means
    #   a1: (2 + 5) / 2 = 3.5; a2: (6 + 10.5) / 2 = 8.25
    #   Reference: UNIANOVA score BY a b /EMMEANS=TABLES(a) in SPSS 31
    testthat::expect_equal(cellValue(r$emm[[1]]$emmTable, 1, "mean"), 3.5, tolerance = 1e-6)
    testthat::expect_equal(cellValue(r$emm[[1]]$emmTable, 2, "mean"), 8.25, tolerance = 1e-6)
    testthat::expect_equal(cellValue(r$emm[[1]]$emmTable, 1, "se"), 0.5352180, tolerance = 1e-6)
})

testthat::test_that("ANOVA: marginal means weighted by cell size", {
    # GIVEN a 2 x 2 design with unequal cell sizes
    # WHEN the marginal means of a are requested, weighted by cell size
    r <- jmv::ANOVA(twoWay, dep = "score", factors = c("a", "b"), emMeans = ~a, emmTables = TRUE, emmWeights = FALSE)

    # THEN each is the mean of its observations
    #   a1: (1 + 3 + 4 + 5 + 6) / 5 = 3.8; a2: 60 / 7 = 8.571429
    testthat::expect_equal(cellValue(r$emm[[1]]$emmTable, 1, "mean"), 3.8, tolerance = 1e-6)
    testthat::expect_equal(cellValue(r$emm[[1]]$emmTable, 2, "mean"), 8.571429, tolerance = 1e-6)

    # AND its se is sqrt(11/8 / 5) = 0.5244044
    testthat::expect_equal(cellValue(r$emm[[1]]$emmTable, 1, "se"), 0.5244044, tolerance = 1e-6)
})

# Output shape

testthat::test_that("ANOVA: one row per model term, then the residuals", {
    # GIVEN a 2 x 2 design
    # WHEN the full factorial model is run
    r <- jmv::ANOVA(twoWay, dep = "score", factors = c("a", "b"))

    # THEN the rows are a, b, a:b and the residuals
    testthat::expect_equal(r$main$asDF$name, c("a", "b", "a:b", "Residuals"))
})

testthat::test_that("ANOVA: only the model terms chosen", {
    # GIVEN a 2 x 2 design
    # WHEN the model has the main effects only
    r <- jmv::ANOVA(twoWay, dep = "score", factors = c("a", "b"), modelTerms = list("a", "b"))

    # THEN there is no a:b row
    testthat::expect_equal(r$main$asDF$name, c("a", "b", "Residuals"))
})

testthat::test_that("ANOVA: post hoc tests for an interaction compare every pair of cells", {
    # GIVEN a 2 x 2 design
    # WHEN post hoc tests are requested for a:b
    r <- jmv::ANOVA(twoWay, dep = "score", factors = c("a", "b"), postHoc = list(c("a", "b")))

    # THEN there are 4 * 3 / 2 = 6 comparisons
    testthat::expect_equal(nrow(r$postHoc[[1]]$asDF), 6)
})

testthat::test_that("ANOVA: post hoc Cohen's d follows the direction of reversed comparisons", {
    # GIVEN a 2 x 2 design with cell means a1:b1 = 2, a1:b2 = 8, a2:b1 = 5, a2:b2 = 3
    # and a residual SD of 1
    data <- data.frame(
        a = factor(rep(c("a1", "a2"), each = 6)),
        b = factor(rep(rep(c("b1", "b2"), each = 3), 2)),
        y = c(1, 3, 2, 8, 7, 9, 5, 4, 6, 3, 2, 4)
    )

    # WHEN Cohen's d is requested for the post hoc tests on the interaction
    r <- jmv::ANOVA(data, dep = "y", factors = c("a", "b"), postHoc = list(c("a", "b")), postHocES = "d")

    # THEN the comparison shown as a1:b2 - a2:b1 has md 8 - 5 = 3 and d = 3 / 1
    table <- r$postHoc[[1]]$asDF
    row <- table[table$a1 == "a1" & table$b1 == "b2" & table$a2 == "a2" & table$b2 == "b1", ]
    testthat::expect_equal(row$md, 3)
    testthat::expect_equal(row$d, 3)
})

# Data handling

testthat::test_that("ANOVA: rows missing the dependent variable or a factor are left out", {
    # GIVEN three groups plus a row missing its score and a row missing its group
    data <- rbind(threeGroups, data.frame(score = c(NA, 20), group = factor(c("a", NA))))

    # WHEN the ANOVA is run
    r <- jmv::ANOVA(data, dep = "score", factors = "group")

    # THEN the residual df is still 12 - 3 = 9
    testthat::expect_equal(cellValue(r$main, "", "df"), 9)
})

testthat::test_that("ANOVA: the order of the factor's levels orders the post hoc comparisons", {
    # GIVEN three groups, with c as the first level
    data <- threeGroups
    data$group <- factor(data$group, levels = c("c", "b", "a"))

    # WHEN post hoc tests are requested
    r <- jmv::ANOVA(data, dep = "score", factors = "group", postHoc = ~group)

    # THEN the first comparison is c - b = 10 - 7 = 3
    testthat::expect_equal(cellValue(r$postHoc[[1]], 1, "group1"), "c")
    testthat::expect_equal(cellValue(r$postHoc[[1]], 1, "md"), 3, tolerance = 1e-6)
})

testthat::test_that("ANOVA: names with spaces and other scripts", {
    # GIVEN three groups, in variables and levels with spaces and non-Latin letters
    data <- data.frame(
        `my scöre ツ` = threeGroups$score,
        `the gröup ш` = factor(rep(c("a 月", "b 月", "c 月"), c(3, 4, 5))),
        check.names = FALSE
    )

    # WHEN the ANOVA is run with contrasts
    r <- jmv::ANOVA(
        data, dep = "my scöre ツ", factors = "the gröup ш",
        contrasts = list(list(var = "the gröup ш", type = "simple"))
    )

    # THEN F is the same as with plain names
    testthat::expect_equal(cellValue(r$main, "the gröup ш", "F"), 8.171053, tolerance = 1e-6)

    # AND so is the contrast c - a
    testthat::expect_equal(cellValue(r$contrasts[[1]], 2, "est"), 6, tolerance = 1e-6)
})

# Rejections and notices

testthat::test_that("ANOVA: rejects a model that fits perfectly", {
    # GIVEN a factor with a level for every row
    data <- data.frame(score = c(90, 87, 75, 60, 35, 50, 65, 70), group = factor(1:8))

    # WHEN the ANOVA is run
    # THEN it is rejected
    testthat::expect_error(jmv::ANOVA(data, dep = "score", factors = "group"), "perfect fit")
})

testthat::test_that("ANOVA: rejects a dependent variable with one value", {
    # GIVEN a score that is always 1
    data <- data.frame(score = rep(1, 7), group = factor(c(1, 2, 1, 2, 1, 2, 1)))

    # WHEN the ANOVA is run
    # THEN it is rejected
    testthat::expect_error(
        jmv::ANOVA(data, dep = "score", factors = "group"),
        "Dependent variable 'score' contains only one unique value",
        fixed = TRUE
    )
})

testthat::test_that("ANOVA: rejects data with no complete rows", {
    # GIVEN a factor that is always missing
    data <- data.frame(score = 1:7, group = factor(rep(NA, 7)))

    # WHEN the ANOVA is run
    # THEN it is rejected
    testthat::expect_error(
        jmv::ANOVA(data, dep = "score", factors = "group"),
        "The dataset contains 0 rows",
        fixed = TRUE
    )
})

testthat::test_that("ANOVA: rejects infinite values", {
    # GIVEN a score with an infinite value
    data <- data.frame(score = c(1:6, Inf), group = factor(rep(1:2, length.out = 7)))

    # WHEN the ANOVA is run
    # THEN it is rejected
    testthat::expect_error(
        jmv::ANOVA(data, dep = "score", factors = "group"),
        "Dependent variable 'score' contains infinite values",
        fixed = TRUE
    )
})

testthat::test_that("ANOVA: rejects a factor with one level", {
    # GIVEN a factor whose rows are all a
    data <- data.frame(score = c(1, 2, 3), group = factor(c("a", "a", "a")))

    # WHEN the ANOVA is run
    # THEN it is rejected
    testthat::expect_error(
        jmv::ANOVA(data, dep = "score", factors = "group"),
        "Factor 'group' contains only a single level",
        fixed = TRUE
    )
})

testthat::test_that("ANOVA: rejects a factor with an empty level", {
    # GIVEN three groups, where no row is in b
    data <- threeGroups[threeGroups$group != "b", ]

    # WHEN the ANOVA is run
    # THEN it is rejected
    testthat::expect_error(
        jmv::ANOVA(data, dep = "score", factors = "group"),
        "Factor 'group' contains levels with no observations: 'b'",
        fixed = TRUE
    )
})

testthat::test_that("ANOVA: post hoc tests with an empty interaction cell", {
    # GIVEN a 2 x 2 design where cell a2:b2 has no observations, with cell
    # means a1:b1 = 2 and a2:b1 = 5 and a residual SD of 1
    data <- data.frame(
        a = factor(c("a1", "a1", "a1", "a2", "a2", "a2", "a1", "a1", "a1"), levels = c("a1", "a2")),
        b = factor(c("b1", "b1", "b1", "b1", "b1", "b1", "b2", "b2", "b2"), levels = c("b1", "b2")),
        y = c(1, 3, 2, 5, 4, 6, 8, 7, 9)
    )

    # WHEN post hoc tests with Cohen's d are requested on the interaction
    r <- jmv::ANOVA(data, dep = "y", factors = c("a", "b"), postHoc = list(c("a", "b")), postHocES = "d")

    # THEN the estimable comparison a1:b1 - a2:b1 has md -3 and d = -3 / 1
    table <- r$postHoc[[1]]$asDF
    row <- table[table$a1 == "a1" & table$b1 == "b1" & table$a2 == "a2" & table$b2 == "b1", ]
    testthat::expect_equal(row$md, -3)
    testthat::expect_equal(row$d, -3)
})

# Plots

testthat::test_that("ANOVA: draws the marginal means plot", {
    # GIVEN three groups
    # WHEN the marginal means plot of group is requested
    r <- jmv::ANOVA(threeGroups, dep = "score", factors = "group", emMeans = ~group)

    # THEN it renders
    expectRenders(r$emm[[1]]$emmPlot)
})

testthat::test_that("ANOVA: draws the Q-Q plot", {
    # GIVEN three groups
    # WHEN the Q-Q plot is requested
    r <- jmv::ANOVA(threeGroups, dep = "score", factors = "group", qq = TRUE)

    # THEN it renders
    expectRenders(r$assump$qq)
})
