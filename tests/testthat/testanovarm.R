# A mixed design used throughout this file: time (t1, t2, t3) within
# subjects, and group g between subjects, with 3 and 4 subjects:
#   g a: t1 2, 4, 3      t2 3, 6, 4      t3 9, 7, 5       means 3, 4.333, 7
#   g b: t1 5, 6, 4, 7   t2 9, 8, 7, 12  t3 15, 10, 9, 20 means 5.5, 9, 13.5
# The marginal means of time weigh the two groups equally:
#   t1 (3 + 5.5) / 2 = 4.25, t2 (4.333 + 9) / 2 = 6.667, t3 (7 + 13.5) / 2 = 10.25
# The scores at t3 spread out much more than at t1 and t2, so sphericity
# doesn't hold (Mauchly's p = 0.0195).
mixed <- data.frame(
    g = factor(rep(c("a", "b"), c(3, 4))),
    t1 = c(2, 4, 3, 5, 6, 4, 7),
    t2 = c(3, 6, 4, 9, 8, 7, 12),
    t3 = c(9, 7, 5, 15, 10, 9, 20)
)

runMixed <- function(data = mixed, ...) {
    jmv::anovaRM(
        data = data,
        rm = list(list(label = "time", levels = c("t1", "t2", "t3"))),
        rmCells = list(
            list(measure = "t1", cell = "t1"),
            list(measure = "t2", cell = "t2"),
            list(measure = "t3", cell = "t3")
        ),
        bs = "g",
        rmTerms = list("time"),
        bsTerms = list("g"),
        ...
    )
}

# Two within subjects factors, r1 (a, b) x r2 (A, B, C), measured on 6
# subjects, of whom the first 2 are in group a and the other 4 in group b
twoWithin <- data.frame(
    g = factor(rep(c("a", "b"), c(2, 4))),
    aA = c(3, 4, 2, 5, 3, 4), aB = c(5, 4, 5, 7, 6, 5), aC = c(6, 7, 5, 9, 6, 8),
    bA = c(4, 6, 3, 5, 5, 6), bB = c(7, 6, 8, 9, 6, 9), bC = c(9, 10, 8, 12, 11, 10)
)

runTwoWithin <- function(...) {
    jmv::anovaRM(
        data = twoWithin,
        rm = list(list(label = "r1", levels = c("a", "b")), list(label = "r2", levels = c("A", "B", "C"))),
        rmCells = list(
            list(measure = "aA", cell = c("a", "A")), list(measure = "aB", cell = c("a", "B")),
            list(measure = "aC", cell = c("a", "C")), list(measure = "bA", cell = c("b", "A")),
            list(measure = "bB", cell = c("b", "B")), list(measure = "bC", cell = c("b", "C"))
        ),
        ...
    )
}

# Statistics

testthat::test_that("anovaRM: within subjects effects", {
    # GIVEN the mixed design
    # WHEN the RM ANOVA is run
    r <- runMixed()

    # THEN time, time x g and the residuals have SPSS's SS, df, F and p
    #   Reference: GLM t1 t2 t3 BY g /WSFACTOR=time 3 in SPSS 31
    testthat::expect_equal(cellValue(r$rmTable, 1, "ss[none]"), 124.98413, tolerance = 1e-6)
    testthat::expect_equal(cellValue(r$rmTable, 1, "df[none]"), 2)
    testthat::expect_equal(cellValue(r$rmTable, 1, "F[none]"), 15.978084, tolerance = 1e-6)
    testthat::expect_equal(cellValue(r$rmTable, 1, "p[none]"), 0.0007691674, tolerance = 1e-6)
    testthat::expect_equal(cellValue(r$rmTable, 2, "ss[none]"), 13.746032, tolerance = 1e-6)
    testthat::expect_equal(cellValue(r$rmTable, 2, "F[none]"), 1.7573052, tolerance = 1e-6)
    testthat::expect_equal(cellValue(r$rmTable, 2, "p[none]"), 0.2218106, tolerance = 1e-6)
    testthat::expect_equal(cellValue(r$rmTable, 3, "ss[none]"), 39.111111, tolerance = 1e-6)
    testthat::expect_equal(cellValue(r$rmTable, 3, "df[none]"), 10)
})

testthat::test_that("anovaRM: between subjects effects", {
    # GIVEN the mixed design
    # WHEN the RM ANOVA is run
    r <- runMixed()

    # THEN g and the residuals have SPSS's SS, df, F and p
    #   Reference: GLM t1 t2 t3 BY g /WSFACTOR=time 3 in SPSS 31
    testthat::expect_equal(cellValue(r$bsTable, 1, "ss"), 106.73016, tolerance = 1e-6)
    testthat::expect_equal(cellValue(r$bsTable, 1, "df"), 1)
    testthat::expect_equal(cellValue(r$bsTable, 1, "F"), 7.4578527, tolerance = 1e-6)
    testthat::expect_equal(cellValue(r$bsTable, 1, "p"), 0.04123573, tolerance = 1e-6)
    testthat::expect_equal(cellValue(r$bsTable, 2, "ss"), 71.555556, tolerance = 1e-6)
    testthat::expect_equal(cellValue(r$bsTable, 2, "df"), 5)
})

testthat::test_that("anovaRM: Greenhouse-Geisser correction", {
    # GIVEN the mixed design, where sphericity doesn't hold
    # WHEN the Greenhouse-Geisser correction is requested
    r <- runMixed(spherCorr = "GG")

    # THEN the df are multiplied by epsilon = 0.5375631, and p follows
    #   df = 2 * 0.5375631 = 1.075126
    #   Reference: GLM t1 t2 t3 BY g /WSFACTOR=time 3 in SPSS 31
    testthat::expect_equal(cellValue(r$rmTable, 1, "df[GG]"), 1.0751263, tolerance = 1e-6)
    testthat::expect_equal(cellValue(r$rmTable, 1, "p[GG]"), 0.008480372, tolerance = 1e-6)
    testthat::expect_equal(cellValue(r$rmTable, 3, "df[GG]"), 5.3756313, tolerance = 1e-6)
})

testthat::test_that("anovaRM: Huynh-Feldt correction with between subjects groups", {
    # GIVEN the mixed design: N = 7 subjects in g = 2 groups, k = 3 levels,
    # and Greenhouse-Geisser's epsilon e = 0.5375631
    # WHEN the Huynh-Feldt correction is requested
    r <- runMixed(spherCorr = "HF")

    # THEN epsilon uses Lecoutre's (1991) correction of Huynh-Feldt, as
    # afex and car do (SPSS uses the uncorrected formula, which gives 0.704)
    #   ((N - g + 1)(k - 1)e - 2) / ((k - 1)(N - g - (k - 1)e))
    #   = (6 * 2 * 0.5375631 - 2) / (2 * (5 - 2 * 0.5375631)) = 0.5669937
    #   df = 2 * 0.5669937 = 1.133987
    #   p = pf(15.978084, 1.133987, 5.669937, lower.tail = FALSE) = 0.007258233
    testthat::expect_equal(cellValue(r$rmTable, 1, "df[HF]"), 1.1339874, tolerance = 1e-6)
    testthat::expect_equal(cellValue(r$rmTable, 1, "p[HF]"), 0.007258233, tolerance = 1e-6)
})

testthat::test_that("anovaRM: interaction of two within subjects factors", {
    # GIVEN two within subjects factors and no groups
    # WHEN the RM ANOVA is run with both corrections
    r <- runTwoWithin(spherCorr = c("none", "GG", "HF"))

    # THEN r1 x r2 has SPSS's F and p, uncorrected and corrected
    #   Reference: GLM aA aB aC bA bB bC /WSFACTOR=r1 2 r2 3 in SPSS 31
    testthat::expect_equal(cellValue(r$rmTable, 5, "name[none]"), "r1:r2")
    testthat::expect_equal(cellValue(r$rmTable, 5, "F[none]"), 3.3211679, tolerance = 1e-6)
    testthat::expect_equal(cellValue(r$rmTable, 5, "p[none]"), 0.07833009, tolerance = 1e-6)
    testthat::expect_equal(cellValue(r$rmTable, 5, "df[GG]"), 1.2877530, tolerance = 1e-6)
    testthat::expect_equal(cellValue(r$rmTable, 5, "p[GG]"), 0.1111023, tolerance = 1e-6)
    testthat::expect_equal(cellValue(r$rmTable, 5, "df[HF]"), 1.5426016, tolerance = 1e-6)
    testthat::expect_equal(cellValue(r$rmTable, 5, "p[HF]"), 0.09797470, tolerance = 1e-6)
})

testthat::test_that("anovaRM: interactions of two within subjects factors and a group", {
    # GIVEN two within subjects factors and a group of 2 and 4 subjects
    # WHEN the RM ANOVA is run with the Greenhouse-Geisser correction
    r <- runTwoWithin(bs = "g", effectSize = "partEta", spherCorr = c("none", "GG"))

    # THEN r1 x r2 x g has SPSS's SS, F, p and partial eta squared
    #   Reference: GLM aA aB aC bA bB bC BY g /WSFACTOR=r1 2 r2 3 in SPSS 31
    testthat::expect_equal(cellValue(r$rmTable, 8, "name[none]"), "r1:r2:g")
    testthat::expect_equal(cellValue(r$rmTable, 8, "ss[none]"), 0.1111111, tolerance = 1e-6)
    testthat::expect_equal(cellValue(r$rmTable, 8, "F[none]"), 0.05925926, tolerance = 1e-6)
    testthat::expect_equal(cellValue(r$rmTable, 8, "p[none]"), 0.9428721, tolerance = 1e-6)
    testthat::expect_equal(cellValue(r$rmTable, 8, "partEta[none]"), 0.01459854, tolerance = 1e-6)
    testthat::expect_equal(cellValue(r$rmTable, 8, "df[GG]"), 1.2569832, tolerance = 1e-6)
    testthat::expect_equal(cellValue(r$rmTable, 8, "p[GG]"), 0.8676668, tolerance = 1e-6)

    # AND r1 x r2 is now tested against the error left after the group
    testthat::expect_equal(cellValue(r$rmTable, 7, "F[none]"), 2.1925926, tolerance = 1e-6)
    testthat::expect_equal(cellValue(r$rmTable, 7, "p[none]"), 0.1740804, tolerance = 1e-6)
    testthat::expect_equal(cellValue(r$rmTable, 9, "ss[none]"), 7.5)
})

testthat::test_that("anovaRM: Huynh-Feldt correction without between subjects groups", {
    # GIVEN two within subjects factors and no groups, where Lecoutre's
    # correction and the original formula agree
    # WHEN sphericity tests are requested
    r <- runTwoWithin(spherTests = TRUE)

    # THEN r2 and r1 x r2 have SPSS's Mauchly's W and epsilons
    #   Reference: GLM aA aB aC bA bB bC /WSFACTOR=r1 2 r2 3 in SPSS 31
    testthat::expect_equal(cellValue(r$assump$spherTable, 2, "mauch"), 0.5967348, tolerance = 1e-6)
    testthat::expect_equal(cellValue(r$assump$spherTable, 2, "gg"), 0.7126237, tolerance = 1e-6)
    testthat::expect_equal(cellValue(r$assump$spherTable, 2, "hf"), 0.9163549, tolerance = 1e-6)
    testthat::expect_equal(cellValue(r$assump$spherTable, 3, "mauch"), 0.4469071, tolerance = 1e-6)
    testthat::expect_equal(cellValue(r$assump$spherTable, 3, "p"), 0.1997260, tolerance = 1e-6)
    testthat::expect_equal(cellValue(r$assump$spherTable, 3, "hf"), 0.7713008, tolerance = 1e-6)
})

testthat::test_that("anovaRM: Mauchly's test", {
    # GIVEN the mixed design
    # WHEN sphericity tests are requested
    r <- runMixed(spherTests = TRUE)

    # THEN Mauchly's W, p and Greenhouse-Geisser's epsilon match SPSS
    #   Reference: GLM t1 t2 t3 BY g /WSFACTOR=time 3 in SPSS 31
    testthat::expect_equal(cellValue(r$assump$spherTable, 1, "mauch"), 0.1397534, tolerance = 1e-6)
    testthat::expect_equal(cellValue(r$assump$spherTable, 1, "p"), 0.01953100, tolerance = 1e-6)
    testthat::expect_equal(cellValue(r$assump$spherTable, 1, "gg"), 0.5375631, tolerance = 1e-6)
})

testthat::test_that("anovaRM: partial eta squared", {
    # GIVEN the mixed design
    # WHEN partial eta squared is requested
    r <- runMixed(effectSize = "partEta")

    # THEN each effect's SS is divided by itself plus its own error SS
    #   time: 124.98413 / (124.98413 + 39.11111) = 0.7616560
    #   g:    106.73016 / (106.73016 + 71.55556) = 0.5986467
    #   Reference: GLM ... /PRINT=ETASQ in SPSS 31
    testthat::expect_equal(cellValue(r$rmTable, 1, "partEta[none]"), 0.7616560, tolerance = 1e-6)
    testthat::expect_equal(cellValue(r$bsTable, 1, "partEta"), 0.5986467, tolerance = 1e-6)
})

testthat::test_that("anovaRM: generalized eta squared", {
    # GIVEN the mixed design
    # WHEN generalized eta squared is requested
    r <- runMixed(effectSize = "ges")

    # THEN each effect's SS is divided by itself plus both error SS
    #   time:     124.98413 / (124.98413 + 71.55556 + 39.11111) = 0.5303786
    #   time x g: 13.746032 / (13.746032 + 71.55556 + 39.11111) = 0.1104874
    #   g:        106.73016 / (106.73016 + 71.55556 + 39.11111) = 0.4909463
    testthat::expect_equal(cellValue(r$rmTable, 1, "ges[none]"), 0.5303786, tolerance = 1e-6)
    testthat::expect_equal(cellValue(r$rmTable, 2, "ges[none]"), 0.1104874, tolerance = 1e-6)
    testthat::expect_equal(cellValue(r$bsTable, 1, "ges"), 0.4909463, tolerance = 1e-6)
})

testthat::test_that("anovaRM: eta squared counts the subjects error once with several between subjects terms", {
    # GIVEN a 2 (time) x 2 x 2 (between) design with 8 subjects
    data <- data.frame(
        g = factor(rep(c("a", "b"), each = 4)),
        h = factor(rep(c("x", "y"), 4)),
        t1 = c(3, 4, 5, 6, 5, 7, 6, 8),
        t2 = c(5, 5, 8, 7, 8, 9, 9, 12)
    )

    # WHEN eta squared is requested
    r <- jmv::anovaRM(
        data = data,
        rm = list(list(label = "time", levels = c("t1", "t2"))),
        rmCells = list(list(measure = "t1", cell = "t1"), list(measure = "t2", cell = "t2")),
        bs = c("g", "h"),
        rmTerms = list("time"),
        bsTerms = list("g", "h", c("g", "h")),
        effectSize = "eta"
    )

    # THEN the total SS is that of all effects (60.9375) plus the subjects
    # error (15.25) and the time error (1.25), each counted once
    testthat::expect_equal(cellValue(r$bsTable, 1, "eta"), 27.5625 / 77.4375)
    testthat::expect_equal(cellValue(r$rmTable, 1, "eta[none]"), 22.5625 / 77.4375)
})

testthat::test_that("anovaRM: omega squared for within and between subjects effects", {
    # GIVEN a 3 (time) x 2 (between) design with 6 subjects
    data <- data.frame(
        g = factor(rep(c("a", "b"), each = 3)),
        t1 = c(3, 4, 5, 4, 6, 7),
        t2 = c(5, 5, 7, 6, 9, 9),
        t3 = c(6, 7, 8, 8, 10, 12)
    )

    # WHEN omega squared is requested
    r <- runMixed(data, effectSize = "omega")

    # THEN omega squared is (SS - df * MS error) / (SS total + MS subjects),
    # as effectsize::omega_squared() (and JASP), for both tables
    testthat::expect_equal(cellValue(r$rmTable, 1, "omega[none]"), 0.410592, tolerance = 1e-5)
    testthat::expect_equal(cellValue(r$rmTable, 2, "omega[none]"), 0.009681, tolerance = 1e-5)
    testthat::expect_equal(cellValue(r$bsTable, 1, "omega"), 0.190205, tolerance = 1e-5)
})

testthat::test_that("anovaRM: sphericity corrections don't change the effect sizes", {
    # GIVEN the mixed design
    # WHEN effect sizes are requested with every correction
    r <- runMixed(effectSize = c("ges", "eta", "partEta", "omega"), spherCorr = c("none", "GG", "HF"))

    # THEN they are the same in every column
    for (es in c("ges", "eta", "partEta", "omega")) {
        none <- cellValue(r$rmTable, 1, paste0(es, "[none]"))
        testthat::expect_equal(cellValue(r$rmTable, 1, paste0(es, "[GG]")), none)
        testthat::expect_equal(cellValue(r$rmTable, 1, paste0(es, "[HF]")), none)
    }
})

testthat::test_that("anovaRM: Levene's test", {
    # GIVEN the mixed design
    # WHEN Levene's test is requested
    r <- runMixed(leveneTest = TRUE)

    # THEN there is one test per measure, comparing the groups
    #   Reference: GLM ... /PRINT=HOMOGENEITY (Based on Mean) in SPSS 31
    testthat::expect_equal(cellValue(r$assump$leveneTable, 3, "F"), 3.8905775, tolerance = 1e-6)
    testthat::expect_equal(cellValue(r$assump$leveneTable, 3, "df1"), 1)
    testthat::expect_equal(cellValue(r$assump$leveneTable, 3, "df2"), 5)
    testthat::expect_equal(cellValue(r$assump$leveneTable, 3, "p"), 0.1055920, tolerance = 1e-6)
    testthat::expect_equal(cellValue(r$assump$leveneTable, 1, "F"), 0.5714286, tolerance = 1e-6)
})

# Contrasts
#   SPSS's within subjects contrasts give F and p but no estimate; t is the
#   square root of F, and the estimates are worked out from the means above.

testthat::test_that("anovaRM: simple contrasts", {
    # GIVEN the mixed design
    # WHEN simple contrasts on time are requested
    r <- runMixed(contrasts = list(list(var = "time", type = "simple")))
    table <- r$contrasts[[1]]

    # THEN each level is compared with t1
    #   t2 - t1 = 6.667 - 4.25 = 2.416667; t3 - t1 = 10.25 - 4.25 = 6
    #   Reference: GLM ... /WSFACTOR=time 3 Simple(1) in SPSS 31
    testthat::expect_equal(cellValue(table, 1, "est"), 2.416667, tolerance = 1e-6)
    testthat::expect_equal(cellValue(table, 1, "se"), 0.4065437, tolerance = 1e-6)
    testthat::expect_equal(cellValue(table, 1, "p"), 0.001924572, tolerance = 1e-6)
    testthat::expect_equal(cellValue(table, 2, "est"), 6)
    testthat::expect_equal(cellValue(table, 2, "p"), 0.008011580, tolerance = 1e-6)
})

testthat::test_that("anovaRM: repeated contrasts", {
    # GIVEN the mixed design
    # WHEN repeated contrasts on time are requested
    r <- runMixed(contrasts = list(list(var = "time", type = "repeated")))
    table <- r$contrasts[[1]]

    # THEN each level is compared with the next
    #   t1 - t2 = -2.416667; t2 - t3 = 6.667 - 10.25 = -3.583333
    #   Reference: GLM ... /WSFACTOR=time 3 Repeated in SPSS 31
    testthat::expect_equal(cellValue(table, 1, "est"), -2.416667, tolerance = 1e-6)
    testthat::expect_equal(cellValue(table, 2, "est"), -3.583333, tolerance = 1e-6)
    testthat::expect_equal(cellValue(table, 2, "p"), 0.02467107, tolerance = 1e-6)
})

testthat::test_that("anovaRM: deviation contrasts", {
    # GIVEN the mixed design
    # WHEN deviation contrasts on time are requested
    r <- runMixed(contrasts = list(list(var = "time", type = "deviation")))
    table <- r$contrasts[[1]]

    # THEN t2 and t3 are compared with the mean of all three (7.055556)
    #   t2: 6.666667 - 7.055556 = -0.3888889; t3: 10.25 - 7.055556 = 3.194444
    #   Reference: GLM ... /WSFACTOR=time 3 Deviation(3) in SPSS 31 for t2;
    #   t3 against the mean tests the same as t3 against t1 and t2
    testthat::expect_equal(cellValue(table, 1, "est"), -0.3888889, tolerance = 1e-6)
    testthat::expect_equal(cellValue(table, 1, "p"), 0.2721791, tolerance = 1e-6)
    testthat::expect_equal(cellValue(table, 2, "est"), 3.194444, tolerance = 1e-6)
    testthat::expect_equal(cellValue(table, 2, "p"), 0.01258406, tolerance = 1e-6)
})

testthat::test_that("anovaRM: contrasts on a between subjects factor", {
    # GIVEN the mixed design
    # WHEN simple contrasts on g are requested
    r <- runMixed(contrasts = list(list(var = "g", type = "simple")))
    table <- r$contrasts[[1]]

    # THEN b is compared with a, averaged over time
    #   b: (5.5 + 9 + 13.5) / 3 = 9.333333, a: (3 + 4.333 + 7) / 3 = 4.777778
    #   9.333333 - 4.777778 = 4.555556
    #   Reference: GLM ... /CONTRAST(g)=SIMPLE(1) in SPSS 31
    testthat::expect_equal(cellValue(table, 1, "est"), 4.555556, tolerance = 1e-6)
    testthat::expect_equal(cellValue(table, 1, "se"), 1.6681475, tolerance = 1e-6)
    testthat::expect_equal(cellValue(table, 1, "p"), 0.04123573, tolerance = 1e-6)
})

testthat::test_that("anovaRM: simple contrasts against the last level", {
    # GIVEN the mixed design
    # WHEN simple contrasts on g against the last level are requested
    r <- runMixed(contrasts = list(list(var = "g", type = "simple_k")))

    # THEN a is compared with b
    testthat::expect_equal(cellValue(r$contrasts[[1]], 1, "est"), -4.555556, tolerance = 1e-6)
})

# Post hoc tests and marginal means

testthat::test_that("anovaRM: post hoc tests without correction", {
    # GIVEN the mixed design
    # WHEN post hoc tests on time are requested without correction
    r <- runMixed(postHoc = list("time"), postHocCorr = "none")
    table <- r$postHoc[[1]]

    # THEN each pair is compared with its own error term
    #   Reference: GLM ... /EMMEANS=TABLES(time) COMPARE ADJ(LSD) in SPSS 31
    testthat::expect_equal(cellValue(table, 2, "md"), -6)
    testthat::expect_equal(cellValue(table, 2, "se"), 1.4083087, tolerance = 1e-6)
    testthat::expect_equal(cellValue(table, 2, "df"), 5)
    testthat::expect_equal(cellValue(table, 2, "pnone"), 0.008011580, tolerance = 1e-6)
    testthat::expect_equal(cellValue(table, 3, "pnone"), 0.02467107, tolerance = 1e-6)
})

testthat::test_that("anovaRM: Bonferroni post hoc p", {
    # GIVEN the mixed design
    # WHEN Bonferroni post hoc tests are requested
    r <- runMixed(postHoc = list("time"), postHocCorr = "bonf")

    # THEN p is multiplied by the 3 comparisons
    #   Reference: GLM ... /EMMEANS=TABLES(time) COMPARE ADJ(BONFERRONI) in SPSS 31
    testthat::expect_equal(cellValue(r$postHoc[[1]], 1, "pbonferroni"), 0.005773716, tolerance = 1e-6)
    testthat::expect_equal(cellValue(r$postHoc[[1]], 3, "pbonferroni"), 0.07401321, tolerance = 1e-6)
})

testthat::test_that("anovaRM: Holm post hoc p", {
    # GIVEN the mixed design, with uncorrected p 0.001924572, 0.008011580 and
    # 0.02467107
    # WHEN Holm post hoc tests are requested
    r <- runMixed(postHoc = list("time"), postHocCorr = "holm")

    # THEN the smallest p is multiplied by 3, the next by 2, the largest by 1
    testthat::expect_equal(cellValue(r$postHoc[[1]], 1, "pholm"), 3 * 0.001924572, tolerance = 1e-6)
    testthat::expect_equal(cellValue(r$postHoc[[1]], 2, "pholm"), 2 * 0.008011580, tolerance = 1e-6)
    testthat::expect_equal(cellValue(r$postHoc[[1]], 3, "pholm"), 0.02467107, tolerance = 1e-6)
})

testthat::test_that("anovaRM: post hoc tests on an interaction of two within subjects factors", {
    # GIVEN two within subjects factors and no groups
    # WHEN post hoc tests on r1 x r2 are requested
    r <- runTwoWithin(postHoc = list(c("r1", "r2")), postHocCorr = "none")
    table <- r$postHoc[[1]]

    # THEN each pair of cells is a paired t-test of the two measures
    #   aA - bC: Reference: t.test(aA, bC, paired = TRUE) in R 4.6.0
    testthat::expect_equal(cellValue(table, 5, "md"), -6.5)
    testthat::expect_equal(cellValue(table, 5, "se"), 0.3415650, tolerance = 1e-6)
    testthat::expect_equal(cellValue(table, 5, "t"), -19.030051, tolerance = 1e-6)
    testthat::expect_equal(cellValue(table, 5, "pnone"), 7.384825e-06, tolerance = 1e-6)
    #   aA - aB: Reference: t.test(aA, aB, paired = TRUE) in R 4.6.0
    testthat::expect_equal(cellValue(table, 1, "pnone"), 0.01210685, tolerance = 1e-6)
})

testthat::test_that("anovaRM: marginal means of an interaction of two within subjects factors", {
    # GIVEN two within subjects factors and no groups
    # WHEN the marginal means of r1 x r2 are requested
    r <- runTwoWithin(emMeans = ~r1:r2, emmTables = TRUE)
    table <- r$emm[[1]]$emmTable

    # THEN each is the mean of its measure
    #   aA: (3 + 4 + 2 + 5 + 3 + 4) / 6 = 3.5; bC: 60 / 6 = 10
    testthat::expect_equal(cellValue(table, 1, "mean"), 3.5)
    testthat::expect_equal(cellValue(table, 6, "mean"), 10)
})

testthat::test_that("anovaRM: marginal means of a within subjects factor", {
    # GIVEN the mixed design
    # WHEN the marginal means of time are requested
    r <- runMixed(emMeans = ~time, emmTables = TRUE)
    table <- r$emm[[1]]$emmTable

    # THEN they weigh the groups equally, with SPSS's se and CI
    #   Reference: GLM ... /EMMEANS=TABLES(time) in SPSS 31
    testthat::expect_equal(cellValue(table, 3, "mean"), 10.25)
    testthat::expect_equal(cellValue(table, 3, "se"), 1.5745370, tolerance = 1e-6)
    testthat::expect_equal(cellValue(table, 3, "lower"), 6.2025239, tolerance = 1e-6)
    testthat::expect_equal(cellValue(table, 3, "upper"), 14.297476, tolerance = 1e-6)
})

testthat::test_that("anovaRM: marginal means of a between subjects factor", {
    # GIVEN the mixed design
    # WHEN the marginal means of g are requested
    r <- runMixed(emMeans = ~g, emmTables = TRUE)
    table <- r$emm[[1]]$emmTable

    # THEN they are each group's mean over time
    #   a: (3 + 4.333 + 7) / 3 = 4.777778
    #   Reference: GLM ... /EMMEANS=TABLES(g) in SPSS 31
    testthat::expect_equal(cellValue(table, 1, "mean"), 4.777778, tolerance = 1e-6)
    testthat::expect_equal(cellValue(table, 1, "se"), 1.2610010, tolerance = 1e-6)
    testthat::expect_equal(cellValue(table, 2, "mean"), 9.333333, tolerance = 1e-6)
})

testthat::test_that("anovaRM: marginal means of a within x between interaction are the cell means", {
    # GIVEN the mixed design, with unequal group sizes
    # WHEN the marginal means of g x time are requested
    r <- runMixed(emMeans = ~g:time, emmTables = TRUE)
    table <- r$emm[[1]]$emmTable

    # THEN each is the mean of its cell
    testthat::expect_equal(cellValue(table, 1, "mean"), 3)
    testthat::expect_equal(cellValue(table, 2, "mean"), 5.5)
    testthat::expect_equal(cellValue(table, 6, "mean"), 13.5)
})

# Output shape

testthat::test_that("anovaRM: the full model is used when no terms are given", {
    # GIVEN a factor and a group with spaces in their names
    data <- data.frame(
        t1 = c(2, 4, 3, 5, 6, 4, 7),
        t2 = c(3, 6, 4, 9, 8, 7, 12),
        `my group` = factor(rep(c("a", "b"), c(3, 4))),
        check.names = FALSE
    )

    # WHEN the RM ANOVA is run without rmTerms or bsTerms
    r <- jmv::anovaRM(
        data = data,
        rm = list(list(label = "my time", levels = c("t1", "t2"))),
        rmCells = list(list(measure = "t1", cell = "t1"), list(measure = "t2", cell = "t2")),
        bs = "my group"
    )

    # THEN the within table has the factor, its interaction with the group
    # and the residuals
    testthat::expect_equal(r$rmTable$asDF$name, c("my time", "my time:my group", "Residual"))
    testthat::expect_equal(r$rmTable$asDF$df, c(1, 1, 5))

    # AND the between table has the group and the residuals
    testthat::expect_equal(r$bsTable$asDF$name, c("my group", "Residual"))
})

testthat::test_that("anovaRM: no warnings with an interaction of between subjects factors", {
    # GIVEN the mixed design with a second group, all of whose cells are filled
    data <- mixed
    data$h <- factor(c("x", "y", "x", "x", "y", "x", "y"))

    # WHEN g x h is in the model
    # THEN there are no warnings
    testthat::expect_no_warning(
        jmv::anovaRM(
            data = data,
            rm = list(list(label = "time", levels = c("t1", "t2", "t3"))),
            rmCells = list(
                list(measure = "t1", cell = "t1"),
                list(measure = "t2", cell = "t2"),
                list(measure = "t3", cell = "t3")
            ),
            bs = c("g", "h"),
            rmTerms = ~time,
            bsTerms = ~ g + h + g:h
        )
    )
})

testthat::test_that("anovaRM: sphericity is always met with two levels", {
    # GIVEN a within subjects factor with two levels
    data <- data.frame(t1 = c(2, 4, 3, 5, 6, 4, 7), t2 = c(3, 6, 4, 9, 8, 7, 12))

    # WHEN sphericity tests and corrections are requested
    r <- jmv::anovaRM(
        data = data,
        rm = list(list(label = "time", levels = c("t1", "t2"))),
        rmCells = list(list(measure = "t1", cell = "t1"), list(measure = "t2", cell = "t2")),
        rmTerms = ~time,
        spherCorr = c("none", "GG", "HF"),
        spherTests = TRUE
    )
    spher <- r$assump$spherTable

    # THEN W and both epsilons are 1, and there is no p
    testthat::expect_equal(cellValue(spher, 1, "mauch"), 1)
    testthat::expect_equal(cellValue(spher, 1, "gg"), 1)
    testthat::expect_equal(cellValue(spher, 1, "hf"), 1)
    testthat::expect_equal(cellValue(spher, 1, "p"), NaN)

    # AND a footnote says why
    testthat::expect_match(spher$footnotes, "assumption of sphericity is always met", ignore.case = TRUE)
})

# Data handling

testthat::test_that("anovaRM: subjects missing a measure are left out", {
    # GIVEN the mixed design plus a subject in b who is missing t2
    data <- rbind(mixed, data.frame(g = factor("b"), t1 = 9, t2 = NA, t3 = 1))

    # WHEN the group summary is requested
    r <- runMixed(data, groupSumm = TRUE)

    # THEN the subject is counted as excluded from b
    testthat::expect_equal(cellValue(r$groupSummary, 2, "n"), 4)
    testthat::expect_equal(cellValue(r$groupSummary, 2, "ex"), 1)

    # AND the results are those of the 7 complete subjects
    testthat::expect_equal(cellValue(r$rmTable, 1, "ss[none]"), 124.98413, tolerance = 1e-6)
    testthat::expect_equal(cellValue(r$bsTable, 2, "df"), 5)
})

# Rejections and notices

testthat::test_that("anovaRM: rejects empty cells in the between subjects design", {
    # GIVEN two groups where no subject is A on one and B on the other
    data <- data.frame(
        t1 = 20:24,
        t2 = 24:20,
        g1 = factor(c("A", "A", "B", "A", "A")),
        g2 = factor(c("A", "A", "B", "A", "A"))
    )

    # WHEN the RM ANOVA is run
    # THEN it is rejected
    testthat::expect_error(
        jmv::anovaRM(
            data = data,
            rm = list(list(label = "time", levels = c("t1", "t2"))),
            rmCells = list(list(measure = "t1", cell = "t1"), list(measure = "t2", cell = "t2")),
            bs = c("g1", "g2"),
            rmTerms = list("time"),
            bsTerms = list("g1", "g2")
        ),
        "Empty cells in between subject design"
    )
})

testthat::test_that("anovaRM: no sphericity statistics when the measures are singular", {
    # GIVEN three measures where x3 is x2 minus 4
    data <- data.frame(
        x1 = c(4, 13, 15, 12, 12, 2, 19, 10, 22, 13, 10, 22, 10, 14, 22),
        x2 = c(55, 40, 26, 6, 20, 37, 37, 12, 45, 29, 28, 4, 26, 39, 30),
        x3 = c(51, 36, 22, 2, 16, 33, 33, 8, 41, 25, 24, 0, 22, 35, 26)
    )

    # WHEN sphericity tests and corrections are requested
    r <- jmv::anovaRM(
        data = data,
        rm = list(list(label = "var", levels = c("x1", "x2", "x3"))),
        rmCells = list(
            list(measure = "x1", cell = "x1"),
            list(measure = "x2", cell = "x2"),
            list(measure = "x3", cell = "x3")
        ),
        rmTerms = ~var,
        spherCorr = c("none", "GG", "HF"),
        spherTests = TRUE
    )
    spher <- r$assump$spherTable

    # THEN the sphericity statistics are NaN, with a footnote about the singularity
    testthat::expect_equal(cellValue(spher, 1, "mauch"), NaN)
    testthat::expect_equal(cellValue(spher, 1, "p"), NaN)
    testthat::expect_equal(cellValue(spher, 1, "gg"), NaN)
    testthat::expect_equal(cellValue(spher, 1, "hf"), NaN)
    testthat::expect_match(spher$footnotes, "singularity", ignore.case = TRUE)

    # AND so are the corrected df in the main table
    testthat::expect_equal(cellValue(r$rmTable, 1, "df[GG]"), NaN)
    testthat::expect_equal(cellValue(r$rmTable, 1, "df[HF]"), NaN)
})

# Plots

testthat::test_that("anovaRM: marginal means plot", {
    # GIVEN the mixed design
    # WHEN a marginal means plot of time by g is requested
    r <- runMixed(emMeans = ~time:g, emmPlots = TRUE)

    # THEN it renders
    expectRenders(r$emm[[1]]$emmPlot)
})

testthat::test_that("anovaRM: Q-Q plot", {
    # GIVEN the mixed design
    # WHEN a Q-Q plot is requested
    r <- runMixed(qq = TRUE)

    # THEN it renders
    expectRenders(r$assump$qq)
})

testthat::test_that('All options in the anovaRM work (sunny)', {
    # simulate data set
    suppressWarnings(RNGversion("3.5.0"))
    set.seed(210)
    data <- list(
        between = factor(sample(c("A", "B", "C"), 60, replace = TRUE)),
        'm o n' = rnorm(60, .5),
        tue = rnorm(60, .6),
        fri = rnorm(60, .7)
    )
    attr(data, 'row.names') <- seq_len(length(data[[1]]))
    attr(data, 'class') <- 'data.frame'

    rm <- list(
        list(
            label="intake",
            levels=c("m o n", "tue", "fri")
        )
    )

    rmCells <- list(
        list(measure="m o n", cell="m o n"),
        list(measure="tue", cell="tue"),
        list(measure="fri", cell="fri")
    )

    contrasts <- list(
        list(var = "intake", type = "simple"),
        list(var = "between", type = "simple_k")
    )
    
    postHoc <- list(
        "intake",
        "between",
        c("intake", "between")
    )

    r <- jmv::anovaRM(
        data = data,
        rm = rm,
        rmCells = rmCells,
        bs = "between",
        rmTerms = list("intake"),
        bsTerms = list("between"),
        effectSize = c("ges", "eta", "partEta"),
        spherTests = TRUE,
        spherCorr = c("none", "GG", "HF"),
        leveneTest = TRUE,
        contrasts = contrasts,
        postHoc = postHoc,
        postHocCorr = c("tukey", "none", "scheffe", "bonf", "holm"),
        emMeans = ~intake + between + intake:between,
        emmPlots = FALSE,
        emmTables = TRUE,
        groupSumm = TRUE
    )

    # Test repeated measures table
    rmTable <- r$rmTable$asDF
    testthat::expect_equal(c(0.561, 2.265, 107.879), rmTable[['ss[none]']], tolerance = 1e-3)
    testthat::expect_equal(c(2, 4, 114), rmTable[['df[none]']])
    testthat::expect_equal(c(0.281, 0.566, 0.946), rmTable[['ms[none]']], tolerance = 1e-3)
    testthat::expect_equal(c(0.296, 0.598, NA), rmTable[['F[none]']], tolerance = 1e-3)
    testthat::expect_equal(c(0.744, 0.665, NA), rmTable[['p[none]']], tolerance = 1e-3)
    testthat::expect_equal(c(0.003, 0.013, NA), rmTable[['ges[none]']], tolerance = 1e-3)
    testthat::expect_equal(c(0.003, 0.013, NA), rmTable[['eta[none]']], tolerance = 1e-3)
    testthat::expect_equal(c(0.005, 0.021, NA), rmTable[['partEta[none]']], tolerance = 1e-3)
    testthat::expect_equal(c(0.561, 2.265, 107.879), rmTable[['ss[GG]']], tolerance = 1e-3)
    testthat::expect_equal(c(1.97, 3.94, 112.299), rmTable[['df[GG]']], tolerance = 1e-3)
    testthat::expect_equal(c(0.285, 0.575, 0.961), rmTable[['ms[GG]']], tolerance = 1e-3)
    testthat::expect_equal(c(0.296, 0.598, NA), rmTable[['F[GG]']], tolerance = 1e-3)
    testthat::expect_equal(c(0.741, 0.662, NA), rmTable[['p[GG]']], tolerance = 1e-3)
    testthat::expect_equal(c(0.003, 0.013, NA), rmTable[['ges[GG]']], tolerance = 1e-3)
    testthat::expect_equal(c(0.003, 0.013, NA), rmTable[['eta[GG]']], tolerance = 1e-3)
    testthat::expect_equal(c(0.005, 0.021, NA), rmTable[['partEta[GG]']], tolerance = 1e-3)
    testthat::expect_equal(c(0.561, 2.265, 107.879), rmTable[['ss[HF]']], tolerance = 1e-3)
    testthat::expect_equal(c(2, 4, 114), rmTable[['df[HF]']], tolerance = 1e-3)
    testthat::expect_equal(c(0.281, 0.566, 0.946), rmTable[['ms[HF]']], tolerance = 1e-3)
    testthat::expect_equal(c(0.296, 0.598, NA), rmTable[['F[HF]']], tolerance = 1e-3)
    testthat::expect_equal(c(0.744, 0.665, NA), rmTable[['p[HF]']], tolerance = 1e-3)
    testthat::expect_equal(c(0.003, 0.013, NA), rmTable[['ges[HF]']], tolerance = 1e-3)
    testthat::expect_equal(c(0.003, 0.013, NA), rmTable[['eta[HF]']], tolerance = 1e-3)
    testthat::expect_equal(c(0.005, 0.021, NA), rmTable[['partEta[HF]']], tolerance = 1e-3)

    # Test between subjects table
    bsTable <- r$bsTable$asDF
    testthat::expect_equal(c(0.416, 68.827), bsTable[['ss']], tolerance = 1e-3)
    testthat::expect_equal(c(2, 57), bsTable[['df']], tolerance = 1e-3)
    testthat::expect_equal(c(0.208, 1.207), bsTable[['ms']], tolerance = 1e-3)
    testthat::expect_equal(c(0.172, NA), bsTable[['F']], tolerance = 1e-3)
    testthat::expect_equal(c(0.842, NA), bsTable[['p']], tolerance = 1e-3)
    testthat::expect_equal(c(0.002, NA), bsTable[['ges']], tolerance = 1e-3)
    testthat::expect_equal(c(0.002, NA), bsTable[['eta']], tolerance = 1e-3)
    testthat::expect_equal(c(0.006, NA), bsTable[['partEta']], tolerance = 1e-3)

    # Test sphericity table
    spherTable <- r$assump$spherTable$asDF
    testthat::expect_equal(0.985, spherTable[['mauch']], tolerance = 1e-3)
    testthat::expect_equal(0.652, spherTable[['p']], tolerance = 1e-3)
    testthat::expect_equal(0.985, spherTable[['gg']], tolerance = 1e-3)
    testthat::expect_equal(1, spherTable[['hf']], tolerance = 1e-3)

    # Test levene's table
    levenesTable <- r$assump$leveneTable$asDF
    testthat::expect_equal(c('m o n', 'tue', 'fri'), levenesTable[['name']])
    testthat::expect_equal(c(1.263, 0.333, 1.494), levenesTable[['F']], tolerance = 1e-3)
    testthat::expect_equal(c(2, 2, 2), levenesTable[['df1']])
    testthat::expect_equal(c(57, 57, 57), levenesTable[['df2']])
    testthat::expect_equal(c(0.291, 0.718, 0.233), levenesTable[['p']], tolerance = 1e-3)

    # Test contrast tables
    contrastTable1 <- r$contrasts[[1]]$asDF
    testthat::expect_equal(c("\"tue - m o n\"", "\"fri - m o n\""), row.names(contrastTable1))
    testthat::expect_equal(c("tue - m o n", "fri - m o n"), contrastTable1[['contrast']])
    testthat::expect_equal(c(0.139, 0.065), contrastTable1[['est']], tolerance = 1e-3)
    testthat::expect_equal(c(0.191, 0.178), contrastTable1[['se']],  tolerance = 1e-3)
    testthat::expect_equal(c(0.727, 0.366), contrastTable1[['t']],   tolerance = 1e-3)
    testthat::expect_equal(c(0.470, 0.716), contrastTable1[['p']],   tolerance = 1e-3)
    
    contrastTable2 <- r$contrasts[[2]]$asDF
    testthat::expect_equal(c("\"A - C\"", "\"B - C\""), row.names(contrastTable2))
    testthat::expect_equal(c("A - C", "B - C"), contrastTable2[['contrast']])
    testthat::expect_equal(c(-0.117, -0.090), contrastTable2[['est']], tolerance = 1e-3)
    testthat::expect_equal(c(0.203, 0.215),   contrastTable2[['se']],  tolerance = 1e-3)
    testthat::expect_equal(c(-0.578, -0.416), contrastTable2[['t']],   tolerance = 1e-3)
    testthat::expect_equal(c(0.566, 0.679),   contrastTable2[['p']],   tolerance = 1e-3)

    # Test post-hoc tables
    postHocTable1 <- r$postHoc[[1]]$asDF
    testthat::expect_equal(c('m o n', 'm o n', 'tue'), postHocTable1[['intake1']])
    testthat::expect_equal(c('tue', 'fri', 'fri'), postHocTable1[['intake2']])
    testthat::expect_equal(c(-0.139, -0.065, 0.074), postHocTable1[['md']], tolerance = 1e-3)
    testthat::expect_equal(c(0.191, 0.178, 0.173), postHocTable1[['se']], tolerance = 1e-3)
    testthat::expect_equal(c(57, 57, 57), postHocTable1[['df']])
    testthat::expect_equal(c(-0.727, -0.366, 0.428), postHocTable1[['t']], tolerance = 1e-3)
    testthat::expect_equal(c(0.47, 0.716, 0.67), postHocTable1[['pnone']], tolerance = 1e-3)
    testthat::expect_equal(c(0.748, 0.929, 0.904), postHocTable1[['ptukey']], tolerance = 1e-3)
    testthat::expect_equal(c(0.768, 0.935, 0.912), postHocTable1[['pscheffe']], tolerance = 1e-3)
    testthat::expect_equal(c(1, 1, 1), postHocTable1[['pbonferroni']], tolerance = 1e-3)
    testthat::expect_equal(c(1, 1, 1), postHocTable1[['pholm']], tolerance = 1e-3)

    postHocTable2 <- r$postHoc[[2]]$asDF
    testthat::expect_equal(c('A', 'A', 'B'), postHocTable2[['between1']])
    testthat::expect_equal(c('B', 'C', 'C'), postHocTable2[['between2']])
    testthat::expect_equal(c(-0.028, -0.117, -0.09), postHocTable2[['md']], tolerance = 1e-3)
    testthat::expect_equal(c(0.193, 0.203, 0.215), postHocTable2[['se']], tolerance = 1e-3)
    testthat::expect_equal(c(57, 57, 57), postHocTable2[['df']])
    testthat::expect_equal(c(-0.144, -0.578, -0.416), postHocTable2[['t']], tolerance = 1e-3)
    testthat::expect_equal(c(0.886, 0.566, 0.679), postHocTable2[['pnone']], tolerance = 1e-3)
    testthat::expect_equal(c(0.989, 0.832, 0.909), postHocTable2[['ptukey']], tolerance = 1e-3)
    testthat::expect_equal(c(0.99, 0.847, 0.917), postHocTable2[['pscheffe']], tolerance = 1e-3)
    testthat::expect_equal(c(1, 1, 1), postHocTable2[['pbonferroni']], tolerance = 1e-3)
    testthat::expect_equal(c(1, 1, 1), postHocTable2[['pholm']], tolerance = 1e-3)

    postHocTable3 <- r$postHoc[[3]]$asDF
    testthat::expect_equal(
        c('m o n', 'm o n', 'm o n', 'm o n', 'm o n', 'm o n', 'm o n', 'm o n', 'm o n', 'm o n',
          'm o n', 'm o n', 'm o n', 'm o n', 'm o n', 'm o n', 'm o n', 'm o n', 'm o n', 'm o n',
          'm o n', 'tue', 'tue', 'tue', 'tue', 'tue', 'tue', 'tue', 'tue', 'tue', 'tue', 'tue',
          'tue', 'fri', 'fri', 'fri'),
        postHocTable3[['intake1']],
    )
    testthat::expect_equal(
        c('A', 'A', 'A', 'A', 'A', 'A', 'A', 'A', 'B', 'B', 'B', 'B', 'B', 'B', 'B', 'C', 'C', 'C',
          'C', 'C', 'C', 'A', 'A', 'A', 'A', 'A', 'B', 'B', 'B', 'B', 'C', 'C', 'C', 'A', 'A', 'B'),
        postHocTable3[['between1']],
    )
    testthat::expect_equal(
        c('m o n', 'm o n', 'tue', 'tue', 'tue', 'fri', 'fri', 'fri', 'm o n', 'tue', 'tue', 'tue',
          'fri', 'fri', 'fri', 'tue', 'tue', 'tue', 'fri', 'fri', 'fri', 'tue', 'tue', 'fri', 'fri',
          'fri', 'tue', 'fri', 'fri', 'fri', 'fri', 'fri', 'fri', 'fri', 'fri', 'fri'),
        postHocTable3[['intake2']]
    )
    testthat::expect_equal(
        c('B', 'C', 'A', 'B', 'C', 'A', 'B', 'C', 'C', 'A', 'B', 'C', 'A', 'B', 'C', 'A', 'B', 'C',
          'A', 'B', 'C', 'B', 'C', 'A', 'B', 'C', 'C', 'A', 'B', 'C', 'A', 'B', 'C', 'B', 'C', 'C'),
        postHocTable3[['between2']]
    )
    testthat::expect_equal(
        c(0.067, -0.286, -0.202, -0.376, -0.058, -0.076, -0.052, -0.286, -0.353, -0.268, -0.443,
          -0.125, -0.143, -0.119, -0.353, 0.084, -0.09, 0.228, 0.21, 0.234, 0, -0.175, 0.144, 0.125,
          0.15, -0.084, 0.318, 0.3, 0.325, 0.09, -0.018, 0.006, -0.228, 0.025, -0.21, -0.234),
        postHocTable3[['md']], tolerance = 1e-3
    )
    testthat::expect_equal(
        c(0.307, 0.323, 0.291, 0.304, 0.319, 0.271, 0.314, 0.331, 0.342, 0.304, 0.334, 0.339, 0.312,
          0.311, 0.35, 0.32, 0.339, 0.364, 0.328, 0.349, 0.338, 0.301, 0.317, 0.263, 0.312, 0.329,
          0.336, 0.31, 0.302, 0.347, 0.325, 0.346, 0.329, 0.32, 0.336, 0.357),
        postHocTable3[['se']], tolerance = 1e-3
    )
    testthat::expect_equal(
        c(57, 57, 57, 57, 57, 57, 57, 57, 57, 57, 57, 57, 57, 57, 57, 57, 57, 57, 57, 57, 57, 57,
          57, 57, 57, 57, 57, 57, 57, 57, 57, 57, 57, 57, 57, 57),
        postHocTable3[['df']]
    )
    testthat::expect_equal(
        c(0.217, -0.887, -0.693, -1.24, -0.182, -0.282, -0.165, -0.865, -1.032, -0.882, -1.327,
          -0.368, -0.458, -0.382, -1.009, 0.263, -0.266, 0.627, 0.639, 0.672, -0.001, -0.579, 0.453,
          0.477, 0.481, -0.257, 0.947, 0.969, 1.077, 0.26, -0.057, 0.018, -0.694, 0.077, -0.624,
          -0.658),
        postHocTable3[['t']], tolerance = 1e-3
    )
    testthat::expect_equal(
        c(0.829, 0.379, 0.491, 0.22, 0.856, 0.779, 0.87, 0.391, 0.306, 0.381, 0.19, 0.714, 0.649,
          0.704, 0.317, 0.794, 0.791, 0.533, 0.525, 0.504, 1, 0.565, 0.652, 0.635, 0.633, 0.798,
          0.347, 0.336, 0.286, 0.796, 0.955, 0.986, 0.49, 0.939, 0.535, 0.513),
        postHocTable3[['pnone']], tolerance = 1e-3
    )
    testthat::expect_equal(
        c(1, 0.993, 0.999, 0.944, 1, 1, 1, 0.994, 0.981, 0.993, 0.919, 1, 1, 1, 0.984, 1, 1, 0.999,
          0.999, 0.999, 1, 1, 1, 1, 1, 1, 0.989, 0.987, 0.975, 1, 1, 1, 0.999, 1, 0.999, 0.999),
        postHocTable3[['ptukey']], tolerance = 1e-3
    )
    testthat::expect_equal(
        c(1, 0.999, 1, 0.991, 1, 1, 1, 0.999, 0.997, 0.999, 0.986, 1, 1, 1, 0.998, 1, 1, 1, 1, 1, 1,
          1, 1, 1, 1, 1, 0.999, 0.998, 0.997, 1, 1, 1, 1, 1, 1, 1),
        postHocTable3[['pscheffe']], tolerance = 1e-3
    )
    testthat::expect_equal(
        c(1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1,
          1, 1, 1, 1, 1, 1),
        postHocTable3[['pbonferroni']], tolerance = 1e-3
    )
    testthat::expect_equal(
        c(1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1,
          1, 1, 1, 1, 1, 1),
        postHocTable3[['pholm']], tolerance = 1e-3
    )

    # Test estimated marginal means tables
    emMeansTable1 <- r$emm[[1]]$emmTable$asDF
    testthat::expect_equal(c('m o n', 'tue', 'fri'), emMeansTable1[['intake']])
    testthat::expect_equal(c(0.481, 0.62, 0.546), emMeansTable1[['mean']], tolerance = 1e-3)
    testthat::expect_equal(c(0.132, 0.13, 0.138), emMeansTable1[['se']], tolerance = 1e-3)
    testthat::expect_equal(c(0.216, 0.359, 0.27), emMeansTable1[['lower']], tolerance = 1e-3)
    testthat::expect_equal(c(0.746, 0.88, 0.822), emMeansTable1[['upper']], tolerance = 1e-3)

    emMeansTable2 <- r$emm[[2]]$emmTable$asDF
    testthat::expect_equal(c('A', 'B', 'C'), emMeansTable2[['between']])
    testthat::expect_equal(c(0.5, 0.528, 0.618), emMeansTable2[['mean']], tolerance = 1e-3)
    testthat::expect_equal(c(0.127, 0.146, 0.159), emMeansTable2[['se']], tolerance = 1e-3)
    testthat::expect_equal(c(0.246, 0.237, 0.3), emMeansTable2[['lower']], tolerance = 1e-3)
    testthat::expect_equal(c(0.754, 0.82, 0.935), emMeansTable2[['upper']], tolerance = 1e-3)

    emMeansTable3 <- r$emm[[3]]$emmTable$asDF
    testthat::expect_equal(
        c('A', 'A', 'A', 'B', 'B', 'B', 'C', 'C', 'C'),
        emMeansTable3[['between']]
    )
    testthat::expect_equal(
        c('m o n', 'tue', 'fri', 'm o n', 'tue', 'fri', 'm o n', 'tue', 'fri'),
        emMeansTable3[['intake']]
    )
    testthat::expect_equal(
        c(0.408, 0.609, 0.484, 0.341, 0.784, 0.459, 0.694, 0.466, 0.694),
        emMeansTable3[['mean']],
        tolerance = 1e-3
    )
    testthat::expect_equal(
        c(0.201, 0.198, 0.21, 0.231, 0.227, 0.241, 0.252, 0.248, 0.263),
        emMeansTable3[['se']],
        tolerance = 1e-3
    )
    testthat::expect_equal(
        c(0.004, 0.213, 0.063, -0.122, 0.329, -0.023, 0.189, -0.03, 0.168),
        emMeansTable3[['lower']],
        tolerance = 1e-3
    )
    testthat::expect_equal(
        c(0.811, 1.006, 0.905, 0.804, 1.239, 0.942, 1.198, 0.962, 1.22),
        emMeansTable3[['upper']],
        tolerance = 1e-3
    )

    # Test group summary table
    groupSummaryTable <- r$groupSummary$asDF
    testthat::expect_equal(c('A', 'B', 'C'), groupSummaryTable[['group:between']])
    testthat::expect_equal(c(25, 19, 16), groupSummaryTable[['n']])
    testthat::expect_equal(c(0, 0, 0), groupSummaryTable[['ex']])
})

