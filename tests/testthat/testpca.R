# The attitude data of base R: 30 departments rating their supervisor on 7
# items, none missing, used throughout this file
vars7 <- names(attitude)  # for comparisons; analyses take names(attitude), as a bare name is read as a column

# Statistics

testthat::test_that('All options in the pca work (sunny)', {
    data <- lavaan::HolzingerSwineford1939
    names(data)[7] <- "x 1"

    r <- jmv::pca(
        data = data,
        vars = c("x 1", "x2", "x3", "x4", "x5", "x6", "x7", "x8", "x9"),
        nFactorMethod = "fixed",
        nFactors = 3,
        hideLoadings = 0,
        sortLoadings = TRUE,
        eigen = TRUE,
        factorCor = TRUE,
        factorSummary = TRUE,
        kmo = TRUE,
        bartlett = TRUE
    )

    # Test factor loadings table
    loadingsTable <- r$loadings$asDF
    testthat::expect_equal(
        c('x5', 'x4', 'x6', 'x3', 'x2', 'x 1', 'x7', 'x8', 'x9'), loadingsTable[['name']]
    )
    testthat::expect_equal(
        c(0.903, 0.889, 0.869, 0.018, 0.083, 0.321, 0.098, 0.042, 0.13),
        loadingsTable[['pc1']],
        tolerance = 1e-3
    )
    testthat::expect_equal(
        c(0.06, 0.124, 0.178, 0.779, 0.727, 0.673, -0.153, 0.145, 0.435),
        loadingsTable[['pc2']],
        tolerance = 1e-3
    )
    testthat::expect_equal(
        c(0.077, 0.091, 0.076, 0.155, -0.102, 0.175, 0.83, 0.818, 0.636),
        loadingsTable[['pc3']],
        tolerance = 1e-3
    )
    testthat::expect_equal(
        c(0.175, 0.186, 0.207, 0.369, 0.455, 0.413, 0.278, 0.308, 0.389),
        loadingsTable[['uniq']],
        tolerance = 1e-3
    )

    # Test factor summary table
    summaryTable <- r$factorStats$factorSummary$asDF
    testthat::expect_equal(c('1', '2', '3'), summaryTable[['comp']])
    testthat::expect_equal(c(2.501, 1.872, 1.847), summaryTable[['loadings']], tolerance = 1e-3)
    testthat::expect_equal(c(27.784, 20.802, 20.527), summaryTable[['varProp']], tolerance = 1e-3)
    testthat::expect_equal(c(27.784, 48.587, 69.114), summaryTable[['varCum']], tolerance = 1e-3)

    # Test inter-factor correlations table
    factorCorTable <- r$factorStats$factorCor#a
    testthat::expect_equal(0.000, factorCorTable$getCell(rowNo=1, "pc2")$value, tolerance = 1e-3)
    testthat::expect_equal(0.000, factorCorTable$getCell(rowNo=1, "pc3")$value, tolerance = 1e-3)
    testthat::expect_equal(0.000, factorCorTable$getCell(rowNo=2, "pc3")$value, tolerance = 1e-3)

    # Test sphericity test table
    spherTable <- r$assump$bartlett$asDF
    testthat::expect_equal(904.097, spherTable[['chi']], tolerance = 1e-3)
    testthat::expect_equal(36, spherTable[['df']])
    testthat::expect_equal(0, spherTable[['p']])

    # Test KMO table
    kmoTable <- r$assump$kmo$asDF
    testthat::expect_equal(
        c('Overall', 'x 1', 'x2', 'x3', 'x4', 'x5', 'x6', 'x7', 'x8', 'x9'), kmoTable[['name']]
    )
    testthat::expect_equal(
        c(0.752, 0.805, 0.778, 0.734, 0.763, 0.739, 0.808, 0.593, 0.683, 0.788),
        kmoTable[['msa']],
        tolerance = 1e-3
    )

    # Test eigenvalues table
    eigenTable <- r$eigen$initEigen$asDF
    testthat::expect_equal(
        c('1', '2', '3', '4', '5', '6', '7', '8', '9'), eigenTable[['comp']])
    testthat::expect_equal(
        c(3.216, 1.639, 1.365, 0.699, 0.584, 0.5, 0.473, 0.286, 0.238),
        eigenTable[['eigen']],
        tolerance = 1e-3
    )
    testthat::expect_equal(
        c(35.737, 18.208, 15.168, 7.766, 6.493, 5.552, 5.257, 3.178, 2.641),
        eigenTable[['varProp']],
        tolerance = 1e-3
    )
    testthat::expect_equal(
        c(35.737, 53.945, 69.114, 76.879, 83.372, 88.924, 94.181, 97.359, 100),
        eigenTable[['varCum']],
        tolerance = 1e-3
    )
})

testthat::test_that("pca: eigenvalues and variance explained", {
    # GIVEN the 7 items
    # WHEN the eigenvalues are requested
    r <- jmv::pca(attitude, vars = names(attitude), nFactorMethod = "fixed", nFactors = 2, eigen = TRUE)
    table <- r$eigen$initEigen$asDF

    # THEN they are those of the correlation matrix, with their share of 7
    #   Reference: FACTOR /PRINT INITIAL in SPSS 31
    testthat::expect_equal(table$eigen, c(3.7163758, 1.1409219, 0.84719155, 0.61286966, 0.32367281, 0.21853059, 0.14043776), tolerance = 1e-6)
    testthat::expect_equal(table$varProp, table$eigen / 7 * 100)
    testthat::expect_equal(table$varCum, cumsum(table$eigen) / 7 * 100)
})

testthat::test_that("pca: unrotated loadings", {
    # GIVEN the 7 items
    # WHEN two components are extracted without rotation
    r <- jmv::pca(attitude, vars = names(attitude), nFactorMethod = "fixed", nFactors = 2, rotation = "none", hideLoadings = 0)
    table <- r$loadings$asDF

    # THEN the loadings are those of SPSS, up to the sign of each component,
    # and the uniqueness is 1 less the communality
    #   Reference: FACTOR /EXTRACTION PC in SPSS 31
    testthat::expect_equal(table$name, vars7)
    testthat::expect_equal(abs(table$pc1), c(0.79618659, 0.84926480, 0.68393136, 0.82617638, 0.86197526, 0.35731753, 0.58327119), tolerance = 1e-6)
    testthat::expect_equal(abs(table$pc2), c(0.42397214, 0.35636022, 0.10228454, 0.04817550, 0.19138179, 0.64369793, 0.60862129), tolerance = 1e-6)
    testthat::expect_equal(table$uniq, 1 - c(0.81366547, 0.84824330, 0.47822423, 0.68488829, 0.77962834, 0.54202285, 0.71062516), tolerance = 1e-6)
})

testthat::test_that("pca: varimax rotation", {
    # GIVEN the 7 items
    # WHEN two components are extracted with varimax rotation
    r <- jmv::pca(attitude, vars = names(attitude), nFactorMethod = "fixed", nFactors = 2, rotation = "varimax", hideLoadings = 0, factorSummary = TRUE)
    loadings <- r$loadings$asDF
    summary <- r$factorStats$factorSummary$asDF

    # THEN the loadings are those of SPSS to 2 decimals
    #   Reference: FACTOR /ROTATION VARIMAX in SPSS 31
    testthat::expect_equal(round(loadings$pc1, 2), c(0.90, 0.92, 0.65, 0.76, 0.68, 0.02, 0.24))
    testthat::expect_equal(round(loadings$pc2, 2), c(-0.01, 0.07, 0.22, 0.34, 0.57, 0.74, 0.81))

    # AND the rotation sums of squares are SPSS's, sharing the 69.39% that the
    # two components explain
    testthat::expect_equal(round(summary$loadings, 2), c(3.17, 1.69))
    testthat::expect_equal(summary$varProp, summary$loadings / 7 * 100, tolerance = 1e-6)
    testthat::expect_equal(summary$varCum[2], 69.389966, tolerance = 1e-6)
})

testthat::test_that("pca: an oblique rotation keeps the reproduced correlations", {
    for (rotation in c("oblimin", "promax")) {
        # GIVEN the 7 items
        # WHEN two components are extracted with an oblique rotation
        rotated <- jmv::pca(attitude, vars = names(attitude), nFactorMethod = "fixed", nFactors = 2, rotation = rotation, hideLoadings = 0, factorCor = TRUE)
        none <- jmv::pca(attitude, vars = names(attitude), nFactorMethod = "fixed", nFactors = 2, rotation = "none", hideLoadings = 0)

        # THEN the pattern P and component correlations Phi reproduce the
        # correlations of the unrotated loadings L: P Phi P' = L L'
        P <- as.matrix(rotated$loadings$asDF[c("pc1", "pc2")])
        phi <- as.numeric(cellValue(rotated$factorStats$factorCor, 1, "pc2"))
        Phi <- matrix(c(1, phi, phi, 1), 2)
        L <- as.matrix(none$loadings$asDF[c("pc1", "pc2")])
        testthat::expect_equal(unname(P %*% Phi %*% t(P)), unname(L %*% t(L)), tolerance = 1e-6, info = rotation)

        # AND the components are correlated
        testthat::expect_true(abs(phi) > 0.1, info = rotation)
    }
})

testthat::test_that("pca: components with an eigenvalue above 1", {
    # GIVEN the 7 items, two of whose eigenvalues are above 1
    # WHEN the components are chosen by eigenvalue
    r <- jmv::pca(attitude, vars = names(attitude), nFactorMethod = "eigen", minEigen = 1)

    # THEN two are extracted
    testthat::expect_equal(names(r$loadings$asDF), c("name", "pc1", "pc2", "uniq"))
})

testthat::test_that("pca: KMO and Bartlett's test", {
    # GIVEN the 7 items
    # WHEN KMO and Bartlett's test are requested
    r <- jmv::pca(attitude, vars = names(attitude), nFactorMethod = "fixed", nFactors = 2, kmo = TRUE, bartlett = TRUE)
    kmo <- r$assump$kmo$asDF

    # THEN they are those of SPSS, the item MSAs being the diagonal of the
    # anti-image correlation matrix
    #   Reference: FACTOR /PRINT KMO AIC in SPSS 31
    testthat::expect_equal(kmo$name, c("Overall", vars7))
    testthat::expect_equal(kmo$msa, c(0.76327543, 0.73172640, 0.73749569, 0.84418307, 0.81141423, 0.81437521, 0.69359775, 0.65107439), tolerance = 1e-6)
    testthat::expect_equal(cellValue(r$assump$bartlett, 1, "chi"), 98.752779, tolerance = 1e-6)
    testthat::expect_equal(cellValue(r$assump$bartlett, 1, "df"), 21)
    testthat::expect_equal(cellValue(r$assump$bartlett, 1, "p"), 4.7925390e-12, tolerance = 1e-6)
})

# Output shape

testthat::test_that("pca: small loadings are hidden", {
    # GIVEN the 7 items, where rating loads -0.010 on the second varimax
    # component and 0.902 on the first
    # WHEN loadings below 0.3 are hidden
    r <- jmv::pca(attitude, vars = names(attitude), nFactorMethod = "fixed", nFactors = 2, rotation = "varimax", hideLoadings = 0.3)

    # THEN the -0.010 is blank and the 0.902 is shown
    testthat::expect_equal(r$loadings$getCell(rowNo = 1, "pc2")$value, "")
    testthat::expect_equal(round(r$loadings$getCell(rowNo = 1, "pc1")$value, 2), 0.90)
})

testthat::test_that("pca: loadings sorted by component and size", {
    # GIVEN the 7 items, of which rating, complaints, privileges and learning
    # load most on the first varimax component and raises less so
    # WHEN the loadings are sorted
    r <- jmv::pca(attitude, vars = names(attitude), nFactorMethod = "fixed", nFactors = 2, rotation = "varimax", sortLoadings = TRUE)

    # THEN the items come by component, largest loading first
    testthat::expect_equal(r$loadings$asDF$name, c("complaints", "rating", "learning", "raises", "privileges", "advance", "critical"))
})

# Data handling

testthat::test_that("pca: a case missing a value is left out", {
    # GIVEN the items with rating missing in the first case
    data <- attitude
    data$rating[1] <- NA

    # WHEN two components are extracted
    r <- jmv::pca(data, vars = names(attitude), nFactorMethod = "fixed", nFactors = 2, kmo = TRUE)

    # THEN the results are those without that case
    expected <- jmv::pca(attitude[-1, ], vars = names(attitude), nFactorMethod = "fixed", nFactors = 2, kmo = TRUE)
    testthat::expect_equal(r$loadings$asDF, expected$loadings$asDF)
    testthat::expect_equal(r$assump$kmo$asDF, expected$assump$kmo$asDF)
})

testthat::test_that("pca: names with spaces, symbols and other scripts", {
    # GIVEN the items with spaces, symbols and non-Latin letters in their names
    data <- attitude
    newNames <- c("my scöre~ツ", "y^2 * ш", "cov-1 / 月", "x 4", "x(5)", "x+6", "x'7")
    names(data) <- newNames

    # WHEN two components are extracted with KMO
    r <- jmv::pca(data, vars = names(data), nFactorMethod = "fixed", nFactors = 2, rotation = "varimax", hideLoadings = 0, kmo = TRUE)

    # THEN the rows are named after them, with the values of plain names
    testthat::expect_equal(r$loadings$asDF$name, newNames)
    testthat::expect_equal(round(r$loadings$asDF$pc1[1], 2), 0.90)
    testthat::expect_equal(r$assump$kmo$asDF$name[-1], newNames)
    testthat::expect_equal(r$assump$kmo$asDF$msa[2], 0.73172640, tolerance = 1e-6)
})

testthat::test_that("pca: at least one component from parallel analysis", {
    # GIVEN three items, none of whose eigenvalues is above its simulated
    # counterpart
    data <- data.frame(
        a = c(2, 1, 5, 2, 3, 4, 4, 1, 3, 5),
        b = c(4, 5, 3, 2, 5, 3, 4, 2, 3, 5),
        c = c(5, 1, 4, 3, 5, 2, 3, 1, 2, 3)
    )

    # WHEN the components are chosen by parallel analysis
    r <- jmv::pca(data, vars = c("a", "b", "c"))

    # THEN one is still extracted
    testthat::expect_equal(names(r$loadings$asDF), c("name", "pc1", "uniq"))
    testthat::expect_equal(r$loadings$asDF[1, 2], 0.7167, tolerance = 1e-4)
})

# Rejections

testthat::test_that("pca: rejects more components than items", {
    # GIVEN 2 items
    # WHEN 3 components are asked for
    # THEN it is rejected
    testthat::expect_error(
        jmv::pca(attitude, vars = c("rating", "complaints"), nFactorMethod = "fixed", nFactors = 3),
        "Number of components cannot be bigger than number of variables",
        fixed = TRUE
    )
})

testthat::test_that("pca: rejects an eigenvalue threshold no component reaches", {
    # GIVEN the 7 items, whose largest eigenvalue is 3.72
    # WHEN components need an eigenvalue above 4
    # THEN it is rejected
    testthat::expect_error(
        jmv::pca(attitude, vars = names(attitude), nFactorMethod = "eigen", minEigen = 4),
        "No components have an eigenvalue greater than 4"
    )
})

# Plots

testthat::test_that("pca: scree plot", {
    # GIVEN the 7 items
    # WHEN the scree plot is requested
    r <- jmv::pca(attitude, vars = names(attitude), nFactorMethod = "eigen", screePlot = TRUE)

    # THEN it renders
    expectRenders(r$eigen$screePlot)
})
