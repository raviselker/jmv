testthat::test_that("utilsanova: post hoc rows are found among the contrasts in either order", {
    # GIVEN emmeans' contrasts for two factors, with encoded levels
    enc <- function(...) paste(jmvcore::toB64(c(...)), collapse=",")
    contrasts <- c(
        paste(enc("a", "x"), enc("b", "x"), sep=" - "),
        paste(enc("a", "x"), enc("a", "y"), sep=" - "),
        paste(enc("b", "x"), enc("a", "y"), sep=" - ")
    )

    # WHEN table rows are matched: as in the contrast, reversed, and absent
    tableRows <- list(
        list(c("a", "x"), c("b", "x")),
        list(c("a", "y"), c("b", "x")),
        list(c("a", "x"), c("b", "y"))
    )
    matched <- jmv:::matchPostHocRows(contrasts, tableRows)

    # THEN each row points at its contrast, says whether it's reversed,
    # and an absent pair has no contrast
    testthat::expect_equal(matched$index, c(1L, 3L, NA))
    testthat::expect_equal(matched$reverse, c(FALSE, TRUE, TRUE))
})
