## Resubmission of an archived package

LDAcoop was archived on 2026-11-21 because the issues found in the MKL
additional check were not fixed in time. I am sorry I missed the deadline.

The problem was in tests/testthat/test-LDA_table.R: two tests used
expect_identical() to compare floating-point results, which differed in the
last digits under MKL. These tests now use expect_equal(), which allows a
small numerical tolerance. No other changes.

## R CMD check results

0 errors | 0 warnings | 1 note

* This is a resubmission of an archived package (NOTE: "New submission,
  Package was archived on CRAN").
* The possibly misspelled words in DESCRIPTION are correct: a name (Brix),
  Latin terms (et al., in vitro) and technical terms (clonogenic,
  cooperativity).

Checked locally with R CMD check --as-cran and on win-builder (R-devel).
