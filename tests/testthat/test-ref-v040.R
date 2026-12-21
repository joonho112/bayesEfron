# The default program gives the fits of version 0.4.0. The reference
# (_fixtures/ref-v040.rds) describes two short fits of the 97 firms, with
# point masses and with normal components: the grid, a SHA-256 hash of each
# block of draws and two summaries.

test_that("the default program gives the draws of version 0.4.0", {
  skip_if_no_cmdstan()
  ref <- readRDS(test_path("_fixtures", "ref-v040.rds"))
  # The same draws need the same CmdStan on the same kind of machine as the
  # reference. Elsewhere only the summaries can be compared.
  same_platform <- identical(as.character(cmdstanr::cmdstan_version()),
                             ref$conditions$cmdstan_version) &&
    identical(R.version$arch, ref$conditions$arch) &&
    identical(R.version$platform, ref$conditions$platform)
  draw_matrix <- function(fit) {
    m <- posterior::as_draws_matrix(fit$draws)
    matrix(as.numeric(m), nrow = nrow(m), dimnames = list(NULL, colnames(m)))
  }
  krw <- as_bef_data(krw_discrimination, site = "firm_name")
  for (name in names(ref$cases)) {
    case <- ref$cases[[name]]
    fit <- suppressWarnings(suppressMessages(
      do.call(bayes_efron_fit, c(list(krw), case$args))
    ))
    expect_identical(fit$metadata$stan_file_sha256, case$stan_file_sha256)
    draws <- draw_matrix(fit)
    expect_identical(colnames(draws), case$variables)
    if (same_platform) {
      expect_identical(fit$metadata$data_list$grid, case$grid)
      blocks <- sub("\\[.*$", "", colnames(draws))
      hashes <- vapply(unique(blocks), function(b) {
        digest::digest(unname(draws[, blocks == b, drop = FALSE]), algo = "sha256")
      }, character(1L))
      expect_identical(hashes, case$block_sha256)
    } else {
      expect_equal(range(fit$metadata$data_list$grid), range(case$grid), tolerance = 0.05)
      expect_equal(mean(fit$posterior$sd_g), unname(case$summaries[["sd_g"]]),
                   tolerance = 0.2)
    }
  }
  if (!same_platform) {
    skip(sprintf(
      "The draws were compared in summary only: the reference was made with CmdStan %s on %s.",
      ref$conditions$cmdstan_version, ref$conditions$platform
    ))
  }
})
