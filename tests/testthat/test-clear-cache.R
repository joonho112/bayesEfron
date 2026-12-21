local_cache_with_files <- function(env = parent.frame()) {
  root <- withr::local_tempdir(.local_envir = env)
  withr::local_envvar(c(BAYESEFRON_CACHE_ROOT = root), .local_envir = env)
  writeLines("x", file.path(root, "efron_re-aaaaaaaaaaaa-cmdstan2.38.0-arm64"))
  writeLines("x", file.path(root, "efron_re-bbbbbbbbbbbb-cmdstan2.37.0-arm64"))
  writeLines("x", file.path(root, "unrelated.txt"))
  models <- getFromNamespace(".bef_models", "bayesEfron")
  assign("a model", "attached", envir = models)
  withr::defer(rm(list = ls(models, all.names = TRUE), envir = models), envir = env)
  root
}

attached_models <- function() {
  ls(getFromNamespace(".bef_models", "bayesEfron"), all.names = TRUE)
}

# Looked up at each call, so that the tests can stand in for it. Empty
# folders are kept on Windows, where no file may be left in them.
on_windows <- function() getFromNamespace(".bef_is_windows", "bayesEfron")()
expect_removed_folder <- function(path) {
  if (on_windows()) {
    expect_length(list.files(path, all.files = TRUE, recursive = TRUE), 0L)
  } else {
    expect_false(dir.exists(path))
  }
}

test_that("bayes_efron_clear_cache() removes the compiled models and nothing else", {
  root <- local_cache_with_files()

  expect_message(n <- bayes_efron_clear_cache(), "removed 2 cached files")
  expect_identical(n, 2L)
  expect_identical(list.files(root), "unrelated.txt")
  expect_length(attached_models(), 0L)

  expect_message(again <- bayes_efron_clear_cache(), "removed 0 cached files")
  expect_identical(again, 0L)
})

test_that("files left by the layout of earlier versions are removed too", {
  root <- local_cache_with_files()
  v1 <- file.path(root, "v1")
  dir.create(v1)
  key <- paste(rep("a", 64L), collapse = "")
  writeLines("x", file.path(v1, key))
  writeLines("{}", file.path(v1, paste0(key, ".meta.json")))
  writeLines("x", file.path(v1, paste0(key, ".stan")))
  writeLines("x", file.path(v1, ".lock"))
  # A model being made when R stopped, with the temporary file of its
  # description.
  staging <- file.path(v1, ".staging-1a2b3c")
  dir.create(staging)
  writeLines("x", file.path(staging, key))
  writeLines("{}", file.path(staging, ".meta-4f3a2b.json"))

  n <- suppressMessages(bayes_efron_clear_cache())
  expect_identical(n, 8L)
  expect_removed_folder(staging)
  expect_removed_folder(v1)

  # A folder named v1 that holds other files is left with them.
  unlink(staging, recursive = TRUE)
  dir.create(v1, showWarnings = FALSE)
  writeLines("x", file.path(v1, key))
  writeLines("x", file.path(v1, "notes.txt"))
  expect_identical(suppressMessages(bayes_efron_clear_cache()), 1L)
  expect_identical(list.files(v1), "notes.txt")

  # Without a model beside it, a file named .lock is not taken for the lock
  # of that cache. Temporary files of a description are taken as such only
  # in a folder .staging-<hex>, and only with a hexadecimal name.
  writeLines("x", file.path(v1, ".lock"))
  writeLines("{}", file.path(v1, ".meta-cafe.json"))
  dir.create(file.path(v1, ".staging-notes"))
  writeLines("x", file.path(v1, ".staging-notes", key))
  expect_identical(suppressMessages(bayes_efron_clear_cache()), 0L)
  expect_setequal(
    list.files(v1, all.files = TRUE, no.. = TRUE),
    c("notes.txt", ".lock", ".meta-cafe.json", ".staging-notes")
  )
  staging <- file.path(v1, ".staging-4d5e")
  dir.create(staging)
  writeLines("{}", file.path(staging, ".meta-analysis.json"))
  writeLines("x", file.path(staging, "notes.txt"))
  expect_identical(suppressMessages(bayes_efron_clear_cache()), 0L)
  expect_setequal(
    list.files(staging, all.files = TRUE, no.. = TRUE),
    c(".meta-analysis.json", "notes.txt")
  )
  expect_true(file.exists(file.path(v1, ".lock")))
})

test_that("a copy written while compiling is deleted only when it is old", {
  root <- local_cache_with_files()
  young <- file.path(root, "efron_re-aaaaaaaaaaaa-cmdstan2.38.0-arm64-4321")
  old <- file.path(root, "efron_mix-aaaaaaaaaaaa-cmdstan2.38.0-arm64-1234")
  writeLines("x", young)
  writeLines("x", old)
  Sys.setFileTime(old, Sys.time() - 11 * 60)
  # A version of CmdStan written as cmdstanr would never write it.
  odd <- file.path(root, "efron_re-aaaaaaaaaaaa-cmdstan2..-arm64")
  writeLines("x", odd)

  expect_identical(suppressMessages(bayes_efron_clear_cache()), 3L)
  expect_true(file.exists(young))
  expect_false(file.exists(old))
  expect_true(file.exists(odd))
})

test_that("the folders that cmdstanr 1.0.0 builds into are emptied, and their lock files kept", {
  root <- local_cache_with_files()
  build <- file.path(root, "cmdstanr-build")
  folder <- file.path(build, "efron_mix-cccccccccccc-cmdstan2.38.0-arm64")
  dir.create(folder, recursive = TRUE)
  writeLines("x", file.path(folder, "efron_mix"))
  writeLines("{}", file.path(folder, ".efron_mix.cmdstanr.json"))
  # Left by cmdstanr when R stops while it puts a new executable in place.
  writeLines("x", file.path(folder, "exe-new-0a1b2c3d"))
  writeLines("{}", file.path(folder, ".exe-new-5e6f7a8b.cmdstanr.json"))
  writeLines("{}", file.path(folder, ".exe-new-5e6f7a8b.cmdstanr.json9c0d1e2f"))
  writeLines("x", file.path(folder, "exe-old-1a2b3c4d"))
  writeLines("{}", file.path(folder, "record-old-3c4d5e6f"))
  # The lock file left by a build.
  writeLines(character(), paste0(folder, ".lock"))
  # On Windows, and with a release candidate of CmdStan.
  windows <- file.path(build, "efron_re-dddddddddddd-cmdstan2.38.0-rc1-x86_64")
  dir.create(windows)
  writeLines("x", file.path(windows, "efron_re.exe"))
  writeLines("{}", file.path(windows, ".efron_re.exe.cmdstanr.json"))

  expect_message(n <- bayes_efron_clear_cache(), "removed 11 cached files")
  expect_identical(n, 11L)
  expect_true(dir.exists(build))
  left <- list.files(build, all.files = TRUE, no.. = TRUE)
  locks <- paste0(basename(c(folder, windows)), ".lock")
  expect_setequal(left[!dir.exists(file.path(build, left))], locks)
  if (!on_windows()) {
    expect_setequal(left, locks)
  }
  expect_setequal(
    list.files(root, all.files = TRUE, no.. = TRUE),
    c("unrelated.txt", "cmdstanr-build")
  )
})

test_that("a model that is being prepared is kept, and so said", {
  root <- local_cache_with_files()
  build <- file.path(root, "cmdstanr-build")
  folder <- file.path(build, "efron_mix-cccccccccccc-cmdstan2.38.0-arm64")
  dir.create(folder, recursive = TRUE)
  writeLines("x", file.path(folder, "efron_mix"))
  # A folder where the lock file should be cannot be locked.
  dir.create(paste0(folder, ".lock"))

  expect_message(
    n <- bayes_efron_clear_cache(),
    "A model was kept, since it could not be checked whether another R session is preparing it: efron_mix-cccc"
  )
  expect_identical(n, 2L)
  expect_true(file.exists(file.path(folder, "efron_mix")))
  unlink(paste0(folder, ".lock"), recursive = TRUE)

  # A lock that this session holds is not taken a second time.
  locks <- getFromNamespace(".bef_build_locks", "bayesEfron")
  assign(paste0(folder, ".lock"), TRUE, envir = locks)
  withr::defer(rm(list = ls(locks, all.names = TRUE), envir = locks))
  expect_message(
    n <- bayes_efron_clear_cache(),
    "A model that is being prepared was kept: efron_mix-cccc"
  )
  expect_identical(n, 0L)
  expect_true(file.exists(file.path(folder, "efron_mix")))
  rm(list = ls(locks, all.names = TRUE), envir = locks)

  skip_on_cran()
  hold_lock_elsewhere(paste0(folder, ".lock"), 120)
  expect_message(
    n <- bayes_efron_clear_cache(),
    "A model that is being prepared was kept: efron_mix-cccc"
  )
  expect_identical(n, 0L)
  expect_true(file.exists(file.path(folder, "efron_mix")))
})

test_that("where no file can be locked, the models are deleted with a warning", {
  root <- local_cache_with_files()
  folder <- file.path(root, "cmdstanr-build", "efron_mix-cccccccccccc-cmdstan2.38.0-arm64")
  dir.create(folder, recursive = TRUE)
  writeLines("x", file.path(folder, "efron_mix"))
  testthat::local_mocked_bindings(
    .bef_lock = function(path, wait) structure(FALSE, reason = "Operation not supported"),
    .package = "bayesEfron"
  )
  expect_warning(
    n <- suppressMessages(bayes_efron_clear_cache()),
    "(Operation not supported).*the models were deleted without one"
  )
  expect_identical(n, 3L)
  expect_false(file.exists(file.path(folder, "efron_mix")))
})

test_that("the lock of a model folder is released when clearing it fails", {
  skip_on_cran()
  root <- local_cache_with_files()
  folder <- file.path(root, "cmdstanr-build", "efron_mix-cccccccccccc-cmdstan2.38.0-arm64")
  dir.create(folder, recursive = TRUE)
  writeLines("x", file.path(folder, "efron_mix"))
  is_link <- getFromNamespace(".bef_is_link", "bayesEfron")
  # Fails when it looks at the files inside the folder, under its lock.
  testthat::local_mocked_bindings(
    .bef_is_link = function(path) {
      if (any(basename(dirname(path)) == basename(folder))) stop("stopped while clearing")
      is_link(path)
    },
    .package = "bayesEfron"
  )
  expect_error(suppressMessages(bayes_efron_clear_cache()), "stopped while clearing")
  expect_true(lock_free_elsewhere(paste0(folder, ".lock")))
})

test_that("files and folders of the user in the cache folder are left alone", {
  root <- local_cache_with_files()
  # Names that begin like the name of a model.
  analysis <- file.path(root, "efron_mix-analysis", "raw")
  dir.create(analysis, recursive = TRUE)
  writeLines("x", file.path(analysis, "notes.txt"))
  writeLines("x", file.path(root, "efron_re-notes.txt"))
  # A file of the user in the folder of a model.
  folder <- file.path(root, "cmdstanr-build", "efron_mix-cccccccccccc-cmdstan2.38.0-arm64")
  dir.create(folder, recursive = TRUE)
  writeLines("x", file.path(folder, "efron_mix"))
  writeLines("x", file.path(folder, "user-file.txt"))
  # Names that look like those of cmdstanr's files: of another program, and
  # without a hexadecimal number.
  writeLines("x", file.path(folder, "efron_re"))
  writeLines("x", file.path(folder, "exe-new-notes"))
  writeLines("x", file.path(folder, "exe-old-1a2b.txt"))
  writeLines("x", file.path(folder, ".efron_mix.cmdstanr.json9c0d1e2f"))
  # A name that begins as the name of a compiled model.
  writeLines("x", file.path(root, "efron_re-aaaaaaaaaaaa-cmdstan2.38.0-arm64-backup"))
  # A link with the name of a model folder, to a folder elsewhere. On Windows
  # it is a junction: Sys.readlink() does not see links there, and the
  # clean-up of the temporary folder cannot remove the symbolic link that
  # file.symlink() makes.
  outside <- withr::local_tempdir()
  writeLines("x", file.path(outside, "data.txt"))
  writeLines("x", file.path(outside, "efron_re"))
  link <- file.path(root, "cmdstanr-build", "efron_re-eeeeeeeeeeee-cmdstan2.38.0-arm64")
  make_link <- if (identical(.Platform$OS.type, "windows")) Sys.junction else file.symlink
  linked <- isTRUE(suppressWarnings(make_link(outside, link)))

  expect_identical(suppressMessages(bayes_efron_clear_cache()), 3L)
  expect_true(file.exists(file.path(analysis, "notes.txt")))
  expect_true(file.exists(file.path(root, "efron_re-notes.txt")))
  expect_false(file.exists(file.path(folder, "efron_mix")))
  expect_setequal(
    list.files(folder, all.files = TRUE, no.. = TRUE),
    c("user-file.txt", "efron_re", "exe-new-notes", "exe-old-1a2b.txt",
      ".efron_mix.cmdstanr.json9c0d1e2f")
  )
  expect_true(file.exists(file.path(root, "efron_re-aaaaaaaaaaaa-cmdstan2.38.0-arm64-backup")))
  expect_true(file.exists(file.path(outside, "data.txt")))
  expect_true(file.exists(file.path(outside, "efron_re")))
  if (linked) {
    expect_true(getFromNamespace(".bef_is_link", "bayesEfron")(link))
  }
})

test_that("a cache folder whose name holds wildcards is taken as it is written", {
  parent <- withr::local_tempdir()
  root <- file.path(parent, "cache[1]")
  neighbour <- file.path(parent, "cache1")
  model <- "efron_re-aaaaaaaaaaaa-cmdstan2.38.0-arm64"
  key <- paste(rep("a", 64L), collapse = "")
  # The same files, and folders that would be emptied and removed, in both;
  # the neighbour also holds files of the user.
  for (folder in c(root, neighbour)) {
    dir.create(file.path(folder, "cmdstanr-build", model), recursive = TRUE)
    dir.create(file.path(folder, "v1"))
    writeLines("x", file.path(folder, model))
    writeLines("x", file.path(folder, "cmdstanr-build", model, "efron_re"))
    writeLines("x", file.path(folder, "v1", key))
  }
  dir.create(file.path(neighbour, "cmdstanr-build", "research"))
  writeLines("x", file.path(neighbour, "cmdstanr-build", "research", "raw.csv"))
  writeLines("x", file.path(neighbour, "v1", "notes.txt"))
  before <- list.files(neighbour, recursive = TRUE, all.files = TRUE, include.dirs = TRUE)
  withr::local_envvar(c(BAYESEFRON_CACHE_ROOT = root))

  expect_identical(suppressMessages(bayes_efron_clear_cache()), 3L)
  expect_false(file.exists(file.path(root, model)))
  expect_false(file.exists(file.path(root, "cmdstanr-build", model, "efron_re")))
  expect_removed_folder(file.path(root, "v1"))
  expect_setequal(
    list.files(neighbour, recursive = TRUE, all.files = TRUE, include.dirs = TRUE),
    before
  )
})

test_that("the scope values of earlier versions still work, with a warning", {
  root <- local_cache_with_files()

  expect_warning(
    n <- suppressMessages(bayes_efron_clear_cache("lock_only")),
    "deprecated"
  )
  expect_identical(n, 0L)
  expect_length(list.files(root), 3L)
  expect_length(attached_models(), 1L)

  expect_warning(
    n <- suppressMessages(bayes_efron_clear_cache("session")),
    "deprecated"
  )
  expect_identical(n, 0L)
  expect_length(list.files(root), 3L)
  expect_length(attached_models(), 0L)

  expect_warning(
    n <- suppressMessages(bayes_efron_clear_cache("compiled_models")),
    "deprecated"
  )
  expect_identical(n, 2L)
  expect_identical(list.files(root), "unrelated.txt")
})

test_that("an unknown scope is an error, and an absent cache directory is not", {
  err <- tryCatch(bayes_efron_clear_cache("bogus"), error = identity)
  expect_s3_class(err, "bef_invalid_args")
  expect_identical(err$arg, "scope")

  withr::local_envvar(
    c(BAYESEFRON_CACHE_ROOT = file.path(withr::local_tempdir(), "absent"))
  )
  expect_identical(suppressMessages(bayes_efron_clear_cache()), 0L)
  expect_false(dir.exists(Sys.getenv("BAYESEFRON_CACHE_ROOT")))
})
