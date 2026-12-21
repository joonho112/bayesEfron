# The compiled model: where it is stored, when it is compiled and when an
# existing file is reused. cmdstanr is replaced by a stand-in, so nothing is
# compiled here.

stan_ns <- function(name) getFromNamespace(name, "bayesEfron")

# A stand-in for cmdstanr::cmdstan_model(). When asked to compile it writes a
# small file at `exe_file`, as CmdStan would; on Unix the file is a script that
# exits with status 0, which is what the check of a compiled model looks for.
fake_cmdstan <- function(calls = new.env(parent = emptyenv()),
                         write_exe = TRUE,
                         compile_error = NULL) {
  calls$log <- list()
  function(stan_file, exe_file, compile = TRUE, ...) {
    calls$log[[length(calls$log) + 1L]] <- list(
      exe_file = exe_file, compile = compile, extra = list(...)
    )
    if (isTRUE(compile)) {
      if (!is.null(compile_error)) {
        stop(compile_error, call. = FALSE)
      }
      if (isTRUE(write_exe)) {
        writeLines(c("#!/bin/sh", "exit 0"), exe_file)
        Sys.chmod(exe_file, "0755")
      }
    }
    path <- exe_file
    structure(
      list(exe_file = function(new = NULL) {
        if (!is.null(new)) path <<- new
        path
      }),
      class = "fake_cmdstan_model"
    )
  }
}

# Points the cache to `root`, a new temporary folder unless given.
local_cache_root <- function(root = NULL, env = parent.frame()) {
  if (is.null(root)) {
    root <- withr::local_tempdir(.local_envir = env)
  }
  withr::local_envvar(c(BAYESEFRON_CACHE_ROOT = root), .local_envir = env)
  root
}

# Each call also empties the models attached in the session, as a new
# session would start.
local_fake_cmdstan <- function(calls = new.env(parent = emptyenv()),
                               ...,
                               root = NULL,
                               env = parent.frame()) {
  local_cache_root(root, env = env)
  testthat::local_mocked_bindings(
    .bef_cmdstan_model = fake_cmdstan(calls, ...),
    .bef_cmdstan_version = function() "2.99.0",
    .bef_cmdstanr_interface = function(...) "legacy",
    .bef_check_cmdstanr_installed = function() invisible(TRUE),
    .package = "bayesEfron",
    .env = env
  )
  models <- stan_ns(".bef_models")
  rm(list = ls(models, all.names = TRUE), envir = models)
  withr::defer(rm(list = ls(models, all.names = TRUE), envir = models), envir = env)
  calls
}

compiled_calls <- function(calls) {
  sum(vapply(calls$log, function(call) isTRUE(call$compile), logical(1)))
}

test_that("the executable name carries the Stan file hash, the CmdStan version and the architecture", {
  local_fake_cmdstan()
  stan_file <- stan_ns(".bef_stan_file")("RE")
  sha <- stan_ns(".bef_stan_file_sha256")(stan_file)
  exe <- stan_ns(".bef_exe_file")(stan_file)

  expect_match(sha, "^[0-9a-f]{64}$")
  expect_identical(sha, digest::digest(stan_file, algo = "sha256", file = TRUE))
  expect_identical(
    basename(exe),
    sprintf(
      "efron_re-%s-cmdstan2.99.0-%s%s",
      substr(sha, 1L, 12L),
      R.version$arch,
      if (identical(.Platform$OS.type, "windows")) ".exe" else ""
    )
  )
  # dirname() returns forward slashes on Windows, where the temporary
  # directory is written with backslashes.
  expect_identical(
    normalizePath(dirname(exe)),
    normalizePath(Sys.getenv("BAYESEFRON_CACHE_ROOT"))
  )
})

test_that("the cache directory is created, and defaults to the user cache directory", {
  root <- file.path(withr::local_tempdir(), "not", "there", "yet")
  withr::local_envvar(c(BAYESEFRON_CACHE_ROOT = root))
  expect_false(dir.exists(root))
  expect_identical(stan_ns(".bef_cache_dir")(create = FALSE), root)
  expect_false(dir.exists(root))
  expect_identical(stan_ns(".bef_cache_dir")(), root)
  expect_true(dir.exists(root))

  withr::local_envvar(c(BAYESEFRON_CACHE_ROOT = NA_character_))
  expect_identical(
    stan_ns(".bef_cache_dir")(create = FALSE),
    tools::R_user_dir("bayesEfron", which = "cache")
  )
})

test_that("the first call compiles, and the second call in a session reuses the model", {
  calls <- local_fake_cmdstan()

  first <- stan_ns(".bef_model")("RE")
  expect_length(calls$log, 1L)
  expect_true(calls$log[[1L]]$compile)
  expect_identical(calls$log[[1L]]$extra$stanc_options, list("O1"))
  expect_true(file.exists(first$exe_file()))
  expect_identical(first$exe_file(), stan_ns(".bef_exe_file")(stan_ns(".bef_stan_file")()))

  second <- stan_ns(".bef_model")("RE")
  expect_identical(second, first)
  expect_length(calls$log, 1L)
})

test_that("compilation uses a process-specific name and leaves only the final file", {
  calls <- local_fake_cmdstan()
  model <- stan_ns(".bef_model")("RE")

  compiled_as <- calls$log[[1L]]$exe_file
  expect_identical(
    compiled_as,
    sub("([.]exe)?$", sprintf("-%d\\1", Sys.getpid()), model$exe_file())
  )
  expect_identical(
    list.files(Sys.getenv("BAYESEFRON_CACHE_ROOT")),
    basename(model$exe_file())
  )
})

test_that("an existing executable is attached with compile = FALSE", {
  calls <- local_fake_cmdstan()
  stan_ns(".bef_model")("RE")
  models <- stan_ns(".bef_models")
  rm(list = ls(models, all.names = TRUE), envir = models)

  # A new session: nothing is attached yet, but the file is there.
  model <- stan_ns(".bef_model")("RE")
  expect_length(calls$log, 2L)
  expect_false(calls$log[[2L]]$compile)
  expect_identical(calls$log[[2L]]$exe_file, model$exe_file())
  expect_identical(compiled_calls(calls), 1L)
})

test_that("force_recompile compiles even when the model is attached", {
  calls <- local_fake_cmdstan()
  stan_ns(".bef_model")("RE")
  stan_ns(".bef_model")("RE", force_recompile = TRUE)
  expect_identical(compiled_calls(calls), 2L)
})

test_that("an empty executable is replaced by a fresh compile", {
  calls <- local_fake_cmdstan()
  exe <- stan_ns(".bef_exe_file")(stan_ns(".bef_stan_file")())
  file.create(exe)

  model <- stan_ns(".bef_model")("RE")
  expect_identical(compiled_calls(calls), 1L)
  expect_gt(file.size(model$exe_file()), 0)
})

test_that("an executable that does not run is replaced by a fresh compile", {
  # On Windows only an empty file is detected.
  skip_on_os("windows")
  calls <- local_fake_cmdstan()
  exe <- stan_ns(".bef_exe_file")(stan_ns(".bef_stan_file")())
  writeBin(as.raw(rep(c(1L, 200L, 37L, 99L), 256L)), exe)
  Sys.chmod(exe, "0755")
  expect_false(stan_ns(".bef_exe_ok")(exe))

  model <- stan_ns(".bef_model")("RE")
  expect_identical(compiled_calls(calls), 1L)
  expect_true(stan_ns(".bef_exe_ok")(model$exe_file()))
})

test_that("on Windows the names end in .exe, with the process id before the extension", {
  calls <- local_fake_cmdstan()
  testthat::local_mocked_bindings(
    .bef_is_windows = function() TRUE,
    .package = "bayesEfron"
  )

  model <- stan_ns(".bef_model")("RE")
  expect_match(basename(model$exe_file()), "[.]exe$")
  expect_match(
    basename(calls$log[[1L]]$exe_file),
    sprintf("-%d[.]exe$", Sys.getpid())
  )
})

test_that("a failed compile is a bef_compile_failed error", {
  local_fake_cmdstan(compile_error = "stanc says no")
  err <- tryCatch(stan_ns(".bef_model")("RE"), error = identity)
  expect_s3_class(err, "bef_compile_failed")
  expect_match(conditionMessage(err$parent), "stanc says no")

  # cmdstanr does not signal an error when it cannot write the executable.
  local_fake_cmdstan(write_exe = FALSE)
  err <- tryCatch(stan_ns(".bef_model")("RE"), error = identity)
  expect_s3_class(err, "bef_compile_failed")
  expect_match(conditionMessage(err), "could not be written")
})

test_that("a missing cmdstanr is reported before anything else happens", {
  testthat::local_mocked_bindings(
    .bef_check_cmdstanr_installed = function() {
      rlang::abort("cmdstanr is required", class = "rlib_error_package_not_found")
    },
    .package = "bayesEfron"
  )
  expect_error(stan_ns(".bef_model")("RE"), class = "rlib_error_package_not_found")
  expect_error(bayes_efron_compile(), class = "rlib_error_package_not_found")
})

# ---- cmdstanr 1.0.0 and later ----------------------------------------------

# A stand-in for cmdstanr::cmdstan_model() of cmdstanr 1.0.0, with the same
# arguments. It refuses a `stan_file` together with an `exe_file`, writes the
# executable, named after the Stan file (with ".exe" on Windows), and a build
# record into `dir`, and compiles only when there is no record or no
# executable, when the record's stanc options differ or when a recompile is
# asked for, by
# `force_recompile` or by the option `cmdstanr_force_recompile`. When it
# reuses the executable it says so, as cmdstanr does in an interactive
# session; before a failed compile it passes on the compiler's message, as
# cmdstanr does. `current` says what `$is_current()` returns, and `locked`
# in the log whether the package held the lock of the folder.
fake_cmdstan_build <- function(calls = new.env(parent = emptyenv()),
                               write_exe = TRUE,
                               compile_error = NULL) {
  calls$log <- list()
  calls$current <- TRUE
  function(stan_file = NULL, exe_file = NULL, quiet = TRUE, dir = NULL,
           pedantic = FALSE, include_paths = NULL, user_header = NULL,
           cpp_options = NULL, stanc_options = NULL, force_recompile = NULL) {
    n <- length(calls$log) + 1L
    calls$log[[n]] <- list(
      stan_file = stan_file, exe_file = exe_file, dir = dir,
      stanc_options = stanc_options, force_recompile = force_recompile,
      locked = exists(paste0(dir, ".lock"), envir = stan_ns(".bef_build_locks"),
                      inherits = FALSE),
      built = FALSE
    )
    if (!is.null(stan_file) && !is.null(exe_file)) {
      stop("`stan_file` and `exe_file` cannot both be supplied. ",
           "Use `dir` to choose where the executable for a Stan program is built.",
           call. = FALSE)
    }
    name <- tools::file_path_sans_ext(basename(stan_file))
    if (stan_ns(".bef_is_windows")()) {
      name <- paste0(name, ".exe")
    }
    exe <- file.path(dir, name)
    record <- file.path(dir, paste0(".", name, ".cmdstanr.json"))
    if (is.null(force_recompile)) {
      force_recompile <- getOption("cmdstanr_force_recompile", default = FALSE)
    }
    options <- paste(unlist(stanc_options), collapse = " ")
    built <- isTRUE(force_recompile) || !file.exists(record) || !file.exists(exe) ||
      !identical(readLines(record), options)
    calls$log[[n]]$built <- built
    if (built) {
      message("Compiling Stan program...")
      if (!is.null(compile_error)) {
        message("error: the compiler stopped (stand-in)")
        stop(compile_error, call. = FALSE)
      }
      if (isTRUE(write_exe)) {
        writeLines(c("#!/bin/sh", "exit 0"), exe)
        Sys.chmod(exe, "0755")
      }
      writeLines(options, record)
    } else {
      message("Model executable is up to date!")
    }
    structure(
      list(exe_file = function() exe, is_current = function() calls$current),
      class = "fake_cmdstan_model"
    )
  }
}

local_fake_cmdstan_build <- function(calls = new.env(parent = emptyenv()),
                                     ...,
                                     root = NULL,
                                     env = parent.frame()) {
  local_cache_root(root, env = env)
  testthat::local_mocked_bindings(
    .bef_cmdstan_model = fake_cmdstan_build(calls, ...),
    .bef_cmdstan_version = function() "2.99.0",
    .bef_cmdstanr_version = function() "1.0.0",
    .bef_cmdstanr_interface = function(...) "build",
    .bef_check_cmdstanr_installed = function() invisible(TRUE),
    .package = "bayesEfron",
    .env = env
  )
  models <- stan_ns(".bef_models")
  rm(list = ls(models, all.names = TRUE), envir = models)
  withr::defer(rm(list = ls(models, all.names = TRUE), envir = models), envir = env)
  calls
}

built_calls <- function(calls) {
  sum(vapply(calls$log, function(call) isTRUE(call$built), logical(1)))
}

# An executable that does not run, with a build record that matches, so that
# the stand-in reuses it unless asked to compile.
write_damaged_build <- function(stan_file) {
  dir <- stan_ns(".bef_build_dir")(stan_file)
  dir.create(dir, recursive = TRUE)
  exe <- file.path(dir, tools::file_path_sans_ext(basename(stan_file)))
  writeBin(as.raw(rep(c(1L, 200L, 37L, 99L), 256L)), exe)
  Sys.chmod(exe, "0755")
  writeLines("O1", file.path(dir, paste0(".", basename(exe), ".cmdstanr.json")))
  exe
}

test_that("the interface of cmdstanr is told by the arguments of cmdstan_model()", {
  interface <- stan_ns(".bef_cmdstanr_interface")
  expect_identical(interface(fake_cmdstan()), "legacy")
  expect_identical(interface(fake_cmdstan_build()), "build")
  # Neither: arguments that the package passes are missing.
  expect_identical(interface(function(stan_file, exe_file, compile = TRUE) NULL), "unknown")
  expect_identical(
    interface(function(stan_file = NULL, exe_file = NULL, quiet = TRUE, dir = NULL) NULL),
    "unknown"
  )
})

test_that("the installed cmdstanr has the interface of its version", {
  # cmdstanr warns when it is loaded with CMDSTAN set to a missing folder.
  suppressWarnings(skip_if_not_installed("cmdstanr"))
  version <- utils::packageVersion("cmdstanr")
  skip_if(length(unlist(version)) > 3L, "cmdstanr is a development version")
  expect_identical(
    stan_ns(".bef_cmdstanr_interface")(),
    if (version >= "1.0.0") "build" else "legacy"
  )
})

test_that("a cmdstanr with an interface that is not known is reported before any call", {
  calls <- local_fake_cmdstan_build()
  testthat::local_mocked_bindings(
    .bef_cmdstanr_interface = function(...) "unknown",
    .package = "bayesEfron"
  )
  err <- tryCatch(stan_ns(".bef_model")("RE"), error = identity)
  expect_s3_class(err, "bef_cmdstanr_interface")
  expect_match(conditionMessage(err), "cmdstanr (version 1.0.0)", fixed = TRUE)
  expect_length(calls$log, 0L)
})

test_that("with cmdstanr 1.0.0 the executable is in a folder of the subfolder cmdstanr-build", {
  calls <- local_fake_cmdstan_build()
  stan_file <- stan_ns(".bef_stan_file")("RE")
  model <- stan_ns(".bef_model")("RE")

  key <- stan_ns(".bef_cache_key")(stan_file)
  expect_identical(basename(dirname(model$exe_file())), key)
  expect_identical(
    basename(model$exe_file()),
    if (stan_ns(".bef_is_windows")()) "efron_re.exe" else "efron_re"
  )
  expect_identical(
    normalizePath(dirname(dirname(model$exe_file()))),
    normalizePath(file.path(Sys.getenv("BAYESEFRON_CACHE_ROOT"), "cmdstanr-build"))
  )
  # The folder never has the name of an executable of the earlier versions.
  expect_false(identical(
    dirname(model$exe_file()),
    sub("[.]exe$", "", stan_ns(".bef_exe_file")(stan_file))
  ))
  # cmdstan_model() gets the Stan file and the folder, never an executable,
  # and the same stanc options as the compile of the earlier versions.
  call <- calls$log[[1L]]
  expect_identical(call$stan_file, stan_file)
  expect_null(call$exe_file)
  expect_identical(basename(call$dir), key)
  expect_identical(call$stanc_options, list("O1"))
  expect_null(call$force_recompile)
})

test_that("with cmdstanr 1.0.0 the names end in .exe on Windows", {
  local_fake_cmdstan_build()
  testthat::local_mocked_bindings(
    .bef_is_windows = function() TRUE,
    .package = "bayesEfron"
  )
  model <- stan_ns(".bef_model")("RE")
  expect_identical(basename(model$exe_file()), "efron_re.exe")
  expect_true(file.exists(file.path(dirname(model$exe_file()), ".efron_re.exe.cmdstanr.json")))
  expect_false(grepl("[.]exe$", basename(dirname(model$exe_file()))))
})

test_that("with cmdstanr 1.0.0 the model is reused in the session and across sessions", {
  calls <- local_fake_cmdstan_build()
  first <- stan_ns(".bef_model")("RE")
  second <- stan_ns(".bef_model")("RE")
  expect_identical(second, first)
  expect_length(calls$log, 1L)

  # A new session: cmdstan_model() is called again and reuses the executable.
  models <- stan_ns(".bef_models")
  rm(list = ls(models, all.names = TRUE), envir = models)
  third <- stan_ns(".bef_model")("RE")
  expect_length(calls$log, 2L)
  expect_identical(built_calls(calls), 1L)
  expect_identical(third$exe_file(), first$exe_file())
})

test_that("with cmdstanr 1.0.0 the message that the executable is up to date is kept quiet", {
  local_fake_cmdstan_build()
  stan_ns(".bef_model")("RE")
  models <- stan_ns(".bef_models")
  rm(list = ls(models, all.names = TRUE), envir = models)
  expect_no_message(stan_ns(".bef_model")("RE"))
  rm(list = ls(models, all.names = TRUE), envir = models)
  expect_message(stan_ns(".bef_model")("RE", quiet = FALSE), "up to date")
})

test_that("with cmdstanr 1.0.0 a model that is no longer current is made again", {
  calls <- local_fake_cmdstan_build()
  stan_ns(".bef_model")("RE")
  calls$current <- FALSE
  stan_ns(".bef_model")("RE")
  expect_length(calls$log, 2L)
})

test_that("with cmdstanr 1.0.0 force_recompile is passed to cmdstanr", {
  calls <- local_fake_cmdstan_build()
  stan_ns(".bef_model")("RE")
  stan_ns(".bef_model")("RE", force_recompile = TRUE)
  expect_identical(built_calls(calls), 2L)
  expect_true(calls$log[[2L]]$force_recompile)
})

test_that("with cmdstanr 1.0.0 the option cmdstanr_force_recompile is respected", {
  calls <- local_fake_cmdstan_build()
  withr::local_options(cmdstanr_force_recompile = TRUE)
  stan_ns(".bef_model")("RE")
  stan_ns(".bef_model")("RE")
  expect_length(calls$log, 2L)
  expect_identical(built_calls(calls), 2L)
  expect_null(calls$log[[2L]]$force_recompile)
})

test_that("with cmdstanr 1.0.0 an executable that does not run is compiled once more", {
  skip_on_os("windows")
  calls <- local_fake_cmdstan_build()
  write_damaged_build(stan_ns(".bef_stan_file")("RE"))

  model <- stan_ns(".bef_model")("RE")
  expect_length(calls$log, 2L)
  expect_false(calls$log[[1L]]$built)
  expect_true(calls$log[[2L]]$force_recompile)
  expect_true(stan_ns(".bef_exe_ok")(model$exe_file()))
})

test_that("with cmdstanr 1.0.0 an executable that still does not run is an error", {
  skip_on_os("windows")
  calls <- local_fake_cmdstan_build(write_exe = FALSE)
  write_damaged_build(stan_ns(".bef_stan_file")("RE"))

  err <- tryCatch(stan_ns(".bef_model")("RE"), error = identity)
  expect_s3_class(err, "bef_compile_failed")
  expect_match(conditionMessage(err), "does not run")
  expect_length(calls$log, 2L)
  expect_true(calls$log[[2L]]$force_recompile)

  # An executable that was just compiled on request is not compiled again.
  calls <- local_fake_cmdstan_build(write_exe = FALSE)
  write_damaged_build(stan_ns(".bef_stan_file")("RE"))
  err <- tryCatch(stan_ns(".bef_model")("RE", force_recompile = TRUE), error = identity)
  expect_match(conditionMessage(err), "does not run")
  expect_length(calls$log, 1L)
})

test_that("with cmdstanr 1.0.0 a failed compile is a bef_compile_failed error", {
  local_fake_cmdstan_build(compile_error = "stanc says no")
  err <- suppressMessages(tryCatch(stan_ns(".bef_model")("RE"), error = identity))
  expect_s3_class(err, "bef_compile_failed")
  expect_false(inherits(err, "bef_cmdstanr_interface"))
  expect_match(conditionMessage(err), "failed to compile")
  expect_match(conditionMessage(err$parent), "stanc says no")
})

test_that("one cache serves cmdstanr before and after 1.0.0, in either order", {
  root <- withr::local_tempdir()
  legacy <- local_fake_cmdstan(root = root)
  old <- stan_ns(".bef_model")("RE")
  expect_identical(compiled_calls(legacy), 1L)

  # An update of cmdstanr: the executable of the earlier versions stays, and
  # the new model is built beside it.
  build <- local_fake_cmdstan_build(root = root)
  new <- stan_ns(".bef_model")("RE")
  expect_identical(built_calls(build), 1L)
  expect_true(stan_ns(".bef_exe_ok")(old$exe_file()))
  expect_true(stan_ns(".bef_exe_ok")(new$exe_file()))
  expect_identical(
    normalizePath(dirname(dirname(new$exe_file()))),
    normalizePath(file.path(root, "cmdstanr-build"))
  )

  # A return to the earlier cmdstanr finds its executable and compiles nothing.
  again <- local_fake_cmdstan(root = root)
  model <- stan_ns(".bef_model")("RE")
  expect_identical(compiled_calls(again), 0L)
  expect_identical(model$exe_file(), old$exe_file())

  # And cmdstanr 1.0.0 once more reuses its own.
  build <- local_fake_cmdstan_build(root = root)
  stan_ns(".bef_model")("RE")
  expect_identical(built_calls(build), 0L)
})

test_that("a call that cmdstanr does not accept is reported as an interface error", {
  # The call of the earlier versions, made to cmdstanr 1.0.0.
  calls <- local_fake_cmdstan()
  testthat::local_mocked_bindings(
    .bef_cmdstan_model = fake_cmdstan_build(calls),
    .bef_cmdstanr_version = function() "1.0.0",
    .package = "bayesEfron"
  )
  err <- tryCatch(stan_ns(".bef_model")("RE"), error = identity)
  expect_s3_class(err, "bef_cmdstanr_interface")
  expect_s3_class(err, "bef_compile_failed")
  expect_identical(err$cmdstanr_version, "1.0.0")
  expect_match(conditionMessage(err), "cmdstanr (version 1.0.0)", fixed = TRUE)
  expect_match(conditionMessage(err$parent), "cannot both be supplied")

  # An argument that cmdstanr no longer has.
  local_fake_cmdstan(compile_error = "unused argument (compile = FALSE)")
  err <- tryCatch(stan_ns(".bef_model")("RE"), error = identity)
  expect_s3_class(err, "bef_cmdstanr_interface")
})

test_that("R's message about an unused argument is recognised in other languages", {
  is_interface <- stan_ns(".bef_is_interface_error")
  err <- tryCatch((function(a = 1) a)(compile = FALSE), error = identity)
  expect_true(is_interface(err))
  expect_false(is_interface(simpleError("stanc says no")))
  # The language cannot be changed when LC_ALL is C, and withr then warns.
  skip_if(Sys.getenv("LC_ALL") %in% c("C", "C.UTF-8", "POSIX"), "LC_ALL is C")
  for (language in c("en", "de", "fr", "ko")) {
    err <- withr::with_language(
      language,
      tryCatch((function(a = 1) a)(compile = FALSE), error = identity)
    )
    recognised <- withr::with_language(language, is_interface(err))
    expect_true(recognised, info = language)
  }
})

test_that("CmdStan that is not found is reported as such, before anything is compiled", {
  for (version in c("0.8.0", "1.0.0")) {
    calls <- local_fake_cmdstan_build()
    testthat::local_mocked_bindings(
      .bef_cmdstan_version = function() stop("CmdStan path has not been set yet."),
      .bef_cmdstanr_version = function() version,
      .package = "bayesEfron"
    )
    err <- tryCatch(stan_ns(".bef_model")("RE"), error = identity)
    expect_s3_class(err, "bef_cmdstan_missing")
    expect_s3_class(err, "bef_compile_failed")
    expect_match(conditionMessage(err), "CmdStan was not found")
    expect_match(conditionMessage(err), "install_cmdstan()", fixed = TRUE)
    expect_identical(grepl("2.37.0", conditionMessage(err), fixed = TRUE),
                     identical(version, "1.0.0"))
    expect_length(calls$log, 0L)
  }
})

# ---- The lock around a build -----------------------------------------------

test_that("with cmdstanr 1.0.0 the model is built under a lock, whose file is kept", {
  calls <- local_fake_cmdstan_build()
  model <- stan_ns(".bef_model")("RE")
  lock <- paste0(dirname(model$exe_file()), ".lock")
  expect_true(calls$log[[1L]]$locked)
  expect_length(ls(stan_ns(".bef_build_locks"), all.names = TRUE), 0L)
  expect_true(file.exists(lock))
  expect_false(dir.exists(lock))
})

test_that("a session waits while another session holds the lock", {
  skip_on_cran()
  dir <- file.path(withr::local_tempdir(), "model")
  # Another R process holds the lock for three seconds, notes that it is
  # done, and ends. The session enters only after that note.
  pid <- hold_lock_elsewhere(paste0(dir, ".lock"), 3)
  value <- stan_ns(".bef_with_build_lock")(
    dir, file.exists(attr(pid, "done")), wait = 60
  )
  expect_true(value)
})

test_that("a lock held for too long ends the wait, and a session that stopped leaves no lock", {
  skip_on_cran()
  dir <- file.path(withr::local_tempdir(), "model")
  lock <- paste0(dir, ".lock")
  pid <- hold_lock_elsewhere(lock, 120)

  err <- tryCatch(stan_ns(".bef_with_build_lock")(dir, "built", wait = 1), error = identity)
  expect_s3_class(err, "bef_compile_failed")
  expect_match(conditionMessage(err), "Another R session")
  expect_false(lock_free_elsewhere(lock))

  # The operating system releases the lock of a process that ends, also
  # when it is killed.
  end_process(pid)
  value <- stan_ns(".bef_with_build_lock")(dir, "built", wait = 60)
  expect_identical(value, "built")
  expect_true(file.exists(lock))
})

test_that("the lock is released after an error", {
  skip_on_cran()
  dir <- file.path(withr::local_tempdir(), "model")
  lock <- paste0(dir, ".lock")
  expect_error(stan_ns(".bef_with_build_lock")(dir, stop("stanc says no")), "stanc says no")
  expect_length(ls(stan_ns(".bef_build_locks"), all.names = TRUE), 0L)
  expect_true(file.exists(lock))
  expect_true(lock_free_elsewhere(lock))
})

test_that("a lock file that cannot be made, or that is a link, is an error", {
  root <- withr::local_tempdir()

  err <- tryCatch(
    stan_ns(".bef_with_build_lock")(file.path(root, "no", "such", "model"), "built"),
    error = identity
  )
  expect_s3_class(err, "bef_compile_failed")
  expect_match(conditionMessage(err), "could not be created or opened")

  # A folder where the lock file should be.
  dir <- file.path(root, "model")
  dir.create(paste0(dir, ".lock"))
  err <- tryCatch(stan_ns(".bef_with_build_lock")(dir, "built"), error = identity)
  expect_s3_class(err, "bef_compile_failed")
  expect_match(conditionMessage(err), "could not be created or opened")

  skip_on_os("windows")
  other <- file.path(root, "other")
  writeLines("x", other)
  link <- file.path(root, "linked")
  skip_if_not(isTRUE(suppressWarnings(file.symlink(other, paste0(link, ".lock")))))
  err <- tryCatch(stan_ns(".bef_with_build_lock")(link, "built"), error = identity)
  expect_s3_class(err, "bef_compile_failed")
  expect_match(conditionMessage(err), "is a link")
  expect_identical(readLines(other), "x")
})

test_that("a model folder or the folder cmdstanr-build that is a link is not written through", {
  skip_on_os("windows")
  for (link_at in c("model", "build")) {
    outside <- withr::local_tempdir()
    calls <- local_fake_cmdstan_build(root = withr::local_tempdir())
    dir <- stan_ns(".bef_build_dir")(stan_ns(".bef_stan_file")("RE"))
    link <- if (link_at == "model") dir else dirname(dir)
    dir.create(dirname(link), recursive = TRUE, showWarnings = FALSE)
    skip_if_not(isTRUE(suppressWarnings(file.symlink(outside, link))))

    err <- tryCatch(stan_ns(".bef_model")("RE"), error = identity)
    expect_s3_class(err, "bef_compile_failed")
    expect_match(conditionMessage(err), "is a link")
    expect_length(calls$log, 0L)
    expect_length(list.files(outside, all.files = TRUE, no.. = TRUE), 0L)
  }
})

test_that("a cache folder that cannot be made is an error", {
  root <- withr::local_tempdir()
  blocker <- file.path(root, "a-file")
  writeLines("x", blocker)
  calls <- local_fake_cmdstan_build(root = file.path(blocker, "cache"))
  err <- tryCatch(stan_ns(".bef_model")("RE"), error = identity)
  expect_s3_class(err, "bef_compile_failed")
  expect_match(conditionMessage(err), "could not be written")
  expect_length(calls$log, 0L)
})

test_that("where the file system has no locks, the model is made with a warning", {
  dir <- file.path(withr::local_tempdir(), "model")
  testthat::local_mocked_bindings(
    .bef_lock = function(path, wait) structure(FALSE, reason = "Operation not supported"),
    .package = "bayesEfron"
  )
  expect_warning(
    value <- stan_ns(".bef_with_build_lock")(dir, "built"),
    "(Operation not supported).*the model is prepared without one"
  )
  expect_identical(value, "built")
})

test_that("the reason that the system gave for a lock that cannot be taken is kept", {
  path <- file.path(withr::local_tempdir(), "model.lock")
  testthat::local_mocked_bindings(
    lock = function(path, ...) stop(sprintf("Cannot lock file: '%s': No locks available", path)),
    .package = "filelock"
  )
  lock <- stan_ns(".bef_lock")(path, 0)
  expect_false(lock)
  expect_identical(attr(lock, "reason"), "No locks available")
})

test_that("a model is not prepared a second time while this session prepares it", {
  skip_on_cran()
  dir <- file.path(withr::local_tempdir(), "model")
  with_lock <- stan_ns(".bef_with_build_lock")
  expect_no_warning(
    err <- tryCatch(with_lock(dir, with_lock(dir, "inner")), error = identity)
  )
  expect_s3_class(err, "bef_compile_failed")
  expect_match(conditionMessage(err), "already being prepared")
  expect_length(ls(stan_ns(".bef_build_locks"), all.names = TRUE), 0L)
  expect_true(lock_free_elsewhere(paste0(dir, ".lock")))
})

test_that("only cmdstanr's own messages about the build are dropped", {
  quietly <- stan_ns(".bef_without_build_messages")
  expect_silent(quietly({
    message("Model executable is up to date!")
    message("Compiling Stan program...")
    message("Recompiling:\n  - the Stan file changed")
  }))
  expect_message(quietly(message("Recompiling: clang++ error")), "clang\\+\\+ error")
  expect_message(quietly(message("Compiling Stan program failed")), "failed")
})

test_that("on Unix, a cache folder whose path has a backslash is refused before a build", {
  skip_on_os("windows")
  calls <- local_fake_cmdstan_build(root = file.path(withr::local_tempdir(), "a\\b"))
  err <- tryCatch(stan_ns(".bef_model")("RE"), error = identity)
  expect_s3_class(err, "bef_compile_failed")
  expect_match(conditionMessage(err), "has a backslash")
  expect_length(calls$log, 0L)
})

test_that("the test for links on Windows finds links, and not folders at the top of a drive", {
  skip_on_os("windows")
  is_link <- stan_ns(".bef_is_link")
  root <- withr::local_tempdir()
  dir.create(file.path(root, "real"))
  linked <- isTRUE(suppressWarnings(file.symlink(file.path(root, "real"), file.path(root, "link"))))
  top <- "/usr"
  testthat::local_mocked_bindings(.bef_is_windows = function() TRUE, .package = "bayesEfron")
  expect_false(is_link(file.path(root, "real")))
  expect_false(is_link(file.path(root, "absent")))
  if (dir.exists(top) && !nzchar(Sys.readlink(top))) {
    # Its folder, "/", ends in a slash, as "C:/" does.
    expect_false(is_link(top))
  }
  if (linked) {
    expect_true(is_link(file.path(root, "link")))
  }
})

test_that("on Windows a junction counts as a link", {
  skip_if_not(identical(.Platform$OS.type, "windows"), "Sys.junction() is only on Windows")
  is_link <- stan_ns(".bef_is_link")
  root <- withr::local_tempdir()
  dir.create(file.path(root, "real"))
  skip_if_not(isTRUE(suppressWarnings(Sys.junction(file.path(root, "real"), file.path(root, "junction")))))
  expect_true(is_link(file.path(root, "junction")))
  expect_false(is_link(file.path(root, "real")))
})

test_that("the compiler's messages are kept when the build messages are dropped", {
  local_fake_cmdstan_build(compile_error = "stanc says no")
  messages <- character()
  err <- withCallingHandlers(
    tryCatch(stan_ns(".bef_model")("RE"), error = identity),
    message = function(msg) {
      messages <<- c(messages, conditionMessage(msg))
      invokeRestart("muffleMessage")
    }
  )
  expect_s3_class(err, "bef_compile_failed")
  expect_true(any(grepl("the compiler stopped", messages)))
  expect_false(any(grepl("Compiling Stan program", messages)))
})
