# Locating, compiling and reusing the Stan model.
#
# The compiled model is kept in a per-user cache directory and reused across
# sessions. Its name carries a hash of the Stan file, the CmdStan version and
# the machine architecture, so a change in any of them gives a new file.
#
# cmdstanr changed how models are built in version 1.0.0. Before it, the
# package names the executable itself and attaches it with `compile = FALSE`.
# From 1.0.0, `cmdstan_model()` compiles or reuses the executable before it
# returns, the executable is named after the Stan file, and only its folder
# can be chosen; the name described above is then the name of that folder,
# which lies in the subfolder "cmdstanr-build" of the cache. The two kinds
# never share a name, so a cache can hold both, as after an update of
# cmdstanr or a return to an earlier version.

# Models already attached in this session, keyed by the executable (before
# cmdstanr 1.0.0) or by its folder (1.0.0 and later).
.bef_models <- new.env(parent = emptyenv())

.bef_check_cmdstanr_installed <- function() {
  rlang::check_installed(
    "cmdstanr",
    reason = "to compile or run the bayesEfron Stan model"
  )
}

.bef_cmdstan_model <- function(...) {
  cmdstanr::cmdstan_model(...)
}

.bef_cmdstan_version <- function() {
  as.character(cmdstanr::cmdstan_version())
}

.bef_cmdstanr_version <- function() {
  as.character(utils::packageVersion("cmdstanr"))
}

# "legacy" for cmdstanr before 1.0.0, whose cmdstan_model() has a `compile`
# argument, "build" for 1.0.0 and later, where cmdstan_model() builds the
# executable, and "unknown" when cmdstan_model() lacks an argument that the
# package passes. The arguments are looked at rather than the version number,
# so that a development version of cmdstanr is classified by what it accepts.
.bef_cmdstanr_interface <- function(cmdstan_model = cmdstanr::cmdstan_model) {
  args <- names(formals(cmdstan_model))
  if (all(c("stan_file", "exe_file", "compile", "...") %in% args)) {
    return("legacy")
  }
  if (!"compile" %in% args &&
      all(c("stan_file", "dir", "quiet", "stanc_options", "force_recompile") %in% args)) {
    return("build")
  }
  "unknown"
}

# The version of CmdStan, or an error that says CmdStan was not found.
.bef_check_cmdstan_found <- function() {
  tryCatch(
    .bef_cmdstan_version(),
    error = function(err) {
      cmdstanr <- tryCatch(.bef_cmdstanr_version(), error = function(e) NA_character_)
      msg <- paste(
        "CmdStan was not found. Install it with `cmdstanr::install_cmdstan()`,",
        "or point cmdstanr to an existing installation with",
        "`cmdstanr::set_cmdstan_path()`."
      )
      if (!is.na(cmdstanr) && utils::compareVersion(cmdstanr, "1.0.0") >= 0) {
        msg <- paste(
          msg,
          "cmdstanr 1.0.0 and later do not accept CmdStan releases older than 2.37.0."
        )
      }
      .bef_abort(msg, "bef_cmdstan_missing", cmdstanr_version = cmdstanr,
                 parent = err)
    }
  )
}

# An error of cmdstan_model() that comes from the arguments it was given, as
# when cmdstanr changes its interface, rather than from compiling. R
# translates its message about unused arguments, so the translation in use
# is matched as well as the English text.
.bef_is_interface_error <- function(err) {
  unused <- vapply(1:2, function(n) {
    ngettext(n, "unused argument %s", "unused arguments %s", domain = "R")
  }, character(1))
  texts <- unique(c("unused argument", "cannot both be supplied",
                    sub(" *%s.*$", "", unused)))
  msg <- conditionMessage(err)
  any(vapply(texts[nzchar(texts)], grepl, logical(1), x = msg, fixed = TRUE))
}

.bef_abort_interface <- function(stan_file, parent = NULL) {
  version <- tryCatch(.bef_cmdstanr_version(), error = function(e) NA_character_)
  .bef_abort(
    sprintf(
      paste(
        "The installed cmdstanr (version %s) does not accept the call that",
        "bayesEfron uses to prepare the model. Please report this at",
        "https://github.com/joonho112/bayesEfron/issues."
      ),
      version
    ),
    "bef_cmdstanr_interface",
    cmdstanr_version = version,
    stan_file = stan_file,
    parent = parent
  )
}

.bef_abort_model_failed <- function(err, stan_file) {
  if (.bef_is_interface_error(err)) {
    .bef_abort_interface(stan_file, parent = err)
  }
  .bef_abort_compile_failed(
    "CmdStan failed to compile the bayesEfron Stan model.",
    stan_file = stan_file,
    parent = err
  )
}

.bef_is_windows <- function() {
  identical(.Platform$OS.type, "windows")
}

# The Stan programs of the package. "efron_mix" is the program of version
# 0.4. "efron_re" is the program of versions up to 0.3; it is kept exactly as
# it was, so that `settings = "0.3.0"` gives the draws of that version.
.bef_stan_programs <- function() {
  c("efron_mix", "efron_re")
}

.bef_stan_file <- function(model_family = "RE", program = "efron_re") {
  program <- match.arg(program, .bef_stan_programs())
  system.file("stan", paste0(program, ".stan"), package = "bayesEfron", mustWork = TRUE)
}

.bef_stan_file_sha256 <- function(stan_file) {
  digest::digest(stan_file, algo = "sha256", file = TRUE)
}

.bef_cache_dir <- function(create = TRUE) {
  dir <- Sys.getenv("BAYESEFRON_CACHE_ROOT", unset = "")
  if (!nzchar(dir)) {
    dir <- tools::R_user_dir("bayesEfron", which = "cache")
  }
  # Files are deleted with `expand = FALSE`, which would not replace "~".
  dir <- path.expand(dir)
  if (isTRUE(create)) {
    dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  }
  dir
}

# The name of a compiled model: the program, the first 12 characters of the
# SHA-256 of its Stan file, the CmdStan version and the architecture.
.bef_cache_key <- function(stan_file) {
  sprintf(
    "%s-%s-cmdstan%s-%s",
    tools::file_path_sans_ext(basename(stan_file)),
    substr(.bef_stan_file_sha256(stan_file), 1L, 12L),
    .bef_cmdstan_version(),
    R.version$arch
  )
}

# A name made by .bef_cache_key(), as a regular expression without anchors.
# The CmdStan version is written as cmdstanr checks it, with three numbers
# and perhaps a release candidate, as in "2.38.0-rc1".
.bef_cache_key_regex <- "efron_(re|mix)-[0-9a-f]{12}-cmdstan[0-9]+[.][0-9]+[.][0-9]+(-rc[0-9]+)?-[A-Za-z0-9_]+"

# Whether each path is a symbolic link or, on Windows, a junction. Sys.readlink()
# does not see junctions, so on Windows a path counts as a link when its full
# name differs from the full name of its folder followed by its own name.
# There a link to something that does not exist is not seen, nor a link that
# normalizePath() does not follow: it does not when the rights to open the
# path are missing, and on some network drives (see ?normalizePath).
.bef_is_link <- function(path) {
  if (!.bef_is_windows()) {
    # NA for a path that does not exist.
    target <- Sys.readlink(path)
    return(!is.na(target) & nzchar(target))
  }
  vapply(path, function(p) {
    if (!file.exists(p)) {
      return(FALSE)
    }
    real <- normalizePath(p, winslash = "/", mustWork = FALSE)
    # The full name of a drive, "C:/", ends in a slash.
    parent <- sub("/+$", "", normalizePath(dirname(p), winslash = "/", mustWork = FALSE))
    !identical(tolower(real), tolower(paste(parent, basename(p), sep = "/")))
  }, logical(1), USE.NAMES = FALSE)
}

# cmdstanr turns every backslash in a path into a slash. On Unix, where a
# backslash can be part of a folder's name, cmdstanr would then write the
# model elsewhere than in the folder that the package checks and locks.
.bef_check_no_backslash <- function() {
  dir <- .bef_cache_dir(create = FALSE)
  if (!startsWith(dir, "/")) {
    dir <- file.path(getwd(), dir)
  }
  if (!.bef_is_windows() && grepl("\\", dir, fixed = TRUE)) {
    .bef_abort_compile_failed(
      sprintf(
        paste(
          "The path of the cache folder, `%s`, has a backslash, which cmdstanr",
          "reads as a slash. Set the environment variable",
          "`BAYESEFRON_CACHE_ROOT` to a folder whose path has none."
        ),
        dir
      ),
      cache_dir = dir
    )
  }
  invisible(dir)
}

# Stops when a path that the package writes to is a link, since writing
# through it would change files elsewhere, which bayes_efron_clear_cache()
# then leaves alone.
.bef_check_not_link <- function(path) {
  link <- path[.bef_is_link(path)]
  if (length(link) > 0L) {
    .bef_abort_compile_failed(
      sprintf(
        paste(
          "`%s` is a link. bayesEfron does not write compiled models through",
          "links. Remove the link, or set the environment variable",
          "`BAYESEFRON_CACHE_ROOT` to another folder."
        ),
        link[[1L]]
      ),
      cache_dir = dirname(link[[1L]])
    )
  }
  invisible(path)
}

# Before cmdstanr 1.0.0: the executable, in the cache folder.
.bef_exe_file <- function(stan_file) {
  name <- .bef_cache_key(stan_file)
  if (.bef_is_windows()) {
    name <- paste0(name, ".exe")
  }
  file.path(.bef_cache_dir(), name)
}

# With cmdstanr 1.0.0 and later: the folder of the executable, in the
# subfolder "cmdstanr-build" of the cache. cmdstanr names the executable
# after the Stan file and writes its build record beside it.
.bef_build_root <- function() {
  file.path(.bef_cache_dir(), "cmdstanr-build")
}

.bef_build_dir <- function(stan_file) {
  file.path(.bef_build_root(), .bef_cache_key(stan_file))
}

# cmdstanr attaches to an executable without checking that it runs, so a
# damaged file would only fail at sampling time. On Unix the executable is
# asked for its build information; on Windows it needs CmdStan's libraries on
# the PATH to start, so only an empty file is detected there.
.bef_exe_ok <- function(exe) {
  if (!file.exists(exe) || file.size(exe) == 0) {
    return(FALSE)
  }
  if (.bef_is_windows()) {
    return(TRUE)
  }
  status <- tryCatch(
    suppressWarnings(system2(exe, "info", stdout = FALSE, stderr = FALSE)),
    error = function(err) 1L
  )
  identical(status, 0L)
}

.bef_model <- function(model_family = "RE",
                       force_recompile = FALSE,
                       quiet = TRUE,
                       program = "efron_re") {
  .bef_check_cmdstanr_installed()
  stan_file <- .bef_stan_file(model_family, program = program)
  .bef_check_cmdstan_found()
  interface <- .bef_cmdstanr_interface()
  if (identical(interface, "unknown")) {
    .bef_abort_interface(stan_file)
  }
  .bef_check_no_backslash()
  if (identical(interface, "build")) {
    return(.bef_build_model(stan_file, force_recompile = force_recompile, quiet = quiet))
  }
  exe <- .bef_exe_file(stan_file)

  if (isTRUE(force_recompile)) {
    unlink(exe, expand = FALSE)
  } else if (!is.null(.bef_models[[exe]]) && file.exists(exe)) {
    return(.bef_models[[exe]])
  }

  model <- NULL
  if (file.exists(exe)) {
    # compile = FALSE: installing the package gives the Stan file a new
    # modification time, and cmdstanr would otherwise recompile after every
    # installation.
    model <- tryCatch(
      .bef_cmdstan_model(stan_file, exe_file = exe, compile = FALSE),
      error = function(err) NULL
    )
    if (is.null(model) || !.bef_exe_ok(exe)) {
      unlink(exe, expand = FALSE)
      model <- NULL
    }
  }
  if (is.null(model)) {
    model <- .bef_compile_model(stan_file, exe, quiet = quiet)
  }

  .bef_models[[exe]] <- model
  model
}

.bef_compile_model <- function(stan_file, exe, quiet = TRUE) {
  # Compile under a name that only this process uses, then rename, so that no
  # other session can see a partly written file under the final name. The
  # process id goes before the extension to keep ".exe" last on Windows.
  tmp <- sub("(\\.exe)?$", sprintf("-%d\\1", Sys.getpid()), exe)
  model <- tryCatch(
    .bef_cmdstan_model(
      stan_file,
      exe_file = tmp,
      stanc_options = list("O1"),
      quiet = quiet
    ),
    error = function(err) .bef_abort_model_failed(err, stan_file)
  )
  if (!file.exists(tmp)) {
    .bef_abort_compile_failed(
      sprintf("The compiled model could not be written to `%s`.", dirname(exe)),
      cache_dir = dirname(exe)
    )
  }
  # If the rename fails, another session is running the existing file (this
  # happens on Windows); keep using the private copy in this session.
  if (isTRUE(suppressWarnings(file.rename(tmp, exe)))) {
    model$exe_file(exe)
  } else {
    exe <- tmp
  }
  if (!.bef_exe_ok(exe)) {
    unlink(exe, expand = FALSE)
    .bef_abort_compile_failed(
      "The compiled bayesEfron model does not run.",
      exe_file = exe
    )
  }
  model
}

# With cmdstanr 1.0.0 and later. cmdstan_model() compiles when there is no
# executable in the folder or when its build record does not match the Stan
# file, the stanc options or the CmdStan installation, and otherwise reuses
# the executable. The stanc options are the same in every call, since a
# change of them is a reason to compile again.
#
# cmdstanr replaces the executable and its build record one after the other
# and takes no lock, so two sessions that build into the same folder at once
# can fail or leave a model that no longer matches its file. The build is
# therefore done under a lock (.bef_with_build_lock()): a session that finds
# the lock taken waits, and then reuses the executable that the other
# session built. The folder of the model is made only under the lock, so
# that bayes_efron_clear_cache() cannot remove it during a build.
.bef_build_model <- function(stan_file, force_recompile = FALSE, quiet = TRUE) {
  dir <- .bef_build_dir(stan_file)
  forced <- isTRUE(force_recompile) || isTRUE(getOption("cmdstanr_force_recompile"))
  held <- .bef_models[[dir]]
  # A model whose Stan file changed in this session (the package was
  # installed again) cannot run, and is made again.
  if (!forced && !is.null(held) &&
      isTRUE(tryCatch(held$is_current(), error = function(err) FALSE))) {
    return(held)
  }
  root <- dirname(dir)
  .bef_check_not_link(root)
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  if (!dir.exists(root)) {
    .bef_abort_compile_failed(
      sprintf("The compiled model could not be written to `%s`.", root),
      cache_dir = root
    )
  }
  build <- function(force) {
    call <- function() {
      .bef_cmdstan_model(
        stan_file,
        dir = dir,
        stanc_options = list("O1"),
        quiet = quiet,
        # NULL leaves the decision to cmdstanr and its option
        # `cmdstanr_force_recompile`.
        force_recompile = if (isTRUE(force)) TRUE else NULL
      )
    }
    tryCatch(
      if (isTRUE(quiet)) .bef_without_build_messages(call()) else call(),
      error = function(err) .bef_abort_model_failed(err, stan_file)
    )
  }
  model <- .bef_with_build_lock(dir, {
    .bef_check_not_link(dir)
    dir.create(dir, showWarnings = FALSE)
    if (!dir.exists(dir)) {
      .bef_abort_compile_failed(
        sprintf("The compiled model could not be written to `%s`.", root),
        cache_dir = root
      )
    }
    model <- build(isTRUE(force_recompile))
    if (!.bef_exe_ok(model$exe_file())) {
      # An executable that was just compiled is not compiled once more.
      if (!forced) {
        model <- build(TRUE)
      }
      if (!.bef_exe_ok(model$exe_file())) {
        .bef_abort_compile_failed(
          "The compiled bayesEfron model does not run.",
          exe_file = model$exe_file()
        )
      }
    }
    model
  })
  .bef_models[[dir]] <- model
  model
}

# cmdstanr says whether it compiles or reuses the executable even with
# `quiet = TRUE` when the session is interactive. With `quiet = TRUE` these
# messages are dropped; the compiler's own messages, which explain why a
# build failed, are kept. A message is dropped only when it is one of
# cmdstanr's in full: the first two, or "Recompiling:" followed by the
# reasons, one per line.
.bef_build_messages <- c("Model executable is up to date!", "Compiling Stan program...")

.bef_without_build_messages <- function(code) {
  withCallingHandlers(
    code,
    message = function(msg) {
      text <- trimws(conditionMessage(msg))
      if (text %in% .bef_build_messages || startsWith(text, "Recompiling:\n  - ")) {
        invokeRestart("muffleMessage")
      }
    }
  )
}

# How long a session waits for another session's build of the same model.
# Compiling takes about a minute.
.bef_build_lock_seconds <- 600

# The lock files held by this session; tests read it to check that a model
# is built under its lock.
.bef_build_locks <- new.env(parent = emptyenv())

# Takes the lock on the file `path` with filelock, waiting at most `wait`
# seconds; the user can interrupt the wait. The operating system releases
# the lock when the session ends, also when R crashes, so a stopped session
# never leaves a lock behind. Returns the lock, NULL when another session
# held it for the whole time, or FALSE when the file could be opened but
# not locked, as on file systems without locks (some network file systems);
# the attribute "reason" of FALSE is the reason that the system gave. Stops
# when the lock file cannot be created or opened.
.bef_lock <- function(path, wait) {
  lock <- tryCatch(
    # The warning, from normalizePath(), comes with an error about the
    # folder of the lock file.
    suppressWarnings(
      filelock::lock(path, exclusive = TRUE, timeout = round(wait * 1000))
    ),
    error = function(err) err
  )
  if (inherits(lock, "error")) {
    text <- conditionMessage(lock)
    if (startsWith(text, "Cannot lock file")) {
      # The message is "Cannot lock file: '<path>': <reason>".
      return(structure(FALSE, reason = sub("^Cannot lock file: '.*': ", "", text)))
    }
    .bef_abort_compile_failed(
      sprintf(
        paste(
          "The file `%s`, with which R sessions wait for one another, could",
          "not be created or opened."
        ),
        path
      ),
      cache_dir = dirname(path),
      parent = lock
    )
  }
  lock
}

# `reason` is the attribute "reason" of what .bef_lock() returned. With
# `deleted = TRUE` the warning is about bayes_efron_clear_cache().
.bef_warn_no_lock <- function(path, reason, deleted = FALSE) {
  warning(
    sprintf(
      paste(
        "No file in `%s` could be locked (%s), as on file systems without",
        "file locks, such as some network drives, so %s without one. R",
        "sessions that prepare the same model at the same time can then fail.",
        "Set the environment variable `BAYESEFRON_CACHE_ROOT` to a local",
        "folder to avoid this."
      ),
      dirname(path), reason,
      if (isTRUE(deleted)) "the models were deleted" else "the model is prepared"
    ),
    call. = FALSE
  )
}

# Runs `code` while holding the lock on the file "<dir>.lock". The lock
# files are never deleted: a session waiting for a lock file that another
# session deletes would take a lock that no one else sees.
.bef_with_build_lock <- function(dir, code, wait = .bef_build_lock_seconds) {
  path <- paste0(dir, ".lock")
  # filelock gives a process a lock that it already holds, and a process
  # copied from it with fork (as by parallel::mcparallel()) takes it for its
  # own; neither may build the model a second time at once.
  if (exists(path, envir = .bef_build_locks, inherits = FALSE)) {
    .bef_abort_compile_failed(
      sprintf(
        paste(
          "The model in `%s` is already being prepared, by this R session or",
          "by the session that this process was copied from. Prepare it in a",
          "new R session."
        ),
        dir
      ),
      cache_dir = dirname(path)
    )
  }
  .bef_check_not_link(path)
  lock <- .bef_lock(path, wait)
  if (is.null(lock)) {
    .bef_abort_compile_failed(
      sprintf(
        paste(
          "Another R session has been preparing the model in `%s` for more",
          "than %d minutes. Wait until it has finished, or end it, and try",
          "again."
        ),
        dir, round(wait / 60)
      ),
      cache_dir = dirname(path)
    )
  }
  if (isFALSE(lock)) {
    .bef_warn_no_lock(path, attr(lock, "reason"))
  } else {
    .bef_build_locks[[path]] <- TRUE
    on.exit({
      rm(list = path, envir = .bef_build_locks)
      filelock::unlock(lock)
    }, add = TRUE)
  }
  force(code)
}

#' Compile the Stan programs before the first fit
#'
#' @description
#' The first call to [bayes_efron_fit()] compiles the Stan program, which
#' can take up to a minute. `bayes_efron_compile()` compiles it in advance,
#' so that the first fit starts sampling immediately.
#' `bayes_efron_clear_cache()` deletes the compiled models.
#'
#' @details
#' The package has two Stan programs: the current one, and the program of
#' version 0.3.0, which [bayes_efron_fit()] runs only with
#' `settings = "0.3.0"`. `bayes_efron_compile()` compiles both.
#'
#' Compiled models are stored in `tools::R_user_dir("bayesEfron", "cache")`
#' and reused in later sessions. A model is compiled again after an update
#' of the package's Stan file or of CmdStan. To store the models somewhere
#' else, e.g., on a cluster where the home directory is not writable, set
#' the environment variable `BAYESEFRON_CACHE_ROOT`. With cmdstanr 1.0.0 and
#' later the models are kept in the folder `cmdstanr-build` inside that
#' directory. When several R sessions need a model that is not yet
#' compiled, one session compiles it and the others wait, for at most ten
#' minutes, and then use it. This needs a file system that supports file
#' locks; on one that does not, as on some network drives, the package
#' warns, and the sessions do not wait for one another. On some network
#' drives, sessions on different computers do not wait for one another
#' either, and there is no warning. On a cluster, call
#' `bayes_efron_compile()` once before the jobs start, so that they find the
#' models compiled. With earlier versions of cmdstanr each session compiles
#' its own copy, and nothing waits.
#'
#' The cache is meant for one user. Keep it in a folder that no other user
#' or program changes, since the package cannot guard against a folder that
#' is replaced while a model is being compiled.
#'
#' `bayes_efron_clear_cache()` deletes only the files that the package
#' wrote, and it leaves alone links and the models that another session is
#' preparing. On a file system without file locks it cannot tell which
#' models are being prepared, so it deletes those too, with a warning. A fit
#' that is running in another session when its model is deleted can fail.
#' It keeps the small files whose names end in `.lock`, with which the
#' sessions wait for one another.
#'
#' `bayes_efron_compile()` requires the cmdstanr package and a working
#' installation of CmdStan.
#'
#' @param model_family Model family. Currently only `"RE"` is available.
#' @param quiet If `TRUE` (the default), the output of the compiler is not
#'   shown, except its messages about errors.
#' @param force_recompile If `TRUE`, compile the programs even if compiled
#'   models already exist. The new models replace the old ones in the cache,
#'   so other R sessions that use the same cache and are running the old
#'   ones can fail; give such work a cache of its own with
#'   `BAYESEFRON_CACHE_ROOT`.
#' @param scope What to delete. `"all"` (the default) deletes the compiled
#'   models from the cache. The other values are deprecated and are
#'   accepted with a warning: `"compiled_models"` is equivalent to `"all"`,
#'   `"session"` deletes no files and only makes the session load the
#'   compiled models again for the next fit, and `"lock_only"` does
#'   nothing.
#'
#' @return `bayes_efron_compile()` invisibly returns the
#'   `cmdstanr::CmdStanModel` object for the current Stan program.
#'   `bayes_efron_clear_cache()` invisibly returns the number of files
#'   that it deleted.
#'
#' @seealso [bayes_efron_fit()]
#'
#' @examples
#' \dontrun{
#' bayes_efron_compile()
#'
#' # Delete the compiled models and compile again.
#' bayes_efron_clear_cache()
#' bayes_efron_compile()
#' }
#'
#' @export
bayes_efron_compile <- function(model_family = "RE",
                                quiet = TRUE,
                                force_recompile = FALSE) {
  .bef_check_compile_arg(
    checkmate::assert_choice(model_family, choices = "RE"),
    arg = "model_family"
  )
  .bef_check_compile_arg(checkmate::assert_flag(quiet), arg = "quiet")
  .bef_check_compile_arg(
    checkmate::assert_flag(force_recompile),
    arg = "force_recompile"
  )
  models <- lapply(.bef_stan_programs(), function(program) {
    .bef_model(
      model_family = model_family,
      force_recompile = force_recompile,
      quiet = quiet,
      program = program
    )
  })
  invisible(models[[1L]])
}

#' @rdname bayes_efron_compile
#' @export
bayes_efron_clear_cache <- function(scope = "all") {
  old_scopes <- c("session", "compiled_models", "lock_only")
  .bef_check_compile_arg(
    checkmate::assert_choice(scope, choices = c("all", old_scopes)),
    arg = "scope"
  )
  if (scope %in% old_scopes) {
    warning(
      sprintf(
        "`scope = \"%s\"` is deprecated; call `bayes_efron_clear_cache()` without arguments.",
        scope
      ),
      call. = FALSE
    )
  }

  removed <- 0L
  kept <- list(busy = character(), unchecked = character())
  dir <- .bef_cache_dir(create = FALSE)
  if (scope %in% c("all", "compiled_models") && dir.exists(dir)) {
    result <- .bef_remove_compiled_models(dir)
    removed <- result$removed
    kept <- result[c("busy", "unchecked")]
  }
  if (!identical(scope, "lock_only")) {
    rm(list = ls(.bef_models, all.names = TRUE), envir = .bef_models)
  }

  text <- sprintf(
    "bayesEfron: removed %d cached file%s from %s.",
    removed, if (removed == 1L) "" else "s", dir
  )
  one <- function(names) length(names) == 1L
  if (length(kept$busy) > 0L) {
    text <- paste0(
      text,
      sprintf(
        "\n%s being prepared %s kept: %s.",
        if (one(kept$busy)) "A model that is" else "Models that are",
        if (one(kept$busy)) "was" else "were",
        paste(kept$busy, collapse = ", ")
      )
    )
  }
  if (length(kept$unchecked) > 0L) {
    text <- paste0(
      text,
      sprintf(
        "\n%s kept, since it could not be checked whether another R session is preparing %s: %s.",
        if (one(kept$unchecked)) "A model was" else "Models were",
        if (one(kept$unchecked)) "it" else "them",
        paste(kept$unchecked, collapse = ", ")
      )
    )
  }
  message(text)
  invisible(removed)
}

# Deletes what the package wrote into the cache folder `dir` and nothing
# else, since the folder may be one that the user chose and shares with
# other files. Files are recognised by their whole names, links are left
# alone, and a folder is removed only when it is empty. Returns the number
# of files deleted and the names of the models that were left in place:
# those that are being prepared ("busy") and those for which this could not
# be checked ("unchecked").
.bef_remove_compiled_models <- function(dir) {
  key <- .bef_cache_key_regex
  entries <- function(path) {
    list.files(path, full.names = TRUE, all.files = TRUE, no.. = TRUE)
  }
  # The files in `paths` whose names match `pattern`; folders and links are
  # never among them.
  matching <- function(paths, pattern) {
    paths[grepl(pattern, basename(paths)) & !dir.exists(paths) & !.bef_is_link(paths)]
  }
  # The folders in `paths` whose names match `pattern`, links excepted.
  folders <- function(paths, pattern) {
    paths[grepl(pattern, basename(paths)) & dir.exists(paths) & !.bef_is_link(paths)]
  }
  delete <- function(paths) {
    unlink(paths, expand = FALSE)
    sum(!file.exists(paths))
  }
  # file.remove() removes a folder only when it is empty, in one step. It
  # does not remove folders on Windows, where empty folders are kept.
  remove_if_empty <- function(path) {
    if (!.bef_is_windows() && dir.exists(path) && !.bef_is_link(path)) {
      suppressWarnings(file.remove(path))
    }
    invisible(NULL)
  }
  removed <- 0L

  # Before cmdstanr 1.0.0: an executable per model in the folder itself. A
  # copy whose name ends in a process id is written while compiling, and is
  # deleted only when it is older than the longest wait for a build, since
  # a session may still be writing it.
  top <- entries(dir)
  copies <- matching(top, paste0("^", key, "-[0-9]+([.]exe)?$"))
  age <- as.numeric(difftime(Sys.time(), file.mtime(copies), units = "secs"))
  removed <- removed + delete(c(
    matching(top, paste0("^", key, "([.]exe)?$")),
    copies[!is.na(age) & age > .bef_build_lock_seconds]
  ))

  # The folder "v1" of versions before 0.4.0: a model, its description and
  # its Stan file under a 64-character hash, and a lock file, which is
  # deleted only when files of that cache are beside it. A model was made
  # in a folder ".staging-<hex>" inside "v1", together with a temporary file
  # for its description, and the folder was left behind when R stopped
  # meanwhile.
  v1 <- file.path(dir, "v1")
  if (dir.exists(v1) && !.bef_is_link(v1)) {
    model <- "^[0-9a-f]{64}([.]exe|[.]meta[.]json|[.]stan)?$"
    inside <- entries(v1)
    old <- matching(inside, model)
    staging <- folders(inside, "^[.]staging-[0-9a-f]+$")
    for (folder in staging) {
      old <- c(old, matching(entries(folder), paste0(model, "|^[.]meta-[0-9a-f]+[.]json$")))
    }
    if (length(old) > 0L) {
      old <- c(old, matching(inside, "^[.]lock$"))
    }
    removed <- removed + delete(old)
    for (folder in staging) {
      remove_if_empty(folder)
    }
    remove_if_empty(v1)
  }

  # cmdstanr 1.0.0 and later: a folder per model in "cmdstanr-build", with
  # the executable, its build record and the files that cmdstanr writes
  # while it puts a new executable in place, whose names end in a random
  # hexadecimal number. A folder is emptied under its lock, so a model that
  # another session is preparing is skipped. The lock files are kept (see
  # .bef_with_build_lock()), and so is the folder "cmdstanr-build".
  #
  # empty() empties one folder. The lock is released when it returns, also
  # after an error. It returns the number of files deleted, with the
  # attribute "no_lock" when no lock could be taken, or "busy" or
  # "unchecked" when the folder is kept.
  empty <- function(folder) {
    path <- paste0(folder, ".lock")
    # A lock that this session holds, or that a process copied from it
    # takes for its own, would be taken again at once.
    if (exists(path, envir = .bef_build_locks, inherits = FALSE)) {
      return("busy")
    }
    if (dir.exists(path) || .bef_is_link(path)) {
      return("unchecked")
    }
    lock <- tryCatch(
      .bef_lock(path, wait = 0),
      bef_compile_failed = function(err) "unchecked"
    )
    if (is.null(lock)) {
      return("busy")
    }
    if (identical(lock, "unchecked")) {
      return(lock)
    }
    if (!isFALSE(lock)) {
      on.exit(filelock::unlock(lock), add = TRUE)
    }
    program <- sub("-.*$", "", basename(folder))
    ours <- paste0(
      "^(", program, "([.]exe)?",
      "|[.]", program, "([.]exe)?[.]cmdstanr[.]json",
      "|exe-new-[0-9a-f]+",
      "|[.]exe-new-[0-9a-f]+[.]cmdstanr[.]json([0-9a-f]+)?",
      "|exe-old-[0-9a-f]+",
      "|record-old-[0-9a-f]+)$"
    )
    n <- delete(matching(entries(folder), ours))
    remove_if_empty(folder)
    if (isFALSE(lock)) {
      attr(n, "no_lock") <- attr(lock, "reason")
    }
    n
  }
  root <- file.path(dir, "cmdstanr-build")
  busy <- character()
  unchecked <- character()
  no_lock <- character()
  if (dir.exists(root) && !.bef_is_link(root)) {
    for (folder in folders(entries(root), paste0("^", key, "$"))) {
      n <- empty(folder)
      if (identical(n, "busy")) {
        busy <- c(busy, basename(folder))
      } else if (identical(n, "unchecked")) {
        unchecked <- c(unchecked, basename(folder))
      } else {
        no_lock <- c(no_lock, attr(n, "no_lock"))
        removed <- removed + as.integer(n)
      }
    }
  }
  if (length(no_lock) > 0L) {
    .bef_warn_no_lock(file.path(root, "x"), no_lock[[1L]], deleted = TRUE)
  }
  list(removed = removed, busy = busy, unchecked = unchecked)
}

.bef_check_compile_arg <- function(expr, arg) {
  tryCatch(
    {
      force(expr)
      invisible(TRUE)
    },
    error = function(err) {
      .bef_abort_invalid_args(
        sprintf("`%s` is not valid: %s", arg, conditionMessage(err)),
        arg = arg,
        parent = err
      )
    }
  )
}
