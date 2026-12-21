# Other R processes for the tests of the build locks. A lock taken in the
# test session itself cannot stand for another session's lock, since a
# process can always take a lock that it already holds.

# Runs an R script in another process with the library paths of this one.
# The process writes its error output to the file `errors`.
rscript_elsewhere <- function(lines, args, wait, errors) {
  script <- tempfile("bef-lock-", fileext = ".R")
  writeLines(c(
    "args <- commandArgs(TRUE)",
    ".libPaths(c(strsplit(args[[1L]], .Platform$path.sep, fixed = TRUE)[[1L]], .libPaths()))",
    "args <- args[-1L]",
    lines
  ), script)
  withr::with_envvar(
    # R CMD check sets R_TESTS for its own sessions, not for this one.
    c(R_TESTS = NA),
    system2(
      file.path(R.home("bin"), "Rscript"),
      c("--vanilla", shQuote(script),
        shQuote(paste(.libPaths(), collapse = .Platform$path.sep)),
        vapply(args, shQuote, character(1))),
      wait = wait, stdout = if (wait) TRUE else FALSE, stderr = errors
    )
  )
}

read_text <- function(path) {
  if (file.exists(path)) paste(readLines(path, warn = FALSE), collapse = "\n") else ""
}

# Ends the process `pid` and waits, at most five seconds, until it has ended.
# A process started by hold_lock_elsewhere() is ended only once, so that a
# process id that the system may since have given to another process is not
# signalled again.
end_process <- function(pid) {
  state <- attr(pid, "state")
  if (!is.null(state)) {
    if (state$ended) {
      return(invisible())
    }
    state$ended <- TRUE
  }
  pid <- as.integer(pid)
  if (.Platform$OS.type == "windows") {
    tools::pskill(pid)
    Sys.sleep(0.5)
    return(invisible())
  }
  tools::pskill(pid, tools::SIGKILL)
  start <- Sys.time()
  # Signal 0 only asks whether the process is there.
  while (isTRUE(tools::pskill(pid, 0L)) &&
         difftime(Sys.time(), start, units = "secs") < 5) {
    Sys.sleep(0.05)
  }
  invisible()
}

# Starts another R process that takes the lock on the file `path` and holds
# it for `seconds`, or until it is ended; after `seconds` it writes a file,
# whose path is the attribute "done" of the result, and ends. Returns the
# process id once the lock is held; the process is ended when the calling
# test ends, unless it has ended by itself or end_process() has ended it.
# Stops when the process fails, or has not taken the lock after 60 seconds.
hold_lock_elsewhere <- function(path, seconds, env = parent.frame()) {
  signal <- tempfile("bef-held-")
  beside <- function(suffix) paste0(signal, suffix)
  rscript_elsewhere(
    c(
      "writeLines(as.character(Sys.getpid()), paste0(args[[2L]], \".pid\"))",
      "tryCatch({",
      "  lock <- filelock::lock(args[[1L]], exclusive = TRUE, timeout = 60000)",
      "  if (is.null(lock)) stop(\"the lock was not free for 60 seconds\")",
      "  writeLines(as.character(Sys.getpid()), paste0(args[[2L]], \".tmp\"))",
      "  file.rename(paste0(args[[2L]], \".tmp\"), args[[2L]])",
      "}, error = function(err) {",
      "  writeLines(conditionMessage(err), paste0(args[[2L]], \".failed\"))",
      "  quit(status = 1)",
      "})",
      "Sys.sleep(as.numeric(args[[3L]]))",
      "writeLines(\"done\", paste0(args[[2L]], \".done\"))"
    ),
    c(path, signal, seconds),
    wait = FALSE,
    errors = beside(".errors")
  )
  start <- Sys.time()
  while (!file.exists(signal)) {
    failed <- file.exists(beside(".failed"))
    if (failed || difftime(Sys.time(), start, units = "secs") > 60) {
      if (!failed && file.exists(beside(".pid"))) {
        end_process(as.integer(readLines(beside(".pid"))))
      }
      stop("The other R process did not take the lock. ",
           read_text(beside(".failed")), " ", read_text(beside(".errors")))
    }
    Sys.sleep(0.1)
  }
  state <- new.env()
  state$ended <- FALSE
  pid <- structure(as.integer(readLines(signal)), done = beside(".done"), state = state)
  # A process that has written its file "done" ends by itself.
  withr::defer(if (!file.exists(beside(".done"))) end_process(pid), envir = env)
  pid
}

# Whether another R process can take the lock on the file `path` at once.
# Stops when that process gives no answer.
lock_free_elsewhere <- function(path) {
  errors <- tempfile("bef-lock-errors-")
  out <- rscript_elsewhere(
    c(
      "lock <- filelock::lock(args[[1L]], exclusive = TRUE, timeout = 0)",
      "cat(if (is.null(lock)) \"held\" else \"free\")"
    ),
    path,
    wait = TRUE,
    errors = errors
  )
  if (!identical(out, "free") && !identical(out, "held")) {
    stop("The other R process gave no answer. ", read_text(errors))
  }
  identical(out, "free")
}
