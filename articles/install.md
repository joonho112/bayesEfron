# Installing bayesEfron and CmdStan

This page goes through the installation one step at a time, from the
package to the first fit of a model, and then lists what to check when a
step fails. The commands are typed in the R console, except one for
macOS that is typed in a terminal.

## 1. Install the package

bayesEfron is installed from GitHub. With the remotes package:

``` r

install.packages("remotes")
remotes::install_github("joonho112/bayesEfron@v0.4.1")
```

`@v0.4.1` asks for this release. Without it, `install_github()` installs
the current state of the main branch.

R can also install the source archive of the release without remotes.
The packages that bayesEfron imports are then installed first:

``` r

install.packages(c("posterior", "checkmate", "rlang", "digest", "filelock", "ggplot2"))
install.packages(
  "https://github.com/joonho112/bayesEfron/archive/refs/tags/v0.4.1.tar.gz",
  repos = NULL, type = "source"
)
```

While it unpacks the archive, R may warn that it is “skipping pax global
extended headers”. The warning can be ignored.

Neither command builds the vignettes. They can be read on the [package
website](https://joonho112.github.io/bayesEfron/). To have them in R as
well, install knitr and rmarkdown, make sure that Pandoc is available
(RStudio includes it; otherwise see
<https://pandoc.org/installing.html>), and add `build_vignettes = TRUE`
to the call of `install_github()`.

## 2. Check the installation without CmdStan

The package includes the results of the fits that its examples and
vignettes use, so these run before cmdstanr and CmdStan are installed.
In a new R session:

``` r

library(bayesEfron)
packageVersion("bayesEfron")
site_summary(krw_fit)
plot_g(krw_fit)
```

[`site_summary()`](https://joonho112.github.io/bayesEfron/reference/site_summary.md)
returns one row for each of the 97 firms in `krw_discrimination`, and
[`plot_g()`](https://joonho112.github.io/bayesEfron/reference/plot_g.md)
draws the estimated distribution of their effects.

## 3. Install cmdstanr and CmdStan

To fit a model, bayesEfron needs the cmdstanr package and CmdStan, and
neither is on CRAN. Start a new R session for this step. The check above
loaded packages that the installation of cmdstanr may update, such as
posterior, and a session that has loaded the old version of a package
cannot use the new one. cmdstanr is installed from the repository of the
Stan team on r-universe:

``` r

install.packages("cmdstanr",
                 repos = c("https://stan-dev.r-universe.dev", getOption("repos")))
```

CmdStan is built from source, so it needs a C++ toolchain. To check
whether you have one:

``` r

cmdstanr::check_cmdstan_toolchain()
```

If the check reports a problem, install the toolchain:

- macOS: the Xcode command line tools. Type `xcode-select --install` in
  a terminal.
- Windows: Rtools for your version of R, from
  <https://cran.r-project.org/bin/windows/Rtools/>.
- Linux: `g++` and `make`, for example from the package
  `build-essential`.

Then build CmdStan. This takes several minutes, and `cores` sets the
number of processor cores the build may use:

``` r

cmdstanr::install_cmdstan(cores = 2)
cmdstanr::cmdstan_version()
```

`install_cmdstan()` installs the latest release of CmdStan. bayesEfron
needs cmdstanr 0.7.0 or later. cmdstanr 1.0.0 and later require CmdStan
2.37.0 or later; with an earlier version of cmdstanr, bayesEfron works
with CmdStan 2.34.0 or later. The versions with which this release was
tested are listed at the end of this page.

## 4. Fit a model

``` r

library(bayesEfron)
dat <- as_bef_data(krw_discrimination, site = "firm_name")
fit <- bayes_efron_fit(dat, seed = 20250807)
diagnose(fit)
```

The first call compiles the Stan program of bayesEfron, which can take
up to a minute.
[`bayes_efron_compile()`](https://joonho112.github.io/bayesEfron/reference/bayes_efron_compile.md)
does this in advance. The compiled model is kept in
`tools::R_user_dir("bayesEfron", "cache")` and used again in later
sessions. Where the home directory is not writable, as on some clusters,
set the environment variable `BAYESEFRON_CACHE_ROOT` to a directory that
is. With cmdstanr 1.0.0, sessions that start at once wait for one of
them to compile the model. This needs a file system with file locks; on
one without them, as on some network drives, bayesEfron warns, and
sessions that compile at the same time can fail. On some network drives,
sessions on different computers do not wait for one another, and there
is no warning. On a cluster, run
[`bayes_efron_compile()`](https://joonho112.github.io/bayesEfron/reference/bayes_efron_compile.md)
once before the jobs start, so that they find the models compiled. The
cache is meant for one user: each user needs a cache of their own, in a
folder that no other user or program changes. On Windows, where a file
path can have at most 260 characters unless long paths are enabled,
bayesEfron adds up to about 110 characters to this directory; if it lies
deep in the folder tree, choose a short one such as `C:/bef-cache`.

## 5. When a step fails

### Getting the source

- Both ways of installing the package download it from GitHub, so they
  need a connection to github.com.
- `install_github()` asks the GitHub API for the release. It sends a
  token if it finds one: the environment variable `GITHUB_PAT` or
  `GITHUB_TOKEN`, or a token kept by git’s credential store. If it stops
  with “Bad credentials”, GitHub did not accept that token. Remove the
  variable for the session, for example with
  `Sys.unsetenv("GITHUB_PAT")`, replace the stored token, or install
  from the source archive, which needs no GitHub account or token.
- If the error shows “Rate limit remaining: 0”, the hourly limit of
  requests to the GitHub API has been reached. The message gives the
  time at which the limit is reset.

### Installing the R packages

- If a package that bayesEfron imports fails to install, install it on
  its own with
  [`install.packages()`](https://rdrr.io/r/utils/install.packages.html)
  to see the error.
- If cmdstanr stops with “namespace ‘posterior’ 1.7.0 is already loaded,
  but \>= 1.8.0 is required” (the versions may differ), the session had
  loaded the old version of posterior before cmdstanr was installed.
  Restart R and run the command again.
- bayesEfron requires R 4.1.0 or later.
- Where no binary package is available for your version of R, R compiles
  the package from source, which needs the C++ toolchain described
  above.

### Building CmdStan

- Run
  [`cmdstanr::check_cmdstan_toolchain()`](https://mc-stan.org/cmdstanr/reference/install_cmdstan.html)
  again and resolve what it reports before calling `install_cmdstan()`.
- The first error in the output of `install_cmdstan()` usually names the
  tool that is missing.

### Compiling the model and fitting

- “CmdStan was not found”: install CmdStan with
  [`cmdstanr::install_cmdstan()`](https://mc-stan.org/cmdstanr/reference/install_cmdstan.html),
  or point cmdstanr to an existing installation with
  [`cmdstanr::set_cmdstan_path()`](https://mc-stan.org/cmdstanr/reference/set_cmdstan_path.html).
  cmdstanr 1.0.0 and later do not accept an installation older than
  2.37.0; install a newer one with `install_cmdstan()`.

- “CmdStan failed to compile the bayesEfron Stan model”: first check
  that cmdstanr can compile the example model of CmdStan.

  ``` r

  file <- file.path(cmdstanr::cmdstan_path(),
                    "examples", "bernoulli", "bernoulli.stan")
  mod <- cmdstanr::cmdstan_model(file)
  ```

  If this fails too, the problem lies in the toolchain or in the CmdStan
  installation. If it works, `bayes_efron_compile(quiet = FALSE)` shows
  the output of the compiler.

- “The installed cmdstanr (version …) does not accept the call that
  bayesEfron uses to prepare the model”: a newer release of cmdstanr has
  changed the way models are created. Please report this at
  <https://github.com/joonho112/bayesEfron/issues>. Until it is fixed,
  cmdstanr 0.8.0 can be installed from its source archive, in a new R
  session in which cmdstanr has not been loaded:

  ``` r

  install.packages(c("data.table", "jsonlite", "processx", "R6", "withr"))
  install.packages(
    "https://github.com/stan-dev/cmdstanr/archive/refs/tags/v0.8.0.tar.gz",
    repos = NULL, type = "source"
  )
  ```

## Versions tested

bayesEfron 0.4.1 was tested on macOS 26 (Apple silicon) with R 4.6.0 and
these versions of cmdstanr and CmdStan:

| cmdstanr | CmdStan           |
|:---------|:------------------|
| 1.0.0    | 2.38.0            |
| 0.8.0    | 2.36.0 and 2.38.0 |
