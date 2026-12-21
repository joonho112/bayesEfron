# Compile the Stan programs before the first fit

The first call to
[`bayes_efron_fit()`](https://joonho112.github.io/bayesEfron/reference/bayes_efron_fit.md)
compiles the Stan program, which can take up to a minute.
`bayes_efron_compile()` compiles it in advance, so that the first fit
starts sampling immediately. `bayes_efron_clear_cache()` deletes the
compiled models.

## Usage

``` r
bayes_efron_compile(model_family = "RE", quiet = TRUE, force_recompile = FALSE)

bayes_efron_clear_cache(scope = "all")
```

## Arguments

- model_family:

  Model family. Currently only `"RE"` is available.

- quiet:

  If `TRUE` (the default), the output of the compiler is not shown,
  except its messages about errors.

- force_recompile:

  If `TRUE`, compile the programs even if compiled models already exist.
  The new models replace the old ones in the cache, so other R sessions
  that use the same cache and are running the old ones can fail; give
  such work a cache of its own with `BAYESEFRON_CACHE_ROOT`.

- scope:

  What to delete. `"all"` (the default) deletes the compiled models from
  the cache. The other values are deprecated and are accepted with a
  warning: `"compiled_models"` is equivalent to `"all"`, `"session"`
  deletes no files and only makes the session load the compiled models
  again for the next fit, and `"lock_only"` does nothing.

## Value

`bayes_efron_compile()` invisibly returns the
[`cmdstanr::CmdStanModel`](https://mc-stan.org/cmdstanr/reference/CmdStanModel.html)
object for the current Stan program. `bayes_efron_clear_cache()`
invisibly returns the number of files that it deleted.

## Details

The package has two Stan programs: the current one, and the program of
version 0.3.0, which
[`bayes_efron_fit()`](https://joonho112.github.io/bayesEfron/reference/bayes_efron_fit.md)
runs only with `settings = "0.3.0"`. `bayes_efron_compile()` compiles
both.

Compiled models are stored in `tools::R_user_dir("bayesEfron", "cache")`
and reused in later sessions. A model is compiled again after an update
of the package's Stan file or of CmdStan. To store the models somewhere
else, e.g., on a cluster where the home directory is not writable, set
the environment variable `BAYESEFRON_CACHE_ROOT`. With cmdstanr 1.0.0
and later the models are kept in the folder `cmdstanr-build` inside that
directory. When several R sessions need a model that is not yet
compiled, one session compiles it and the others wait, for at most ten
minutes, and then use it. This needs a file system that supports file
locks; on one that does not, as on some network drives, the package
warns, and the sessions do not wait for one another. On some network
drives, sessions on different computers do not wait for one another
either, and there is no warning. On a cluster, call
`bayes_efron_compile()` once before the jobs start, so that they find
the models compiled. With earlier versions of cmdstanr each session
compiles its own copy, and nothing waits.

The cache is meant for one user. Keep it in a folder that no other user
or program changes, since the package cannot guard against a folder that
is replaced while a model is being compiled.

`bayes_efron_clear_cache()` deletes only the files that the package
wrote, and it leaves alone links and the models that another session is
preparing. On a file system without file locks it cannot tell which
models are being prepared, so it deletes those too, with a warning. A
fit that is running in another session when its model is deleted can
fail. It keeps the small files whose names end in `.lock`, with which
the sessions wait for one another.

`bayes_efron_compile()` requires the cmdstanr package and a working
installation of CmdStan.

## See also

[`bayes_efron_fit()`](https://joonho112.github.io/bayesEfron/reference/bayes_efron_fit.md)

## Examples

``` r
if (FALSE) { # \dontrun{
bayes_efron_compile()

# Delete the compiled models and compile again.
bayes_efron_clear_cache()
bayes_efron_compile()
} # }
```
