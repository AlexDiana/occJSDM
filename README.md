# occJSDM

An R package for fitting a combined occupancy and joint species distribution model (**occJSDM**), optionally accounting for environmental and detection covariates, species traits, and for eDNA-style data, a two-stage observation process (false-negative and false-positive detection errors in the field and in the lab).

**occJSDM** is the follow-on to **occPlus**.

#### **N.B. This is [beta software](https://github.com/AlexDiana/occJSDM/releases), and we are still in bugfixing mode.** 

Validation is still in progress. Read the [Known limitations](#known-limitations) before relying on the results. Documentation, function reference and rendered lessons are on the [package website](https://alexdiana.github.io/occJSDM/).

## Installation

``` r
# install.packages("remotes")
remotes::install_github("AlexDiana/occJSDM", build_vignettes = TRUE)
```

Note the `build_vignettes = TRUE` -- without it, `remotes::install_github()` skips building vignettes by default, and `vignette("occJSDM-00-quickstart", package = "occJSDM")` will report that no vignette was found.

### Speed: use an optimised BLAS

The sampler spends most of its time in matrix products, and almost all of it once a fit has spatial coordinates, so the BLAS library that R uses decides how long a fit takes. R's own reference BLAS is slow: on an Apple M4 laptop, switching to Apple's Accelerate made a 900-site spatial fit about 25 times faster per iteration and the quickstart fit about 1.5 times faster ([profile](dev/profiling/2026-10-14-cpu-profile/REPORT.md)). Check which BLAS your R loads with `extSoftVersion()["BLAS"]` (or `sessionInfo()`).

- **macOS, CRAN build of R.** R ships both libraries, and a symlink in the R framework chooses between them. To use Accelerate, run the first command below in Terminal (the directory is writable by administrators, so `sudo` is not normally needed); the second command reverts to the reference BLAS. Afterwards `extSoftVersion()["BLAS"]` names Accelerate's `libBLAS.dylib`. Do not point the link at that system library yourself: the path exists only inside macOS's shared library cache, so R will not start; `libRblas.vecLib.dylib` is the shim R ships to reach it. Every R upgrade from the CRAN installer resets the link, so repeat the switch after upgrading. The R for macOS FAQ documents the switch and notes that Accelerate is outside the R project's control.

``` sh
cd /Library/Frameworks/R.framework/Resources/lib
ln -sf libRblas.vecLib.dylib libRblas.dylib   # Accelerate
ln -sf libRblas.0.dylib libRblas.dylib        # back to the reference BLAS
```

- **Linux.** Install R linked against OpenBLAS or Intel MKL (for example the `libopenblas-dev` package and `update-alternatives --config libblas.so.3` on Debian and Ubuntu, or the R builds that come with them).
- **Windows.** The CRAN build uses the reference BLAS; an OpenBLAS replacement for `Rblas.dll` is possible but outside what this package documents.

Results under different BLAS libraries agree to rounding error, not bit for bit, so a seeded fit is reproducible under one BLAS but will not match the same seed under another. With a threaded BLAS, set its thread limit to 1 (for Accelerate, `VECLIB_MAXIMUM_THREADS=1`) when you need the same numbers from run to run.

**Parallel chains.** To run chains on separate cores, set `ncores` in `MCMCparams`, for example `MCMCparams = list(nchain = 4, ncores = 4)`. `ncores` is the total core budget: four chains with `ncores = 4` run on four single-threaded workers, and `ncores = 8` gives each of the four workers two threads. The default, `ncores = 1`, runs the chains one after another. Every chain is seeded on its own, so under a single-threaded BLAS a seeded fit is identical whatever `ncores` says. For the same reason, and because the spatial Gram matrices are now formed with a symmetric BLAS routine, a seeded fit gives different numbers from version 0.1.1. See `?runOccJSDM`.

### Quickstart lesson

The [Quickstart](vignettes/occJSDM-00-quickstart.md) takes you from the input data through fitting and convergence checks to every main result, as figures and tables. 

The [Simulator guide](vignettes/simulateOccJSDMData.Rmd) shows how to simulate a survey whose truth you know. 

After installing occJSDM with vignettes, open them in R:

``` r
vignette("occJSDM-00-quickstart", package = "occJSDM")
vignette("simulateOccJSDMData", package = "occJSDM")
```

### Teaching lessons

The seven Lessons go into occJSDM's functions and theory in detail. (Lessons 0 and 1 have been reviewed line by line; Lessons 2 to 7 are first drafts awaiting review.)

- [Lesson 0 (optional): create and explore a simulated survey](vignettes/occJSDM-lesson-0.md). Where does the simulated survey that Lessons 2 to 4 analyse come from, and how can you simulate your own dataset?
- [Lesson 1: what occupancy models and joint species distribution models do](vignettes/occJSDM-lesson-1.md). If a survey did not detect a species, was it absent or missed? And what does modelling all the species together add? Worked mostly by hand.
- [Lesson 2: fit the model and compare its answers with truth](vignettes/occJSDM-lesson-2.md). How closely does occJSDM recover occupancy, what does detection error cost, and when does it wrongly believe or dismiss a positive detection?
- [Lesson 3: understand the model's outputs by comparing them with truth](vignettes/occJSDM-lesson-3.md). How far can each of occJSDM's outputs be trusted?
- [Lesson 4: predict occupancy at new sites and compare models](vignettes/occJSDM-lesson-4.md). How well does occJSDM predict occupancy at sites it has never seen, and can WAIC tell two models apart?
- [Lesson 5: compare four JSDMs with a community whose truth we know](vignettes/occJSDM-lesson-5.md). Does occJSDM's joint species distribution model do as well as gllvm, sjSDM and Hmsc when all four are given the same perfectly observed community?
- [Lesson 6: repeat the four-JSDM comparison across ten communities, with traits](vignettes/occJSDM-lesson-6.md). Does that comparison hold up across ten communities?
- [Lesson 7: spatial landscapes and survey design](vignettes/occJSDM-lesson-7.md). With 100 sites, how should they be placed if a spatial field is to be learned, and why does the beta recommend currently recommend not using the spatial field function?

### Working with posterior draws

`returnPosteriorDraws()` returns the raw MCMC draws of a parameter with the chains kept separate, so that you can check chain agreement yourself. See `?returnPosteriorDraws`.

### Optional assistant (MCP) pilot

An optional pilot exposes four tools (`validate_data`, `fit_model`, `diagnostics` and `summarise_fit`) to AI assistants through an MCP server. It is not needed to use the package. Since 16 November 2026 it pins occJSDM 0.3.2 (`v0.3.2-beta`); its short example fits are for testing execution rather than inference. Cloning this repository does not install it: follow the [installation guide](mcp/INSTALL.md) for your own Mac or Posit Cloud, and see the [pilot guide](mcp/README.md) for what it does and what has been tested.

## Known limitations

occJSDM is beta software and validation is still in progress. These limitations come from simulation studies of particular designs, so treat the numbers as examples rather than as the errors to expect in your own survey.

- **Earlier betas misplaced covariates in fits with one row per site; update and refit.** Up to version 0.3.0, a fit with one row per site (binary or continuous data) attached the occupancy covariates and coordinates to the wrong sites whenever the `Site` column was not in sorted order, for example `FHT1`, `FHT2`, ..., `FHT10`. Version 0.3.1 fixes this. Refit any such model with 0.3.1 or later. Fits with no `Site` column or with `Site` already sorted, and all occupancy and two-stage (eDNA) fits, were not affected. See [NEWS.md](NEWS.md).
- **The contamination priors assume careful field and laboratory practice.** The default priors favour low probabilities of field and laboratory contamination. High-contamination simulations deliberately challenge that assumption. Poor recovery in those scenarios documents sensitivity to a mismatch with the priors; it does not, by itself, establish a model or sampler defect. For a survey with substantial contamination, assess whether these priors are appropriate and check for disagreement between chains before interpreting pooled estimates. Under heavy contamination one species' chains can settle in a stable mirror-image explanation of the data (field contamination and real DNA swapped) that a single chain cannot reveal, and how often this happens is not known; see [When chains settle on two different explanations](vignettes/occJSDM-lesson-3.md#when-chains-settle-on-two-different-explanations) in Lesson 3. See the [stress-test interpretation](dev/simstudy/interval-calibration/REPORT.md).
- **Occupancy probabilities are pulled towards the middle.** Low probabilities are estimated too high and high ones too low. The bias is strongest with limited replication, and it appears even when the overall average is close to the truth. Under the fixed intercept prior (`b0_prior = "fixed"`, the default before 0.3.0), in non-spatial two-stage (eDNA) simulations at 100 sites (two field samples per site, six PCR replicates per primer), true probabilities below 20% were overestimated on average by about 17 to 20 percentage points and those above 80% underestimated by about 20 to 25, depending on contamination; more field samples or sites reduced this without removing it, and perfect presence/absence data still left about 10 points at both extremes. See the [current-code comparison](https://github.com/AlexDiana/occJSDM/blob/main/dev/simstudy/current-main-recheck/REPORT.md) and its [summary table](https://github.com/AlexDiana/occJSDM/blob/main/dev/simstudy/current-main-recheck/results/paired-summary.csv). The community-mean prior, now the default, removes most of the overestimation of a community in which most species are rare, but not the pull towards the middle. In spatial two-stage simulations with 100 sites, 10 species, 2 field samples per site and 3 PCR replicates per field sample, such a community's average occupancy was overestimated by 17 points under the fixed prior and underestimated by 5 under the community mean. The slope of estimated on true occupancy, which would be 1 with no pull, was 0.52 under the community mean against 0.27 under the fixed prior, and 0.50 against 0.44 in an ordinary community. More field samples per site reduce the pull: with the community mean the slope reached 0.85 at 10 field samples per site and 0.94 to 0.95 at 20, in both communities. See the [field-sample ladder report](https://github.com/AlexDiana/occJSDM/blob/archive/community-mean-ladder/dev/simstudy/community-mean-ladder-20261016/REPORT.md).
- **Widening the occupancy-baseline prior is not a general fix.** The experimental `listPriors$sigma_b0` option sets the prior standard deviation (SD) of each species' baseline occupancy on the logit scale; the default is 1 and larger values widen the prior. In simulations, SD 2, 3 and 5 reduced the overestimation of low probabilities, clearly in spatial binary presence/absence fits, slightly in non-spatial binary fits and by up to about 3 points in two-stage (eDNA) fits. In two-stage fits, however, they made the MCMC chains mix worse and increased the bias of probabilities between 20% and 80%, by under a point at SD 2 and by more at 3 and 5, so the default is unchanged. Occupancy-only and continuous fits were not tested. See the [study report](https://github.com/AlexDiana/occJSDM/blob/main/dev/simstudy/occupancy-intercept-prior/REPORT.md) and `?runOccJSDM`.
- **Stronger collection priors can hide real collection effects.** Tightening the prior on collection-covariate slopes below its default variance of 2 weakened real collection effects without fixing the occupancy bias. See the [archived bias recheck and prior comparisons](https://github.com/AlexDiana/occJSDM/blob/main/dev/simstudy/nonspatial-bias-recheck.md).
- **Field-contamination intervals remain sensitive to the prior.** `theta0` is the probability that DNA enters a field sample when the species is absent from the site. Its default stays at Beta(1,20). In targeted low-contamination, non-spatial simulations with ten communities per design, its 95% intervals contained the truth 97-98% of the time. Compared with historical Beta(1,30), the current prior gave intervals about 10-19% wider and reduced downward mean error; average absolute error differed little and its improvement was uncertain. These results do not establish general calibration, and some fits retained numerical diagnostic flags. Keep Beta(1,20) for the beta release; narrowing this prior to obtain 95% coverage in selected simulations is not supported by the study. See the [prior-sensitivity report](https://github.com/AlexDiana/occJSDM/blob/main/dev/simstudy/theta0-prior-mean/REPORT.md) and [Lesson 2](vignettes/occJSDM-lesson-2.md#why-keep-the-current-field-contamination-prior).
- **Interval coverage has not been established.** 95% posterior intervals for site-level occupancy probabilities can contain the truth less often than 95% of the time. With the fixed intercept prior (`b0_prior = "fixed"`, the default before 0.3.0) in the [occupancy-baseline prior study](https://github.com/AlexDiana/occJSDM/blob/main/dev/simstudy/occupancy-intercept-prior/REPORT.md), two-stage (eDNA) fits did so about 72% to 79% of the time for true probabilities below 20% or above 80% and 90% to 93% in between; in spatial binary fits the figures were about 45% to 47% and 68%. These figures have not yet been measured again under the community-mean prior that is now the default. Historical spatial continuous-response checks recorded undercoverage for `B0`; current clean non-spatial controls did not reproduce it. That concern is separate from field-contamination uncertainty. A full interval-calibration study remains planned after beta; see [the paper-study task](https://github.com/AlexDiana/occJSDM/blob/main/TODO.md#paper-and-broader-validation) and the [targeted interval follow-up](https://github.com/AlexDiana/occJSDM/blob/main/dev/simstudy/interval-calibration/REPORT.md).
- **Spatial fields are poorly recovered when sites are far apart relative to the spatial range.** In nine simulated spatial binary communities at 100 sites, the fitted fields were nearly flat: each site gave one presence/absence record per species, at the shortest range most sites had no neighbour with correlation above 0.5, and even a check given the true amplitude, range and coefficients reduced field error only about 6% below that of a flat field. Rare species were hardest, and the experimental half-Cauchy amplitude prior (`sigma_bs_prior`) did not help. See the [spatial-amplitude comparison](https://github.com/AlexDiana/occJSDM/blob/main/dev/simstudy/spatial-amplitude-prior/README.md) and its [diagnosis](https://github.com/AlexDiana/occJSDM/blob/main/dev/simstudy/spatial-amplitude-prior/diagnosis/REPORT.md).

- **Model selection is not validated.** `extractWAIC()` now defaults to an observed-data, site-level WAIC. Its reliability is still being validated, and a historical comparison of one-factor and two-factor fits carried substantial reliability warnings, so a lower score does not show that a model is the generating model or that its factor count is right. See [Lesson 4](vignettes/occJSDM-lesson-4.md) and the [integration validation](https://github.com/AlexDiana/occJSDM/blob/main/dev/simstudy/site-waic-validation.md#integration-validation-7-october-2026).
- **The count model is an experimental first stage.** Since 0.4.0, `countModel = list(occupancy = FALSE)` fits a plain negative binomial JSDM to counts of individuals (animals seen, specimens caught), with no occupancy part; see `?countModel`. It is the first step of a staged build, and the model with an occupancy part, which is the aim of that work, is not built. Its checks so far are on simulated data of one size (250 sites and 40 species), not a simulation study: intercepts and coefficients were recovered, and the sizes of species with mean counts below about 0.5 were not. `returnSizeSummary()` flags the sizes that are set mostly by the prior, and those sizes should not be interpreted. Do not use the count model for sequence read counts: in eDNA fits read counts are still converted to detections at a threshold. Continuous and binary responses are supported for JSDM-only models.
- **The shipped example fit has convergence flags.** `sampleresults` was refitted under per-chain seeding and retains some diagnostic flags, which the quickstart discloses. Use it to learn the workflow, not as an inference-ready result. See the [refit report](dev/release/2026-10-13-parallel-chains-refit/REPORT.md).

## How to cite

If you use `occJSDM`, please cite the methods paper describing the underlying two-stage occupancy model, and cite this repository for the specific software implementation/version used.

**Methods paper (primary citation):**

> Ji, Y., Diana, A., Li, X., Matechou, E., Griffin, J. E., Liu, S., Luo, M., Wu, C., Bai, R., Yao, C., Yin, T., Dong, F., Wu, F., Wang, K., Yu, Z., Chen, X., Jiang, X., Che, J., Yu, D. W., & Popescu, V. D. (2025). High Quality, Granular, Timely, Trustworthy and Efficient Vertebrate Species Distribution Data Across a 30,000 km<sup>2</sup> Protected Area Complex. *Ecology Letters*, *28*(12), e70302. <https://doi.org/10.1111/ele.70302>

**Software (secondary citation):**

> Diana, A., & Yu, D. W. (2026). occJSDM: Occupancy Joint Species Distribution Models (Version 0.4.0) [Computer software]. <https://github.com/AlexDiana/occJSDM>

A machine-readable citation is also available in [`CITATION.cff`](CITATION.cff) -- GitHub uses this to populate the "Cite this repository" button in the sidebar of the repo page.
