# occJSDM MCP pilot

This optional server lets Posit Assistant request four fixed operations from the existing R package. The Python server transports requests and records artifacts; R performs the statistical calculations. Ordinary occJSDM installation does not require Python or this server.

The local implementation passed independent verification and real stdio calls on macOS arm64. The original independent suite passed 37 tests; the earlier implementation suite passed 66 before the verifier's import-only repair. All 19 acceptance cases passed in both the development environment and a fresh Python environment with a separately restored R library. Complete native fits and CSV tables matched the direct R references exactly. Mac R restoration used documented dependency archives and rebuilt occJSDM from source. Doug subsequently restored the runtime and ran all four tools on Posit Cloud Linux; [the Cloud report](reports/cloud-pilot.json) records user-reported native agreement and resource measurements. The [model review](reports/comparison-review.md) covers one unscored rehearsal each for DeepSeek with direct R, DeepSeek with MCP and Sonnet with direct R. A controlled comparison and approved workshop adoption remain pending.

## What students can request

- Check whether an RDS file contains eligible `info`, `OTU` and optional `traits` components, using specified occupancy and collection covariates.
- Fit a non-spatial binary, occupancy or two-stage model with explicit settings and an R seed, optionally with satellite embedding columns as occupancy covariates (experimental).
- Inspect convergence screening for a completed `fit_id`, with a complete diagnostic CSV saved locally.
- Summarise baseline occupancy draws for that fit, with diagnostic qualifications and a complete summary CSV.

For example: "Check `inputs/my_data.rds`. Use `X_psi.EnvCov.1` and `X_psi.EnvCov.2` for occupancy and `X_theta` for collection. Explain any problems before fitting." The conversational model receives the tool names, descriptions and argument schemas, then produces a structured tool request. The server rejects unsupported or unknown options. It has no arbitrary R-code execution tool.

A fitting request explicitly supplies this `options` object and `seed`, together with `data_path`:

```json
{
  "occCovariates": ["X_psi.EnvCov.1", "X_psi.EnvCov.2"],
  "collCovariates": ["X_theta"],
  "threshold": 1,
  "listParams": {"n_factors": 2},
  "MCMCparams": {"nchain": 2, "nburn": 20, "niter": 20, "nthin": 1}
}
```

These 20/20 settings are a transport test, unsuitable for ecological inference. A real analysis needs an appropriate MCMC schedule and inspection of its diagnostics. The server does not shorten a requested schedule to meet its deadline.

## Data and interpretation

Input RDS files hold the native list accepted by occJSDM. `info` has one row per observation/PCR replicate; `OTU` is a numeric matrix with corresponding rows and named species columns. `traits`, if supplied, has named species rows. Replication in `Site` and `Sample` determines which model the package infers. Read counts in replicated models are thresholded by the native package.

The server checks identifiers, dimensions, selected covariates and conflicts within a site/sample. It reports problems rather than repairing the data. Missing observations are supported only where the pinned native two-stage route supports them. Binary data, with one row per site, may list the sites in any order: since occJSDM 0.3.1 every per-site result of such a fit follows the row order of `info`, and the fit names its sites by `Site`. Pins before v0.3.2 rejected binary data whose `Site` column was not in sorted order, because the package then attached covariates to the wrong sites. Single-species binary and two-stage data both fit. Continuous-response JSDMs, spatial fitting, predictions, plots and simulation are outside these four tools.

The pinned occJSDM 0.4.1 has two options that these tools do not offer: smooth curves for chosen occupancy covariates (`splineVars`) and the experimental model for counts of organisms (see `?countModel`). `fit_model` accepts only `n_factors` and `embeddingVars` in `listParams` and rejects any other entry, so use those options from R.

A fit made with this pin does not reproduce, from the same seed, a fit made with an earlier one. occJSDM 0.4.0 corrected the Polya-Gamma draw in cells where a species is almost certainly absent or present, a defect in every earlier beta, and 0.4.1 made non-spatial fits about 2.5 times faster per iteration in a benchmark with 829 species, with draws that differ at round-off. In the package's own example the correction moved no estimate by more than two seeds differ. The model and default priors are unchanged.

`diagnostics` screens the selected coefficient blocks returned by `returnConvergenceDiagnostics()`, not every latent variable or model assumption. It counts `rhat > 1.01`, `ess < 400` and unavailable values separately. Unavailable values are JSON null, never a pass. ESS can exceed the number of retained draws; it does not prove convergence. Poor diagnostics in a tiny test do not identify their sole cause or rule out model/data problems.

`summarise_fit` reports intercept-based baseline occupancy draws from `returnOccupancyRates()`. These are neither observed detection frequencies nor the occupancy probability for a particular site. Successful tool execution does not establish calibrated intervals or remove the package's beta limitations.

Each call writes fresh files below the configured project's `artifacts/calls/`. A fit is published only after native RDS read-back succeeds. Its manifest records input/artifact hashes, source revision, seed, requested/effective settings and runtime information. `input_path` identifies the original file; `input_sha256` hashes the preserved bytes passed to R. The immutable copy is `input.rds` beside the returned fit RDS. Preserve it if the original may change. Later calls use the server-owned `fit_id`. Preserve that identifier and the returned RDS path. Reload the native fit in R with `readRDS()` on that path.

## Fits with a satellite embedding (experimental)

`fit_model` can use a satellite embedding, a block of numeric columns with one row of values per site, as occupancy covariates. Put the embedding columns in `info`, name them in `listParams$embeddingVars`, and name them again in `occCovariates` beside any measured covariates, as `runOccJSDM()` itself requires. The package then fits them under its grouped prior; a column named only in `occCovariates` is treated as an ordinary measured covariate. Pass the same `embeddingVars` to `validate_data`, which checks that the columns are numeric and vary across sites and that there is more than one species. The prior's own settings keep their defaults. Read `?"grouped-prior"` before using the results: the prior is experimental and has not been through its validation study.

```json
{
  "occCovariates": ["elevation", "emb_01", "emb_02", "emb_03"],
  "collCovariates": [],
  "threshold": 1,
  "listParams": {"n_factors": 2, "embeddingVars": ["emb_01", "emb_02", "emb_03"]},
  "MCMCparams": {"nchain": 4, "nburn": 5000, "niter": 5000, "nthin": 1, "ncores": 4}
}
```

- **Schedule and time.** The package advises at least four chains of 5,000 + 5,000 iterations. A binary fit of 48 species at 256 sites with 64 embedding columns took 4.5 minutes on that schedule with `ncores` 4 on the Mac build host in Low Power Mode, so expect about 18 minutes on one core. `diagnostics` and `summarise_fit` then took just over a minute each. A cloud machine took about 0.05 seconds per iteration per chain, which would be about 8 minutes on four cores and over half an hour on one. The server's default deadline is 600 seconds. Raise `P2A_TIMEOUT_SECONDS` in the settings entry, for example to `7200`, and restart Assistant before a full-length fit. `ncores` in `MCMCparams` runs the chains at the same time and does not change the fit.
- **Memory.** Every draw of every coefficient is kept. For the fit above, saved as a 754 MB file, memory use peaked at 3.5 GB or more over all processes while fitting and at 3.8 GB in `summarise_fit`. Check that a Cloud project has that much before starting. Use grows with species times embedding columns times kept draws. Use R directly for many species.
- **Diagnostics.** R-hat and ESS of single embedding coefficients do not test convergence under this prior, so `diagnostics` leaves them out of its counts and preview (they stay in the CSV) and adds `grouped_convergence`, the result of `returnGroupedConvergence()`. Its verdict `review` means that a person should look at the flagged checks, not that the fit failed. Expect it: the simulated fit above, on the full advised schedule, was marked `review` because the chains disagreed about the scales and, narrowly, about the measured coefficients.
- **Summary.** `summarise_fit` adds `embedding_share`, from `returnEmbeddingShare()`: for each species, the share of the occupancy covariates' contribution that comes from the embedding. For the gradients, community responses and maps, load the saved fit in R.
- **Model type.** The sampler steps that help this prior mix exist only for binary data. The tools accept occupancy and two-stage data as the package does, with a warning.

## Runtime and startup

The tested build host uses macOS arm64, R 4.6.1, renv 1.2.3, Python 3.12.13 and FastMCP 4.0.3. Doug's earlier Cloud checks used Linux, R 4.6.1 and Python 3.12.11. This wrapper needs Python 3.11 or later because its hashing uses `hashlib.file_digest`; FastMCP's own metadata requires 3.10 or later. The pinned Python runtime closure is `src/requirements.txt`; the dedicated R lock is `r-runtime/renv.lock`. The lock records R 4.6.1. Its recommended packages (boot, cluster, foreign, Matrix, mgcv, nlme, rpart, survival) are pinned to the versions R 4.6.1 ships with, because the older Matrix does not compile against R 4.6; all other dependency pins are unchanged from the October pilot.

The scientific source is occJSDM [v0.4.1-beta](https://github.com/AlexDiana/occJSDM/releases/tag/v0.4.1-beta), commit `603b35e8420efc1b6bb2c16df45aeab3e76a5fdf`. The source archive and dependency caches are local build payloads, excluded from Git. A copied source folder alone is not an installed runtime. See `r-runtime/README.md` for the retained source archive, its hash and restoration requirements. A fresh checkout must supply the source payload before restoring; `reports/cloud-transfer/build_bundle.py` packs it into `dist/occJSDM-cloud-pilot-v0.4.1.zip`. Changing the scientific revision requires rebuilding and comparing the native references, as recorded in `reports/repin-v0.4.1.json` and, for earlier pins, `reports/repin-v0.3.2.json` and `reports/repin-v0.3.0.json`. Chains run one after the other unless `ncores` in `MCMCparams` says otherwise; a fit is the same whatever `ncores` says, so this changes only the time taken. The workshop's dhole fit (one species, 101 sites, 5,000 + 5,000 iterations, two chains) took about 10 seconds on the build host at the v0.3.0 pin, 13 to 24 seconds at the v0.3.2 pin on a host busy with other work, and about 21 seconds at the v0.4.1 pin on the same host in Low Power Mode.

From this `paper2agent/` directory, after restoring the selected R runtime and installing Python dependencies, the launcher uses:

```sh
P2A_PROJECT_ROOT="$PWD" \
P2A_R_PROJECT="$PWD/r-runtime" \
P2A_RSCRIPT=Rscript \
P2A_TIMEOUT_SECONDS=600 \
./occJSDM-env/bin/python src/occJSDM_mcp.py
```

This is a stdio MCP process, normally launched by Assistant. It waits for protocol input. Native R output goes to local log files rather than protocol stdout.

`P2A_PROJECT_ROOT` confines input and artifact paths. Set it to the student's project root, for example `/cloud/project`, if data are outside the server subfolder. Parent traversal and symlink escapes are rejected. `P2A_R_PROJECT` selects an absolute restored R runtime; untracked user-library fallback is prohibited. `P2A_RSCRIPT` selects the Rscript executable. `P2A_TIMEOUT_SECONDS` is an operator-controlled deadline; timed-out or cancelled children are terminated and reaped, with no completed fit published.

## Posit Cloud handoff

Doug performs Cloud checks in his own authenticated browser. No credentials are needed by the local conversion workflow.

For a controlled model trial, use the prepared student-project export and add only the MCP source, runtime files, retained scientific source payload and reviewed teaching instructions. Exclude `reports/`, `notebooks/`, grading notes, tests and saved answer references from the student project. Copying this full development workspace would expose the comparison answers.

After the pilot files and retained scientific source payload are present in Cloud, check Python/R versions, create `occJSDM-env`, install `src/requirements.txt`, and restore into a new R runtime with `r-runtime/restore-runtime.R`. Do not copy Mac installed libraries into Linux. Record installation output, compiler flags and resource allocation. Native compilation needs the R/C++ toolchain and package system dependencies; its RAM cost differs from the lightweight MCP transport.

The Cloud setup sequence is below, and [the installation guide](../INSTALL.md) gives the same steps with the Mac route. Doug reported successful dependency installation and runtime restoration of the earlier pin on 5 October 2026. He reported the same for the v0.3.0 runtime on 5 November 2026, with a restore of about 13 minutes and Session 2's three tool calls working; no evidence record for that report is kept here. No record exists of the v0.3.2 runtime being restored on Cloud, and the v0.4.1 runtime has not yet been restored there. The source payload must already be at `r-runtime/renv/cellar/occJSDM/occJSDM_0.4.1.tar.gz` and match `r-runtime/source-provenance.json`; `cloud-r-runtime` must be new or empty. Do not rerun restoration into an already completed runtime.

```sh
cd /cloud/project/mcp/paper2agent
python3 --version
python3 -c 'import sys; assert sys.version_info >= (3, 11), "Python >=3.11 required"'
Rscript --version
python3 -m venv occJSDM-env
./occJSDM-env/bin/python -m pip install -r src/requirements.txt
Rscript --vanilla r-runtime/restore-runtime.R "$PWD/cloud-r-runtime"
```

The client entry is `class/posit-assistant-settings.template.json`. Merge it into the project's `.posit/assistant/settings.json` after adjusting the paths to the actual restored runtime. Trust the project workspace in Assistant before expecting project-defined servers to load; untrusted workspaces omit those servers. Send `/mcp` to open Assistant's Session information panel, whose MCP Servers section shows whether occJSDM is Connected; it does not list the tools, so confirm those by asking the model which occJSDM tools it has (checked on 5 November 2026). Doug registered the server and supplied a Connected screenshot, followed by successful calls to all four tools. The template's 30000 ms timeout concerns server connection; the 600-second environment setting controls native operations. See [Posit Assistant's local MCP and workspace-trust documentation](https://assistant.posit.co/docs/reference/mcp-servers/).

`class/non-ai-workflow.R` provides the ordinary R fallback. Adjust its example input path and covariates first. Its syntax has been checked locally; the complete script with student data is a separate Cloud rehearsal.

For each new installation, verify that this server advertises exactly `validate_data`, `fit_model`, `diagnostics` and `summarise_fit`. Assistant namespaces MCP tools as `mcp__occJSDM__<tool-name>`; other Assistant tools may also remain available. Run a complete synthetic short-fit workflow, then an independently prepared input. Record the returned fit ID, native artifacts and full diagnostic counts, plus installation/startup failures, latency and project resources. Doug's recorded pilot completed both workflows, a native CSV audit and a same-settings fit comparison. A longer 5000/5000 fit also completed within the deadline, but 26 of 130 selected coefficient rows failed at least one diagnostic screen. Execution success does not establish an inference-ready teaching schedule. [Posit documents the client tool namespacing](https://assistant.posit.co/docs/reference/mcp-servers/).

Keep OpenRouter credentials in Assistant's credential settings. The MCP process does not require a model API key. The approved named-model trial cap is US$5. The retained dashboard checkpoints show US$2.65 total spending, with US$0.17 during the combined DeepSeek MCP execution/teaching periods and US$1.28 during the Sonnet direct-R period. These rounded dashboard changes are not exclusive request receipts and do not establish a matched cost advantage. See the [rehearsal review](reports/comparison-review.md) for the accounting limits. No further paid runs are requested for this review.

Users must learn occJSDM from the vignettes and lessons; neither Sonnet nor DeepSeek is an authoritative teacher. Use the draft `class/assistant-instructions.md` and glossary for Bahasa Indonesia support, preserving executable R names and letting students choose English or mixed language. Verify that Assistant actually receives the instructions. The rehearsals retained scientific explanation errors, and the server's reliable calculations do not ensure accurate explanations, Indonesian terminology or good hints. Complete scientific and Indonesian review, define prospective acceptance criteria and verify the student context before classroom adoption.

## Developer reference checks

The compact native drivers are tracked; their generated inputs, saved fits and comparison outputs are ignored. To regenerate them, first supply the pinned `repo/occJSDM` source and the tested isolated development runtime, then run from this folder:

```sh
mkdir -p notebooks/quickstart/data notebooks/quickstart/reference
Rscript --vanilla notebooks/quickstart/reference_driver.R "$PWD"
Rscript --vanilla notebooks/quickstart/supplemental_diagnostics.R "$PWD"
./occJSDM-env/bin/python -m pytest
```

The development tests additionally need the recorded pytest/pytest-asyncio versions in `reports/environment-requirements.txt`; they are excluded from the server runtime requirements. The tests currently select the Mac Rscript used by the reference run. Regenerate and record platform-specific evidence before treating them as Cloud tests. Do not place developer references or tests in a blinded student trial project.
