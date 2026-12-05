# Community mean for covariate effects (b_mean): record

## Identity with main

This section records that, with `b_mean` off, fits and simulator outputs are identical to those of main. The baseline is commit 6573422 (main, where the branch was cut). The branch library was installed from commit 184eac8 (the branch head when the check was run). It was run again after the final-review fixes, with a library installed from commit ec1b503 (all sixteen names identical again).

`identity.R` is run once against a library built from each commit (`Rscript --vanilla identity.R --lib PATH --out FILE`). Every fit uses the tier-1 chains (2 chains, 20 burn-in, 20 kept, no thinning), one thread, and `set.seed(11L)` plus `occJSDM:::setOccJSDMSeed(11L)` immediately before it. The two saved files are compared name by name with `identical()`. The fixture helpers are copied into the script, so both libraries run the same helper code; they did not change between the two commits.

The sixteen names:

- `fixed_binary_plain`, `fixed_binary_spatial`, `fixed_continuous_plain`, `fixed_continuous_spatial`, `fixed_occupancy_plain`, `fixed_occupancy_spatial`, `fixed_two_stage_plain`, `fixed_two_stage_spatial`: the whole `results_output` of a fixed-prior fit
- `grouped_binary_embedding`, `grouped_occupancy_embedding`, `grouped_binary_noembedding` (`b_prior = "grouped"`, no embedding): the whole `results_output` of a grouped fit
- `sim_binary`, `sim_continuous`, `sim_occupancy`, `sim_two_stage`, `sim_grouped`: the whole list returned by the simulator

Result: `identical()` is TRUE for all sixteen names. No configuration stopped with an error in either library, and the saved `results_output` objects hold no timing, so nothing was left out of the comparison.

## Timing

Run on 5 December 2026 from 06:22:43 GMT, at commit bd78fa8 (library and scripts, tree clean), into the results folder's `timing/`. Six fits, one per model type and arm, on replicate 901, which the study does not use: 4 chains of 5,000 burn-in and 5,000 kept sweeps, one thread, 5 workers. Power: mains, Low Power Mode off. No other R job was running; Backblaze was uploading on about one core when the run started. All six fitted in 8.5 minutes, and all six records are complete with no error (the plain arm has no constant, as expected). No estimate, interval or R-hat was read.

Wall time and peak memory per fit:

- binary, plain: 106 s, 683 MB
- binary, mean: 112 s, 691 MB
- occupancy, plain: 332 s, 631 MB
- occupancy, mean: 332 s, 631 MB
- two-stage, plain: 444 s, 695 MB
- two-stage, mean: 404 s, 789 MB

Cost of the study, for each model type 100 fits times the mean wall time of its two timing fits, divided by 5 workers: binary 36 minutes, occupancy 111 minutes, two-stage 141 minutes, about 4.8 hours in all (stage 1 about 36 minutes, stage 2 about 4.2 hours). Peak memory stays under 0.8 GB per worker, so about 4 GB for five.

Decision: the total is well under the spec's limit of about a day, so the study goes on as specified, with 50 replicates and chains of 5,000 and 5,000.
