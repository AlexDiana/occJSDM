# Community mean for covariate effects (b_mean): record

## Identity with main

This section records that, with `b_mean` off, fits and simulator outputs are identical to those of main. The baseline is commit 6573422 (main, where the branch was cut). The branch library was installed from commit 184eac8 (the branch head when the check was run). It was run again after the final-review fixes, with a library installed from commit ec1b503 (all sixteen names identical again).

`identity.R` is run once against a library built from each commit (`Rscript --vanilla identity.R --lib PATH --out FILE`). Every fit uses the tier-1 chains (2 chains, 20 burn-in, 20 kept, no thinning), one thread, and `set.seed(11L)` plus `occJSDM:::setOccJSDMSeed(11L)` immediately before it. The two saved files are compared name by name with `identical()`. The fixture helpers are copied into the script, so both libraries run the same helper code; they did not change between the two commits.

The sixteen names:

- `fixed_binary_plain`, `fixed_binary_spatial`, `fixed_continuous_plain`, `fixed_continuous_spatial`, `fixed_occupancy_plain`, `fixed_occupancy_spatial`, `fixed_two_stage_plain`, `fixed_two_stage_spatial`: the whole `results_output` of a fixed-prior fit
- `grouped_binary_embedding`, `grouped_occupancy_embedding`, `grouped_binary_noembedding` (`b_prior = "grouped"`, no embedding): the whole `results_output` of a grouped fit
- `sim_binary`, `sim_continuous`, `sim_occupancy`, `sim_two_stage`, `sim_grouped`: the whole list returned by the simulator

Result: `identical()` is TRUE for all sixteen names. No configuration stopped with an error in either library, and the saved `results_output` objects hold no timing, so nothing was left out of the comparison.
