# Helpers for the tests of the shared-predictor count model.

# A fit of a simulated fixture with countModel = list(occupancy = TRUE).
shared_fit <- function(sim, spatial = FALSE, MCMCparams = FIXTURE_MCMC)
  fit_fixture(sim, spatial = spatial, MCMCparams = MCMCparams,
              countModel = list(occupancy = TRUE, offset = "Effort"))
