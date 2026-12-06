# Wisely et al. 2026: dolphin-only site-level comparison

Wisely et al. ([2026](https://doi.org/10.1111/2041-210x.70455), *Methods in Ecology and Evolution*, e70455) compared continuous large-volume filtration of a ship's underway seawater (MOSAIC) with depth-integrated CTD casts for detecting rare marine megafauna eDNA. Their primary model gives MOSAIC-A transects 4.6 times the odds of capturing target DNA that CTD casts have (95% CrI 1.9 to 12.2), with the method effect shared by 6 focal families and estimated per filter, with no site occupancy level and no false positives. This folder refits the comparison for Delphinidae alone with occJSDM, the only family with enough detections at sites that hold both methods (see `count_sites_output.txt` and the TODO entry under *Published datasets to analyse*). Claude, 6 December 2026.

## Data and software

- Data: `MOSAIC_methods_comparison-v1.1.0.zip` from Zenodo ([10.5281/zenodo.23942562](https://doi.org/10.5281/zenodo.23942562), CC BY 4.0), downloaded 6 December 2026 and not kept in this repository.
- occJSDM 0.4.0, installed from the `v0.4.0-beta` tag (d32d6d1) into a private library, under R 4.6.1 with Accelerate BLAS, on AC power with Low Power Mode off.
- Filters: the 101 MOSAIC-A and 36 CTD filters of the paper's primary model, 387 sequenced PCR libraries. As in the paper, PCR replicates with no gel band were not sequenced and are not counted.
- Detection: a library is positive when it has at least one read of any taxon in Delphinidae.

## The fits

- **Site layout** (`fit_site`): the paper's own site grouping, rebuilt on the 137 filters (concurrent filters, then each lone CTD attached to the nearest transect end within 5 km, then a 5 km start-coordinate fallback): 103 sites, 15 of them holding both methods. Two-stage model. Occupancy depends on cruise and on inshore/offshore (the majority class of the site's filters; one site has filters in both). Collection depends on method, so the method effect is estimated against an occupancy state the site's filters share.
- **Filter layout** (`fit_filter`): each filter its own site with no Sample column, so occJSDM fits a one-stage occupancy model in which occupancy is capture on the filter and the PCR libraries are its replicates. Method, cruise and the filter's own inshore/offshore class act on that capture. This is the paper's layout for one family, without their site random intercept.
- **No false positives** (`_nofp`): both layouts again with Beta(1, 1000) priors on the lab and field false-positive rates, so that both are about 0.001.
- 4 chains of 10,000 burn-in and 10,000 kept iterations each, default priors otherwise (fixed occupancy-intercept prior, since there is one species). Each fit took about 8 seconds. Every R-hat is at most 1.011 and every ESS at least 812 (`results/summary.txt`).

## Results

Odds ratio of collection (site layout) or capture (filter layout) for MOSAIC-A against CTD, posterior median and 95% credible interval:

- Filter layout, false positives modelled: 3.5 (1.3 to 11.1), P(MOSAIC-A \> CTD) = 0.992.
- Filter layout, no false positives: 5.3 (2.0 to 15.8), P = 1.000.
- Site layout, false positives modelled: 8.2 (1.7 to 47.0), P = 0.995.
- Site layout, no false positives: 14.8 (4.4 to 75.5), P = 1.000.

What these show:

- **The filter layout reproduces the paper's size of effect for dolphins alone.** Its odds ratios, 3.5 and 5.3, bracket the paper's 4.6 for six families pooled.
- **A shared site occupancy roughly doubles the estimated method effect and widens its interval a great deal** (upper limit 47 against 11). The filter layout's odds ratio is for capture whether or not dolphins were there; the site layout's is for collection given that dolphins were in the site, so sites without dolphins no longer dilute it. Dolphins were detected by some filter at 13 of the 15 sites holding both methods: by 14 of their 17 MOSAIC-A filters but only 5 of their 19 CTD filters. The wide interval is what 15 sites support.
- **The site layout's method effect includes area coverage.** A site joins a CTD cast to a transect that can run for tens of kilometres, so "dolphins in the site" means somewhere along that stretch, and the transect's larger sampled area counts as better collection. This is the comparison of two ways of sampling one stretch of sea, not of two filters in the same water.
- **The PCR false-positive rate is not settled by these data.** With false positives modelled, the lab false-positive rate is 0.16 (0.08 to 0.24) against a prior mean of 0.05, and PCR detection given DNA is 0.81. Without them, detection is 0.63. Many filters have one positive library out of two to four (12 of the 56 MOSAIC-A filters with four libraries), and the model can explain that either as false positives or as filters with little DNA. The positive libraries carry many reads (median about 2,200; 5 of 176 have under 10), which does not look like low-level contamination, so lower detection per PCR on weak filters is at least as likely. Modelling false positives lowers both odds ratios; it does not change their direction.

## Limits

- One family. The other five focal families have too few detections at sites with both methods to inform this comparison (see the TODO entry).
- The site definition is the paper's, chosen for their random intercept. A shared occupancy state for a CTD cast and a long transect is an assumption, and a radius other than 5 km would change which filters share a site.
- PCR replicates with no gel band are left out, as in the paper. Whether the missing Fall 2023 replicates failed or were never run is not recorded in the archive.
- occJSDM's own caveats apply: occupancy probabilities are pulled towards the middle with little replication, and interval coverage has not been established (README, *Known limitations*).

## Files

- `count_sites.R`, `count_sites_output.txt`: counts of replicated sites and of detections at sites with both methods.
- `prep_dolphins.R`: builds the two layouts from the archive.
- `fit_dolphins.R`: runs both fits; a fourth argument `nofp` runs the no-false-positive versions. Usage is in its header.
- `summarise_dolphins.R`: convergence tables and odds ratios; `results/summary.txt` is its output.
- `results/results_fit.log`, `results/results_fit_nofp.log`: fit logs. The `.rds` fits are not tracked.
