# Wisely et al. 2026: occJSDM reanalyses

Wisely et al. ([2026](https://doi.org/10.1111/2041-210x.70455), *Methods in Ecology and Evolution*, e70455) compared continuous large-volume filtration of a ship's underway seawater (MOSAIC) with depth-integrated CTD casts for detecting rare marine megafauna eDNA. Their primary model gives MOSAIC-A transects 4.6 times the odds of capturing target DNA that CTD casts have (95% CrI 1.9 to 12.2), with the method effect shared by 6 focal families and estimated per filter, with no site occupancy level and no false positives. This folder refits the comparison with occJSDM: first for Delphinidae alone, the only family with enough detections at sites that hold both methods (see `count_sites_output.txt` and the TODO entry under *Published datasets to analyse*), then as a whole-catch JSDM of 55 vertebrate families (the last section). Claude, 6 December 2026.

## Data and software

- Data: `MOSAIC_methods_comparison-v1.1.0.zip` from Zenodo ([10.5281/zenodo.23942562](https://doi.org/10.5281/zenodo.23942562), CC BY 4.0), downloaded 6 December 2026 and not kept in this repository.
- occJSDM 0.4.0, installed from the `v0.4.0-beta` tag (d32d6d1) into a private library, under R 4.6.1 with Accelerate BLAS, on AC power with Low Power Mode off.
- Filters: the 101 MOSAIC-A and 36 CTD filters of the paper's primary model, 387 sequenced PCR libraries. As in the paper, PCR replicates with no gel band were not sequenced and are not counted.
- Detection: a library is positive when it has at least one read of any taxon in Delphinidae.

## Dolphin-only fits

- **Site layout** (`fit_site`): the paper's own site grouping, rebuilt on the 137 filters (concurrent filters, then each lone CTD attached to the nearest transect end within 5 km, then a 5 km start-coordinate fallback): 103 sites, 15 of them holding both methods. Two-stage model. Occupancy depends on cruise and on inshore/offshore (the majority class of the site's filters; one site has filters in both). Collection depends on method, so the method effect is estimated against an occupancy state the site's filters share.
- **Filter layout** (`fit_filter`): each filter its own site with no Sample column, so occJSDM fits a one-stage occupancy model in which occupancy is capture on the filter and the PCR libraries are its replicates. Method, cruise and the filter's own inshore/offshore class act on that capture. This is the paper's layout for one family, without their site random intercept.
- **No false positives** (`_nofp`): both layouts again with Beta(1, 1000) priors on the lab and field false-positive rates, so that both are about 0.001.
- 4 chains of 10,000 burn-in and 10,000 kept iterations each, default priors otherwise (fixed occupancy-intercept prior, since there is one species). Each fit took about 8 seconds. Every R-hat is at most 1.011 and every ESS at least 812 (`results/summary.txt`).

### Results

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

### Limits

- One family. The other five focal families have too few detections at sites with both methods to inform this comparison (see the TODO entry).
- The site definition is the paper's, chosen for their random intercept. A shared occupancy state for a CTD cast and a long transect is an assumption, and a radius other than 5 km would change which filters share a site.
- PCR replicates with no gel band are left out, as in the paper. Whether the missing Fall 2023 replicates failed or were never run is not recorded in the archive.
- occJSDM's own caveats apply: occupancy probabilities are pulled towards the middle with little replication, and interval coverage has not been established (README, *Known limitations*).

## Whole-catch JSDM

- **Data** (`prep_catch.R`): the same 137 filters, 387 libraries and 103 sites as the dolphin site layout. Every vertebrate family (classes Actinopteri, Chondrichthyes, Mammalia, Aves) detected in at least 3 filters: 55 families, of them 45 bony fish, 3 elasmobranchs, 6 mammals and 1 bird, including all six focal families. Reads are summed within family. "Artiodactyla order" is cetacean DNA not resolved to family and enters as its own column. MarVer1 also amplified diatoms, algae, echinoderms and other non-vertebrates, which are left out. The family list is `results/catch_families.csv`.
- **Model** (`fit_catch.R`): the dolphin site layout's model for all 55 families, with 2 latent factors for residual co-occurrence (occJSDM's default is none). The occupancy intercepts take the community prior (the 0.4.0 default for more than one species). Each family's collection slopes, including its method effect, have their own Normal(0, 2) prior with no community mean, so a rare family does not borrow a method effect from the common fish.
- **Run:** 4 chains of 20,000 burn-in and 20,000 kept iterations, thinned by 10 (8,000 saved draws), 19 minutes. Every R-hat is at most 1.002 and every ESS at least 2,277 (`results/summary_catch.txt`). The fit object is 600 MB and not tracked.

### Results

- **Dolphins: odds ratio 5.8 (95% CrI 0.88 to 44), P(MOSAIC-A \> CTD) = 0.966.** The dolphin-only site fit gave 8.2 (1.7 to 47). Fitting the dolphins with the other families moves the estimate down a little, and the interval now just includes 1. The collection rate given presence is 0.63 for a CTD cast and 0.90 for a transect.
- **Sea lions and fur seals (Otariidae): 5.5 (0.76 to 48), P = 0.954.** Baleen whales: 1.4 (0.15 to 17). Porpoises, true seals and thresher sharks: 0.45 to 0.56, with intervals from about 0.04 to about 9.
- **The odds ratios below 1 for rare families are prior, not evidence for CTD casts.** For the rarest families CTD casts were almost never at a site the family occupied, so their CTD collection rate stays near its prior (about 0.36, against a prior centred on 0.5). The transect rate is estimated from a handful of detections and comes out lower (about 0.19), and the ratio of the two falls below 1. That holds for true seals and thresher sharks, which no CTD cast detected. Porpoises are the exception: CTD casts detected them in 2 of 36 filters and transects in 4 of 101, so their odds ratio below 1 has a weak basis in the data. The paper's method effect, shared by six families, hid this: in occJSDM the rare focal families carry little or no information about the method.
- **The common fish show the transect advantage most clearly.** Anchovies (Engraulidae) 15.7 (3.4 to 87), lanternfish (Myctophidae) 22 (4.5 to 135), needlefish (Belonidae) 16, jacks (Carangidae) 15, herrings (Clupeidae) 10, mackerels (Scombridae) 8.6 and lightfish (Phosichthyidae) 10, all with P \> 0.99. 11 of the 55 families have P \> 0.95 and none has P \< 0.05.
- **The average method effect over all 55 families is an odds ratio of 1.7 (1.2 to 2.3).** It mixes families the data inform with families left at their prior, which pulls it towards 1, so it is not an estimate of a community-wide effect.
- **The lab false-positive rate is high only for the most often detected families.** Its median over the 55 families is 0.018, but it is 0.215 for anchovies, 0.212 for dolphinfish (Coryphaenidae), 0.197 for dolphins and 0.175 for needlefish. That points to filters with little DNA, or to cross-talk among the most abundant taxa, rather than to a contamination problem peculiar to dolphins.
- **Residual co-occurrence links the marine mammals.** Dolphins, sea lions and baleen whales have residual correlations of 0.93 to 0.97 with each other. Two latent factors push correlations towards plus or minus 1, so the sizes overstate the association, but 9 of the dolphins' 54 correlations and 13 of the sea lions' have intervals that exclude zero. None of porpoises, true seals or thresher sharks does.

### Limits

- The method effect has no community mean in 0.4.0, so the rare families' method effects are not shrunk towards the common families' and stay uninformative. A community mean for collection slopes would change that, but it does not exist yet (compare the occupancy-slope option in draft PR 53).
- Family is a coarse unit: anchovies, lanternfish and dolphins each pool several species.
- The dolphin-only limits apply too: the paper's site definition, the unsequenced PCR replicates, and occJSDM's own caveats.

## Files

- `count_sites.R`, `count_sites_output.txt`: counts of replicated sites and of detections at sites with both methods.
- `prep_dolphins.R`: builds the two layouts from the archive.
- `fit_dolphins.R`: runs both fits; a fourth argument `nofp` runs the no-false-positive versions. Usage is in its header.
- `summarise_dolphins.R`: convergence tables and odds ratios; `results/summary.txt` is its output.
- `results/results_fit.log`, `results/results_fit_nofp.log`: fit logs.
- `prep_catch.R`, `fit_catch.R`, `summarise_catch.R`: the whole-catch JSDM; `results/catch_families.csv`, `results/results_fit_catch.log` and `results/summary_catch.txt` are their outputs.
- The `.rds` fits are not tracked.
