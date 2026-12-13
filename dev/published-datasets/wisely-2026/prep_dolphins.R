# Build occJSDM input for the dolphin-only (Delphinidae) comparison of
# MOSAIC-A transects with CTD casts in Wisely et al. (2026).
#
# Filters: MOSAIC-A and CTD (MOSAIC-D) only, as in the paper's primary model
# (scripts/08a_model_primary_MOSAIC-A_vs_CTD.R): 101 + 36 = 137 filters.
# Sites: the paper's own grouping (08a, section 5c), rebuilt on those 137
# filters: concurrent filters, then each lone CTD attached to the nearest
# transect end within 5 km, then a 5 km start-coordinate fallback.
# Observations: one row per sequenced PCR library, as in the paper (PCR
# replicates with no gel band were not sequenced and are not counted).
# Detection: reads >= 1 of any taxon whose family is Delphinidae.
#
# Usage: source() with `archive` set to the unpacked
# MOSAIC_methods_comparison-v1.1.0 folder; returns `dolphin` (site-level
# layout) and `dolphin_filter` (each filter its own site).

stopifnot(exists("archive"))
md <- read.csv(file.path(archive, "processed_data/processed_phyloseq/MOSAIC_taxnamed_sample_data_metadata_filtered.csv"))
otu <- read.csv(file.path(archive, "processed_data/processed_phyloseq/MOSAIC_taxnamed_otu_table_metadata_filtered.csv"),
                row.names = 1, check.names = FALSE)
tax <- read.csv(file.path(archive, "processed_data/processed_phyloseq/MOSAIC_taxnamed_taxa_table_metadata_filtered.csv"),
                row.names = 1)

md <- md[md$Collection.method %in% c("MOSAIC-A", "MOSAIC-D"), ]
f <- md[!duplicated(md$FilterID), ]
n <- nrow(f)
stopifnot(n == 137)

hav <- function(la1, lo1, la2, lo2) {
  p <- pi / 180
  a <- sin((la2 - la1) * p / 2)^2 + cos(la1 * p) * cos(la2 * p) * sin((lo2 - lo1) * p / 2)^2
  2 * 6371 * asin(pmin(1, sqrt(a)))
}
t0 <- as.numeric(as.POSIXct(f$datetime_start, tz = "UTC"))
t1 <- as.numeric(as.POSIXct(f$datetime_end, tz = "UTC"))
ctd <- f$Collection.method == "MOSAIC-D"
tran <- !ctd

# Paper's site grouping (08a section 5c), same three passes.
adj <- outer(f$Cruise, f$Cruise, "==") & outer(t1, t1, pmin) > outer(t0, t0, pmax)
diag(adj) <- FALSE
site <- integer(n); k <- 0L
for (i in seq_len(n)) {
  if (site[i]) next
  k <- k + 1L; st <- i
  while (length(st)) {
    v <- st[1]; st <- st[-1]
    if (!site[v]) { site[v] <- k; st <- c(st, which(adj[v, ] & !site)) }
  }
}
sz0 <- table(site)
for (i in which(ctd)) {
  if (sz0[as.character(site[i])] > 1) next
  tr <- which(tran & f$Cruise == f$Cruise[i])
  if (!length(tr)) next
  d <- pmin(hav(f$Latitude.start[i], f$Longitude.start[i], f$Latitude.start[tr], f$Longitude.start[tr]),
            hav(f$Latitude.start[i], f$Longitude.start[i], f$Latitude.end[tr], f$Longitude.end[tr]))
  if (min(d) < 5) site[i] <- site[tr[which.min(d)]]
}
sz <- table(site); sing <- which(sz[as.character(site)] == 1); nid <- max(site)
for (cr in unique(f$Cruise)) {
  ss <- sing[f$Cruise[sing] == cr]
  if (!length(ss)) next
  lab <- integer(length(ss))
  for (a in seq_along(ss)) {
    if (lab[a]) next
    nid <- nid + 1L; lab[a] <- nid
    d <- hav(f$Latitude.start[ss[a]], f$Longitude.start[ss[a]], f$Latitude.start[ss], f$Longitude.start[ss])
    lab[d < 5 & lab == 0] <- nid
  }
  site[ss] <- lab
}
f$site <- as.integer(factor(site))

# Site-level covariates. Cruise is constant within a site by construction.
# Inshore/offshore can differ between a site's filters; the site takes the
# majority class, ties going to inshore.
stopifnot(all(tapply(f$Cruise, f$site, function(x) length(unique(x))) == 1))
inshore_site <- tapply(f$Inshore.Offshore == "Inshore", f$site, function(x) mean(x) >= 0.5)
f$inshore_site <- as.numeric(inshore_site[as.character(f$site)])
f$fall <- as.numeric(f$Cruise == "RS2311")
f$transect <- as.numeric(f$Collection.method == "MOSAIC-A")

# Delphinidae detections per sequenced library.
delph <- rownames(tax)[which(tax$family == "Delphinidae")]
reads <- colSums(otu[delph, md$SampleName, drop = FALSE])

build <- function(site_id) {
  info <- data.frame(
    Site = site_id[match(md$FilterID, f$FilterID)],
    Sample = match(md$FilterID, f$FilterID),
    Primer = 1L,
    fall = f$fall[match(md$FilterID, f$FilterID)],
    inshore = f$inshore_site[match(md$FilterID, f$FilterID)],
    inshore_filter = as.numeric(md$Inshore.Offshore == "Inshore"),
    transect = f$transect[match(md$FilterID, f$FilterID)]
  )
  OTU <- matrix(as.numeric(reads), ncol = 1, dimnames = list(NULL, "Delphinidae"))
  o <- order(info$Site, info$Sample)
  list(info = info[o, ], OTU = OTU[o, , drop = FALSE])
}
dolphin <- build(f$site)                 # filters grouped into the paper's sites
dolphin_filter <- build(seq_len(n))      # each filter its own site
# Without a Sample column occJSDM infers a one-stage model: occupancy is then
# capture on the filter and the PCR libraries are its replicates. With Sample
# kept it would infer a two-stage model with one sample per site.
dolphin_filter$info$Sample <- NULL
dolphin_filters <- f
