# Count replicated sites in Wisely et al. (2026), Methods in Ecology and
# Evolution, e70455 (doi:10.1111/2041-210x.70455).
#
# Question: if CTD casts and underway (MOSAIC) filters were samples of a shared
# site, how many sites would have more than one filter, and how many would hold
# both methods? Only those sites separate occupancy from capture in occJSDM.
#
# Data: MOSAIC_methods_comparison-v1.1.0.zip from Zenodo
# (doi:10.5281/zenodo.23942562, CC BY 4.0), not kept in this repository.
# Usage: Rscript --vanilla count_sites.R <path to unpacked MOSAIC_methods_comparison-v1.1.0>
#
# The first site definition reproduces the paper's own grouping
# (scripts/08a_model_primary_MOSAIC-A_vs_CTD.R, section 5c), applied to all 163
# filters: concurrent filters, each CTD attached to its nearest transect end
# within 5 km, then a 5 km start-coordinate fallback.

args <- commandArgs(TRUE)
md <- read.csv(file.path(args[1], "processed_data/processed_phyloseq/MOSAIC_taxnamed_sample_data_metadata_filtered.csv"),
               check.names = TRUE)
f <- md[!duplicated(md$FilterID), ]
cat("Filters:", nrow(f), "\n"); print(table(f$Cruise, f$Collection.method))
f$meth <- c("MOSAIC-A"="A","MOSAIC-B"="B","MOSAIC-C"="C","MOSAIC-D"="CTD")[f$Collection.method]
hav <- function(la1, lo1, la2, lo2) { p <- pi/180
  a <- sin((la2-la1)*p/2)^2 + cos(la1*p)*cos(la2*p)*sin((lo2-lo1)*p/2)^2; 2*6371*asin(pmin(1, sqrt(a))) }
t0 <- as.numeric(as.POSIXct(f$datetime_start, tz="UTC")); t1 <- as.numeric(as.POSIXct(f$datetime_end, tz="UTC"))
n <- nrow(f); ctd <- f$meth == "CTD"; tran <- !ctd
cat("Missing end coords (transects):", sum(tran & is.na(f$Latitude.end)), "\n")
f$Latitude.end[is.na(f$Latitude.end)] <- f$Latitude.start[is.na(f$Latitude.end)]
f$Longitude.end[is.na(f$Longitude.end)] <- f$Longitude.start[is.na(f$Longitude.end)]
components <- function(adj) { s <- integer(n); k <- 0L
  for (i in seq_len(n)) { if (s[i]) next; k <- k+1L; st <- i
    while (length(st)) { v <- st[1]; st <- st[-1]; if (!s[v]) { s[v] <- k; st <- c(st, which(adj[v,] & !s)) } } }
  s }
same <- outer(f$Cruise, f$Cruise, "==")
conc <- same & outer(t1, t1, pmin) > outer(t0, t0, pmax); diag(conc) <- FALSE
# endpoint distance matrix: min over start/end of each filter pair
ends <- function(i, j) min(hav(f$Latitude.start[i], f$Longitude.start[i], f$Latitude.start[j], f$Longitude.start[j]),
                           hav(f$Latitude.start[i], f$Longitude.start[i], f$Latitude.end[j], f$Longitude.end[j]),
                           hav(f$Latitude.end[i], f$Longitude.end[i], f$Latitude.start[j], f$Longitude.start[j]),
                           hav(f$Latitude.end[i], f$Longitude.end[i], f$Latitude.end[j], f$Longitude.end[j]))
D <- matrix(Inf, n, n); for (i in 1:n) for (j in 1:n) if (i != j && same[i,j]) D[i,j] <- ends(i, j)

report <- function(site, label) {
  tab <- table(site, f$meth); sz <- rowSums(tab)
  has_ctd <- if ("CTD" %in% colnames(tab)) tab[, "CTD"] > 0 else FALSE
  has_uw <- rowSums(tab[, setdiff(colnames(tab), "CTD"), drop=FALSE]) > 0
  cat(sprintf("\n== %s\n%d sites for %d filters; singletons %d; sites with >=2 filters %d (holding %d filters); largest %d\n",
      label, length(sz), n, sum(sz==1), sum(sz>1), sum(sz[sz>1]), max(sz)))
  cat(sprintf("Sites with CTD + underway: %d (%d CTD filters of %d); sites with >=2 underway filters: %d; sites with >=2 CTD: %d\n",
      sum(has_ctd & has_uw), sum(tab[has_ctd & has_uw, "CTD"]), sum(ctd), sum(rowSums(tab[, setdiff(colnames(tab), "CTD"), drop=FALSE]) >= 2), sum(tab[,"CTD"] >= 2)))
  combo <- apply(tab, 1, function(r) paste(paste0(colnames(tab)[r>0], ifelse(r[r>0]>1, paste0("x", r[r>0]), "")), collapse="+"))
  print(sort(table(combo), decreasing=TRUE))
  invisible(site)
}

# 1. Paper's grouping (08a, applied to all 163 filters): concurrency, non-bridging CTD anchor 5 km, start-coordinate fallback 5 km
paper <- function(R = 5) {
  s <- components(conc); sz0 <- table(s)
  for (i in which(ctd)) { if (sz0[as.character(s[i])] > 1) next
    tr <- which(tran & f$Cruise == f$Cruise[i]); if (!length(tr)) next
    d <- pmin(hav(f$Latitude.start[i], f$Longitude.start[i], f$Latitude.start[tr], f$Longitude.start[tr]),
              hav(f$Latitude.start[i], f$Longitude.start[i], f$Latitude.end[tr], f$Longitude.end[tr]))
    if (min(d) < R) s[i] <- s[tr[which.min(d)]] }
  sz <- table(s); sing <- which(sz[as.character(s)] == 1); nid <- max(s)
  for (cr in unique(f$Cruise)) { ss <- sing[f$Cruise[sing] == cr]; if (!length(ss)) next; lab <- integer(length(ss))
    for (a in seq_along(ss)) { if (lab[a]) next; nid <- nid+1L; lab[a] <- nid
      d <- hav(f$Latitude.start[ss[a]], f$Longitude.start[ss[a]], f$Latitude.start[ss], f$Longitude.start[ss]); lab[d < R & lab == 0] <- nid }
    s[ss] <- lab }
  s }
report(paper(5), "Paper's own site grouping (08a rules, all 163 filters)")
# 2. Station-plus-legs, bridging: link concurrent filters, and any CTD to every transect with an endpoint within R
for (R in c(5, 10, 20)) {
  adj <- conc | (outer(ctd, tran) & D < R) | (outer(tran, ctd) & D < R)
  report(components(adj), sprintf("Station plus all adjacent legs (bridging), CTD-to-transect-end radius %g km", R))
}
# 3. CTD as its own site with only concurrent filters (strict: same water at the same time)
report(components(conc), "Concurrent filters only (same water at the same time)")

# ---- Focal-family detections, by site type and method (paper's grouping) ----
otu <- read.csv(file.path(args[1], "processed_data/processed_phyloseq/MOSAIC_taxnamed_otu_table_metadata_filtered.csv"), row.names = 1, check.names = FALSE)
tax <- read.csv(file.path(args[1], "processed_data/processed_phyloseq/MOSAIC_taxnamed_taxa_table_metadata_filtered.csv"), row.names = 1)
fams <- c("Delphinidae","Phocoenidae","Balaenopteridae","Otariidae","Phocidae","Alopiidae")
reps <- table(md$FilterID); cat("\nSequenced libraries per filter:\n"); print(table(reps))
det <- sapply(fams, function(fm) { tx <- rownames(tax)[which(tax$family == fm)]
  r <- colSums(otu[tx, md$SampleName, drop = FALSE]); tapply(r > 0, md$FilterID, any)[f$FilterID] })
site <- paper(5); tab <- table(site, f$meth)
mixed <- as.character(site) %in% rownames(tab)[tab[, "CTD"] > 0 & rowSums(tab[, c("A","B","C")]) > 0]
cat("\nFilters detecting each focal family (any replicate), all filters, by method:\n")
print(t(sapply(split(as.data.frame(det), f$meth), colSums)))
cat("\nSame, only in the 15 sites holding both a CTD cast and an underway filter:\n")
print(t(sapply(split(as.data.frame(det[mixed, ]), f$meth[mixed]), colSums)))
cat("\nOf those 15 sites, how many have a detection of the family by any filter:\n")
print(colSums(sapply(as.data.frame(det[mixed, ]), function(x) tapply(x, site[mixed], any))))

# ---- PCR libraries analysed per filter, by method and cruise ----
cat("\nSequenced (analysed) PCR libraries per filter:\n")
print(table(method = f$meth, cruise = f$Cruise, libraries = as.integer(reps[f$FilterID])))
