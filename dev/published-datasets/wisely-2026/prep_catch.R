# Build occJSDM input for the whole-catch JSDM of Wisely et al. (2026):
# every vertebrate family detected in at least 3 of the 137 MOSAIC-A and CTD
# filters, on the paper's sites (as for the dolphin site layout).
#
# Vertebrates are the classes Actinopteri, Chondrichthyes, Mammalia and Aves;
# the MarVer1 marker also amplified diatoms, algae, echinoderms and others,
# which are left out. Reads are summed within family for each library, and a
# library is positive for a family at 1 read or more (occJSDM's threshold).
#
# Usage: source() with `archive` set to the unpacked archive and `here` to
# this folder; returns `catch` and `catch_families`.

stopifnot(exists("here"))
source(file.path(here, "prep_dolphins.R"))

vert <- c("Actinopteri", "Chondrichthyes", "Mammalia", "Aves")
keep <- which(tax$class %in% vert)
fam_reads <- rowsum(as.matrix(otu[keep, md$SampleName]), tax$family[keep])
filt_det <- t(apply(fam_reads > 0, 1, function(x) tapply(x, md$FilterID, any)))
n_filters_det <- rowSums(filt_det)
fams <- names(n_filters_det)[n_filters_det >= 3]

catch <- dolphin
# Same row order as build() in prep_dolphins.R: by site, then by filter.
lib_order <- order(f$site[match(md$FilterID, f$FilterID)], match(md$FilterID, f$FilterID))
catch$OTU <- t(fam_reads[fams, lib_order, drop = FALSE])
rownames(catch$OTU) <- NULL
stopifnot(nrow(catch$OTU) == nrow(catch$info),
          all(catch$info$Sample == match(md$FilterID, f$FilterID)[lib_order]))

cls <- tapply(tax$class[keep], tax$family[keep], function(x) x[1])
catch_families <- data.frame(family = fams, class = cls[fams],
                             filters_detected = n_filters_det[fams], row.names = NULL)
