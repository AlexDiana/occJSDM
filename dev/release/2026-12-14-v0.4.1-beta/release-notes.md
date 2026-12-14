# occJSDM 0.4.1 beta

The eighth GitHub prerelease of occJSDM. Fits without a spatial field are faster, with the same model.

## Who is affected, and what to do

-   **Faster non-spatial fits.** Each species' coefficient draw now forms its weighted Gram matrix with the symmetric BLAS routine, as spatial fits have done since 0.1.1, instead of an element-by-element loop that every fit without a spatial field went through. In a binary fit of 829 species at 268 sites with one latent factor, an iteration took 0.11 s in place of 0.25 s on one thread with OpenBLAS. The gain is largest with many species and covariates.
-   **Seeds.** The model is unchanged, and the matrix agrees with the old one to round-off, but a seeded non-spatial fit no longer reproduces 0.4.0's draws bit for bit. Over three seeded iterations of the fit above, every coefficient agreed with 0.4.0 to within 5e-15. Spatial fits are unchanged, draw for draw.
-   **Documentation.** `?runOccJSDM` now documents `listParams$splineVars`, which fits chosen occupancy covariates as smooth curves, and `?"grouped-prior"` says that measured covariates can be splines beside an embedding.

The full list is in [NEWS.md](https://github.com/AlexDiana/occJSDM/blob/v0.4.1-beta/NEWS.md). The known limitations still apply; see the README's [Known limitations](https://github.com/AlexDiana/occJSDM#known-limitations).

Install this release with its vignettes:

```r
remotes::install_github("AlexDiana/occJSDM@v0.4.1-beta", build_vignettes = TRUE)
vignette("occJSDM-00-quickstart", package = "occJSDM")
```
