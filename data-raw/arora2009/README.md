# Arora & Dixit 2009 HIV resistance-emergence model generator

The four `inst/modeldb/specificDrugs/Arora_2009_tipranavir_n{2,3,4,5}_qsp.R`
files are **generated**, not hand-written: each enumerates the full `2^n`
genotype state space (Eqs 1-9 of the paper plus the Text-S1 expected-waiting-time
scheme), which is 55 / 171 / 595 / 2211 ODE states. Editing them by hand is
error-prone; edit the generator and regenerate instead.

## Regenerate

```r
source("data-raw/arora2009/generate_file.R")   # sources generate_model.R
for (n in 2:5) writeAroraFile(n, "inst/modeldb/specificDrugs")
```

Then rebuild the registry (`nlmixr2lib:::buildModelDb()`), regenerate docs
(`roxygen2::roxygenise()`), and re-render `vignettes/articles/Arora_2009_hiv_resistance.Rmd`.

## Known refinement (needs ref [27])

The epistasis fitness form (`epistasis_e`, Figs 5B/5D of the paper) is the
standard uniform-pairwise reading `log(1-eps_m) = lf0 + m*a + C(m,2)*E` of Arora's
verbal description. It reproduces the *direction* of the epistasis effect but
under-predicts the Fig 5B/5D magnitude. The exact form is in ref [27] Bretscher
et al. 2004 (BioEssays, doi:10.1002/bies.10386), which is paywalled and not on
disk; it is registered non-blocking in the ingestion `needs_acquisition.jsonl`.
Change `aepi`/`eps_m*` in `generate_model.R` when that form is obtained.
