Thompson_2014_chromium_mouse <- function() {
  description <- paste(
    "Preclinical (mouse). Static landmark exposure-response (constrained",
    "nonlinear regression) model for hexavalent chromium [Cr(VI)]-induced",
    "small-intestinal lesions in B6C3F1 mice from the NTP 2-year drinking-water",
    "bioassay (Thompson 2014). A single Hill (sigmoidal Emax) curve on the",
    "internal dose metric -- the PBPK-predicted Cr(VI) tissue flux entering an",
    "intestinal segment (mg Cr(VI) per kg small-intestine tissue per day) -- is",
    "fit jointly to three progression endpoints (diffuse hyperplasia, adenoma,",
    "carcinoma) sharing one Hill slope (1.7) and one maximal response (0.82),",
    "with an endpoint-specific potency. prob_<endpoint> is the extra risk",
    "(incidence above the near-zero control background) in [0, 1]. There is no",
    "PK layer: the flux driver enters as the DOSE_CRVI_MGKGSID covariate and",
    "was generated in the source by the Kirman 2012 rodent chromium PBPK model",
    "(not packaged here). Fit in GraphPad Prism; see the vignette."
  )
  reference <- paste(
    "Thompson CM, Kirman CR, Proctor DM, Haws LC, Suh M, Hays SM, Hixon JG,",
    "Harris MA. A chronic oral reference dose for hexavalent chromium-induced",
    "intestinal cancer. J Appl Toxicol. 2014;34(5):525-536. doi:10.1002/jat.2907.",
    "PMID 23943231. PMCID PMC4282340. Constrained-nonlinear-regression Hill",
    "model from Equations 1-2 and Table 5. The internal-dose (Cr(VI) tissue",
    "flux) driver was computed in the source with the rodent chromium PBPK",
    "model of Kirman et al. (2012) Chem Biol Interact 200:45-64",
    "(doi:10.1016/j.cbi.2012.08.020), which is not packaged here.",
    sep = " "
  )
  vignette <- "Thompson_2014_chromium"
  paper_specific_parameters <- c("lec05_adenoma", "lec05_carcinoma", "lec05_hyperplasia")
  units <- list(
    time = "n/a (static landmark exposure-response model; no time dimension)",
    dosing = "n/a (no dose events; the internal-dose flux enters as the DOSE_CRVI_MGKGSID covariate column)",
    concentration = "prob_hyperplasia / prob_adenoma / prob_carcinoma (extra risk of the lesion, 0-1)"
  )

  covariateData <- list(
    DOSE_CRVI_MGKGSID = list(
      description = paste(
        "PBPK-predicted internal dose metric: Cr(VI) tissue flux entering an",
        "intestinal segment (duodenum, jejunum or ileum) from the gastrointestinal",
        "lumen, normalised to small-intestine tissue mass. This is the independent",
        "variable (x-axis) of the dose-response model, not an administered dose."
      ),
      units = "mg/kg SI/day",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "One flux value per animal-segment. Computed in the source by the Kirman",
        "2012 rodent chromium PBPK model (not packaged here) from the NTP",
        "drinking-water concentrations. Enters the Hill model LINEARLY and",
        "UNCENTRED on the natural scale (log10(flux) is the plotted x-axis in",
        "Figure 5). Table 3 lists the per-segment values used, spanning 0.0377",
        "(ileum, low dose) to 26.6 (duodenum, high dose) mg Cr(VI)/kg SI/day;",
        "a control animal-segment has flux 0. Hyperplasia was modelled on",
        "duodenum + ileum only (jejunal biopsy placement is uncertain); the tumour",
        "endpoints used all three segments."
      ),
      source_name = "Flux (mg kg-1 SI day-1)"
    )
  )

  population <- list(
    species = "mouse (B6C3F1)",
    n_subjects = 50L,
    n_studies = 1L,
    age_range = "2-year carcinogenicity bioassay (lifetime drinking-water exposure)",
    sex_female_pct = 50,
    disease_state = "Cr(VI)-induced small-intestinal diffuse hyperplasia, adenoma and carcinoma",
    dose_range = "Sodium dichromate dihydrate 0-516 mg/L drinking water (0-180 mg/L as Cr(VI)); internal dose expressed as segment flux 0-26.6 mg Cr(VI)/kg SI/day",
    regions = "NTP TR-546 2-year bioassay (NTP 2008b)",
    notes = paste(
      "Incidence data from the NTP (2008b) 2-year bioassay in B6C3F1 mice, both",
      "sexes combined (no sex effect; chi-square tests in Methods). n = 50 per",
      "treatment-group-segment (fewer where animals died before the first tumour);",
      "control n = 300 segments for hyperplasia, 294 for tumours. Per-segment",
      "incidence is in Table 3. Dose-response was modelled on the internal",
      "(flux) dose metric."
    )
  )

  ini({
    # Table 5 (constrained nonlinear regression, global values). The Hill slope
    # and maximal response were constrained to be SHARED across the three
    # endpoints; the minimum was constrained to zero (extra risk).
    slope <- 1.7
    label("Shared Hill slope of the extra-risk vs flux curve (unitless)") # Table 5, 'Hill slope' (shared) = 1.7
    emax <- 0.82
    label("Shared maximal extra risk (Top of the sigmoid) (fraction)") # Table 5, 'Max' (shared) = 0.82

    # Published 5% effective concentrations (flux giving 5% of the response span;
    # BMR = 5% extra risk). Converted to a Hill EC50 inside model() via Equation 2.
    lec05_hyperplasia <- log(0.88)
    label("Diffuse-hyperplasia EC05 Cr(VI) flux per kg small intestine (mg/kg/day)") # Table 5, diffuse hyperplasia EC05-flux (global, duodenum+ileum) = 0.88
    lec05_adenoma <- log(5.9)
    label("Adenoma EC05 Cr(VI) flux per kg small intestine (mg/kg/day)") # Table 5, adenoma EC05-flux (global, all segments) = 5.9
    lec05_carcinoma <- log(15.1)
    label("Carcinoma EC05 Cr(VI) flux per kg small intestine (mg/kg/day)") # Table 5, carcinoma EC05-flux (global, all segments) = 15.1

    # The source fit is least squares on group incidence proportions with no
    # mixed-effects residual model; these placeholders only let the nlmixr2
    # observation machinery accept the three outputs. Not from the source.
    addSd_prob_hyperplasia <- fixed(0.001)
    label("Placeholder additive residual SD on hyperplasia extra risk (fraction)") # not from source; see vignette Assumptions and deviations
    addSd_prob_adenoma <- fixed(0.001)
    label("Placeholder additive residual SD on adenoma extra risk (fraction)") # not from source; see vignette Assumptions and deviations
    addSd_prob_carcinoma <- fixed(0.001)
    label("Placeholder additive residual SD on carcinoma extra risk (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    # Internal-dose driver (PBPK-predicted Cr(VI) tissue flux)
    flux <- DOSE_CRVI_MGKGSID

    # Equation 2: convert the published EC05 (5% effective concentration) to the
    # Hill EC50. For a sigmoid with minimum 0, EC_F = EC50 * (F/(100-F))^(1/slope),
    # so EC50 = EC05 * ((100-5)/5)^(1/slope). This is slope-dependent and
    # reproduces the Table 5 EC10 values to rounding.
    ec50_hyperplasia <- exp(lec05_hyperplasia) * (95 / 5)^(1 / slope)
    ec50_adenoma <- exp(lec05_adenoma) * (95 / 5)^(1 / slope)
    ec50_carcinoma <- exp(lec05_carcinoma) * (95 / 5)^(1 / slope)

    # Equation 1: sigmoidal Emax (Hill) on flux, bottom = 0, top = emax
    prob_hyperplasia <- emax * flux^slope / (ec50_hyperplasia^slope + flux^slope)
    prob_adenoma <- emax * flux^slope / (ec50_adenoma^slope + flux^slope)
    prob_carcinoma <- emax * flux^slope / (ec50_carcinoma^slope + flux^slope)

    prob_hyperplasia ~ add(addSd_prob_hyperplasia)
    prob_adenoma ~ add(addSd_prob_adenoma)
    prob_carcinoma ~ add(addSd_prob_carcinoma)
  })
}
