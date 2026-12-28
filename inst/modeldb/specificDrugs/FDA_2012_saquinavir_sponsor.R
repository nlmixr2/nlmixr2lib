FDA_2012_saquinavir_sponsor <- function() {
  description <- paste(
    "Sponsor (Roche) one-compartment population PK model for oral",
    "ritonavir-boosted saquinavir in HIV-1-infected children 2 to <6 years",
    "of age (study NV20911), as reported in the FDA Office of Clinical",
    "Pharmacology pediatric review of NDA 20-628 S-034 / NDA 21-785",
    "(Invirase, 2012). First-order absorption without a lag time; apparent",
    "clearance depends on the subject's ritonavir 12 h AUC through a power",
    "function. Fitted to the paediatric data with priors from the sponsor's",
    "adult model on the fixed effects and on the inter-occasion variability",
    "of CL/F. Log-normal IIV and IOV on CL/F, proportional residual error.",
    "The FDA reviewer's combined adult and paediatric model is",
    "FDA_2012_saquinavir_reviewer."
  )
  reference <- paste(
    "U.S. Food and Drug Administration, Office of Clinical Pharmacology",
    "(Florian J, Wang Y, Seo S). Office of Clinical Pharmacology Review:",
    "NDA 21-785/S-034 (tablet) and NDA 20-628/S-011 (capsule), Invirase",
    "(saquinavir mesylate; Roche), pediatric submission dated 2012-06-01,",
    "signed 2012-11-29. Pediatric Clinical Pharmacology Review posted under",
    "Drugs@FDA NDA020628 (submission NDA020628 SUPPL-34, action date",
    "2012-11-30). Section 3.2.3 'Pediatric Model Based On Prior Adult Data',",
    "Table 8 (review p. 17), reproduced from the sponsor's report",
    "m-s-analysis-v3-20120301.pdf p. 41. Reference ID 3223120. URL:",
    "https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/020628%20saquinavir%20clinpharm%20prea.pdf"
  )
  vignette <- "FDA_2012_saquinavir"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    depot = list(analyte = "saquinavir", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "saquinavir", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    CONMED_RTV_AUC_12H = list(
      description = "Per-subject ritonavir AUC over the 12 h dosing interval (BID ritonavir)",
      units = "mg*h/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters CL/F as a power function (Section 3.2.3: 'included using a",
        "power law function'; Table 8 'theta_RTVAUC on CL/F' = -0.0509). The",
        "review does not print the normalising value; this model centres at",
        "the paediatric median 8.84 mg*h/L (Table 7, range 0.65-15.80). The",
        "AUC from each child's intensive sampling day was carried to the",
        "sparse sampling days (Section 3.2.2)."
      ),
      source_name = "ritonavir AUC0-12"
    ),
    OCC = list(
      description = "Integer pharmacokinetic-profile occasion index, 1-2",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = paste(
        "Children contributed 1-2 full pharmacokinetic profiles plus sparse",
        "samples (Section 3.2.1); each profile is one occasion for the",
        "inter-occasion variability on CL/F. Occasion 2 repeats occasion 1's",
        "variance (NONMEM $OMEGA BLOCK(1) SAME analogue). Set OCC = 1",
        "throughout for a single steady-state profile."
      ),
      source_name = "occasion"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 12L,
    n_studies = 1L,
    age_range = "2-5 years",
    weight_range = "11-21 kg",
    sex_female_pct = 61.5,
    race_ethnicity = "not reported",
    disease_state = "HIV-1 infection",
    dose_range = paste(
      "Saquinavir 50 mg/kg BID (maximum 1000 mg; capsule contents mixed with",
      "syrup, jam or baby formula for children unable to swallow capsules)",
      "with ritonavir 3 mg/kg BID (5 to <15 kg) or 2.5 mg/kg BID (15-40 kg;",
      "maximum 100 mg)."
    ),
    regions = "not reported",
    notes = paste(
      "Study NV20911: 13 children aged 2 to <6 years with 1-2 full profiles",
      "and 49 sparse samples (134 concentrations; Section 3.2.1); Table 8",
      "excludes patient #4302, leaving 12. Demographics are given for the 13",
      "(Table 7: median age 4 years, weight 15 kg, 8 female). Steady-state",
      "sampling pre-dose and 3, 4, 8 and 12 h post-dose after a meal."
    )
  )

  ini({
    # Table 8 (review p. 17; sponsor's m-s-analysis-v3-20120301.pdf p. 41).
    lcl <- log(18.9)
    label("Apparent oral clearance CL/F at ritonavir AUC 8.84 mg*h/L (L/h)") # Table 8: 'CL/F (L/h)' = 18.9 (RSE 10.3%)
    lvc <- log(169)
    label("Apparent volume of distribution V/F (L)") # Table 8: 'V/F (L)' = 169 (RSE 17.1%)
    lka <- log(2.35)
    label("First-order absorption rate constant ka (1/h)") # Table 8: 'ka (h-1)' = 2.35 (RSE 24.5%)
    cov_rtv_auc_12h_cl <- -0.0509
    label("Power exponent of ritonavir AUC (AUC/8.84) on CL/F (unitless)") # Table 8: 'theta_RTVAUC on CL/F' = -0.0509 (RSE 35.2%)

    # Table 8 IIV and IOV columns (%), exponential random effects (Section
    # 3.2.2), omega^2 = log(1 + CV^2).
    etalcl ~ 0.22394 # Table 8: CL/F 'IIV (%)' = 50.1 (RSE 18.7%); log(1 + 0.501^2)
    etaiov_lcl_1 ~ 0.04478 # Table 8: CL/F 'IOV (%)' = 21.4 (RSE 41.1%); log(1 + 0.214^2)
    etaiov_lcl_2 ~ fixed(0.04478)

    propSd <- 0.529
    label("Proportional residual SD (fraction)") # Table 8: 'Proportional error (%)' = 52.9 (RSE 18.0%)
  })

  model({
    occ1 <- (OCC == 1)
    occ2 <- (OCC == 2)
    iov_cl <- occ1 * etaiov_lcl_1 + occ2 * etaiov_lcl_2

    cl <- exp(lcl + etalcl + iov_cl) *
      (CONMED_RTV_AUC_12H / 8.84)^cov_rtv_auc_12h_cl
    vc <- exp(lvc)
    ka <- exp(lka)
    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
