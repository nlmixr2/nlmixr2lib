Bartelink_2017_tuberculosis_mouse <- function() {
  description <- paste(
    "Preclinical (mouse, BALB/c and nude). Quantitative systems-pharmacology",
    "model of Mycobacterium tuberculosis (H37Rv) lung burden in untreated mice,",
    "the growth / immune sub-model of the Bartelink 2017 mouse-to-human",
    "translational tuberculosis model. Viable bacterial count follows a",
    "capacity-limited (logistic) growth term with growth rate Kg and a natural",
    "death rate Kd, minus a time-varying adaptive-immune killing rate that rises",
    "sigmoidally with time after inoculation and is present only in",
    "immune-competent BALB/c mice (not in athymic nude mice). This file carries",
    "the untreated-growth model (Bartelink 2017 Eq. 1-2, Supplement Table S1b,",
    "Figures 2b and 3a-b); the companion drug PK/PD models",
    "Bartelink_2017_rifampicin_mouse and Bartelink_2017_rifapentine_mouse add",
    "mouse pharmacokinetics and a concentration-driven bacterial-killing term on",
    "top of this growth sub-model. The discordant mouse moxifloxacin PK/PD layer",
    "and the human translational layer of the paper are not packaged pending",
    "author clarification (see the vignette Errata)."
  )
  reference <- paste(
    "Bartelink IH, Zhang N, Keizer RJ, Strydom N, Converse PJ, Dooley KE,",
    "Nuermberger EL, Savic RM. New Paradigm for Translational Modeling to",
    "Predict Long-term Tuberculosis Treatment Response. Clin Transl Sci.",
    "2017;10(5):366-379. doi:10.1111/cts.12472."
  )
  vignette <- "Bartelink_2017_tuberculosis"
  # No drug is dosed in this growth / immune sub-model; dosing and concentration
  # units are carried only to satisfy the metadata schema and match the sibling
  # drug models (Bartelink_2017_rifampicin_mouse, Bartelink_2017_rifapentine_mouse).
  paper_specific_parameters <- c("kimmune_max", "t50_immune")

  units <- list(time = "day", dosing = "mg/kg", concentration = "log10 CFU")

  covariateData <- list(
    IMMUNE_STATE = list(
      description = "Host adaptive-immune competence (experimental design factor)",
      units = "(categorical)",
      type = "categorical",
      reference_category = "0",
      notes = paste(
        "Selects whether the time-varying adaptive-immune killing term is active.",
        "For Bartelink 2017, level 2 = immune-competent BALB/c mice (full immune",
        "killing) and level 0 = athymic nude mice (no adaptive-immune killing,",
        "the immune term is switched off). The model scales the immune killing by",
        "IMMUNE_STATE / 2, so only levels 0 and 2 are exercised here; the",
        "intermediate level 1 is unused."
      ),
      source_name = "immune function (Table 1: BALB/c vs nude)"
    )
  )

  compartmentData <- list(
    bacteria = list(
      analyte = "Mycobacterium tuberculosis H37Rv (lung CFU)",
      units = "CFU",
      specimen = "tissue",
      verified = TRUE
    )
  )

  population <- list(
    species = "mouse (BALB/c and athymic nude)",
    n_subjects = "2,187 mice (PK and PD pooled across published and unpublished studies)",
    n_studies = NA_integer_,
    weight_range = "doses and PK parameters expressed per kg; mice weigh about 20 g",
    disease_state = paste(
      "Aerosol infection with Mycobacterium tuberculosis H37Rv; infectious dose",
      "2-5 log10 CFU; untreated growth followed up to 15 weeks."
    ),
    regions = "United States (Johns Hopkins University); analysis at UCSF",
    notes = paste(
      "Bartelink 2017 Materials and Methods ('Mouse studies', 'Model describing",
      "bacterial growth dynamics'), Supplement Table S1b and Figures 2b, 3a-b.",
      "Fitted with NONMEM VII (FOCE with interaction). The growth model (Eq. 1)",
      "was written in the text with the net growth rate Knet; the fitted",
      "Supplement Table S1b reports the growth rate Kgrowth = 0.78/day, which the",
      "paper adapted from Gill et al. (day 0-13), so this file uses the growth /",
      "death decomposition Kg = 0.78, Kd = Kg - Knet = 0.78 - 0.65 = 0.13/day",
      "that the drug-effect equations (Eq. 3-5) make explicit."
    )
  )

  ini({
    # Growth / death. Bartelink 2017 Supplement Table S1b and Methods: Kgrowth
    # was adapted from Gill et al. (day 0-13 experiment) and Kd is the
    # difference between the growth rate and the net growth rate Knet = 0.65/day
    # quoted in the text and Table 2, so both are held (fixed) rather than
    # re-estimated here.
    kgrow <- fixed(0.78)
    label("Bacterial growth rate constant Kg (1/day)") # S1b Kgrowth = 0.78/day; Methods 'adapted from Gill et al'
    kdeath <- fixed(0.13)
    label("Natural bacterial death rate constant Kd (1/day)") # Methods Eq. 3-5: Kd = Kg - Knet = 0.78 - 0.65
    lbmax <- log(10^7.91)
    label("Maximum (carrying-capacity) bacterial burden Bmax (CFU)") # S1b Bmax = 7.91 log10 CFU [RSE 1%]
    linoculum <- log(10^3.78)
    label("Baseline bacterial burden at inoculation (CFU)") # S1b Baseline = 3.78 log10 CFU

    # Time-varying adaptive-immune killing (untreated animals), Eq. 2 left term:
    # Kimmune = thetaKIND * time^gamma / (IT50^gamma + time^gamma).
    kimmune_max <- fixed(0.58)
    label("Maximum adaptive-immune killing rate thetaKIND (1/day)") # S1b thetaKIND = 0.58/day (immune-competent, untreated)
    t50_immune <- 46
    label("Time to half-maximal adaptive-immune effect IT50 (day)") # S1b 'time to 50% immune effect' = 46 day [RSE 3%]
    hill_immune <- 10.16
    label("Sigmoidicity of the immune-time effect (unitless)") # S1b gamma immune response = 10.16 [RSE 19%]

    # Between-study variability on the inoculum and the carrying capacity.
    # Supplement Table S1c reports CV%: Baseline 65%, Bmax 172%, correlation
    # 74%. Encoded as log-normal variances omega^2 = ln(1 + CV^2):
    # ln(1+0.65^2)=0.3524, ln(1+1.72^2)=1.376, covariance 0.74*0.593*1.173=0.515.
    etalinoculum + etalbmax ~ c(0.3524, 0.515, 1.376) # S1c Baseline 65% CV, Bmax 172% CV, correlation 74%

    # Residual error on the log10 CFU observation. Supplement Table S1c reports a
    # split residual: shared error 41% and replicate-specific error 77% (CV on
    # CFU). Combined as additive on log10: sqrt(ln(1+0.41^2))/ln(10)=0.171 and
    # sqrt(ln(1+0.77^2))/ln(10)=0.296, in quadrature 0.342 log10 CFU.
    addSd_log_cfu <- 0.342
    label("Additive residual error on log10 CFU (log10 CFU)") # S1c shared 41% + replicate-specific 77% CV, combined
  })

  model({
    bmax <- exp(lbmax + etalbmax)
    # IMMUNE_STATE 2 = BALB/c (full immune killing), 0 = nude (none).
    immune_competent <- IMMUNE_STATE / 2
    kimmune <- kimmune_max * immune_competent * t^hill_immune / (t50_immune^hill_immune + t^hill_immune)

    # Logistic growth, natural death, and adaptive-immune killing. State is the
    # viable bacterial count in CFU (not log CFU); the growth term alone carries
    # the (1 - B/Bmax) capacity limit, as in Bartelink 2017 Eq. 1-3.
    d/dt(bacteria) <- kgrow * (1 - bacteria / bmax) * bacteria - (kdeath + kimmune) * bacteria
    bacteria(0) <- exp(linoculum + etalinoculum)

    # 1-CFU floor keeps log10 finite if the burden is driven below 1 CFU (the
    # paper's cure boundary is CFU < 1).
    log_cfu <- log10(bacteria + 1)
    log_cfu ~ add(addSd_log_cfu)
  })
}
