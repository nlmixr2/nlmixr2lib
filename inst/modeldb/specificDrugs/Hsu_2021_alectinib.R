Hsu_2021_alectinib <- function() {
  description <- paste0(
    "One-compartment population PK model for ALECTINIB (parent only) in ",
    "adults with ALK-positive non-small cell lung cancer after failure of ",
    "crizotinib (Hsu 2021, phase I/II study NP28673, n = 138, alectinib ",
    "600 mg orally twice daily with food). Sequential zero-order then ",
    "first-order absorption (zero-order input of duration D1 into the ",
    "depot, then first-order absorption), first-order elimination, and ",
    "body weight on apparent clearance and volume with fixed allometric ",
    "exponents 0.75 and 1 referenced to 75 kg. The major active metabolite ",
    "M4 was fitted as a separate model with the same structure, packaged ",
    "as Hsu_2021_alectinib_m4; the landmark progression-free-survival Cox ",
    "model driven by the sum of both molar concentrations is ",
    "Hsu_2021_alectinib_pfs."
  )
  reference <- paste(
    "Hsu JC, Jaminion F, Guerini E, Balas B, Bordogna W, Morcos PN, Frey N.",
    "Pharmacometric analyses of alectinib to facilitate approval of the",
    "optimal dose for the first-line treatment of anaplastic lymphoma",
    "kinase-positive non-small cell lung cancer.",
    "CPT Pharmacometrics Syst Pharmacol. 2021;10(11):1357-1370.",
    "doi:10.1002/psp4.12702.",
    "Parameter estimates are Supplement 2 Table S1 (NONMEM run RUN822).",
    sep = " "
  )
  vignette <- "Hsu_2021_alectinib"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Allometric scaling of CL/F (exponent 0.75, fixed) and V/F",
        "(exponent 1, fixed), Supplement 2 Table S1. The reference weight is",
        "not printed; 75 kg is read from the population-prediction line of",
        "Figure 1a and 1b (every pixel column of both panels back-solves to",
        "75.0 kg, interquartile range within 0.3 kg). Baseline value in the",
        "source analysis."
      ),
      source_name = "WT"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "alectinib", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "alectinib", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 138L,
    n_studies = 1L,
    n_observations = "2080 alectinib plasma concentrations",
    age_range = "21-79 years (median 52)",
    weight_range = "41.0-122 kg (median 71.1)",
    sex_female_pct = 56,
    race_ethnicity = c(White = 67, Black = 1, Asian = 26, `American Indian` = 1, Other = 5),
    disease_state = "ALK-positive advanced non-small cell lung cancer that progressed on, or was intolerant to, crizotinib; 25% with CNS metastases at baseline; ECOG 0/1/2 in 32/59/9%",
    dose_range = "Alectinib 600 mg orally twice daily with food",
    regions = "Multinational (phase I/II study NP28673, NCT01801111)",
    notes = paste(
      "Demographics from Hsu 2021 Table 2 (NP28673 column). Intensive",
      "sampling on Day 1 and Day 21 of Cycle 1 (predose, 2, 4, 6, 8 h)",
      "plus sparse predose samples throughout (Table 1). The model was then",
      "applied, with population parameters fixed, to 334 ALK-inhibitor-naive",
      "patients of J-ALEX (300 mg twice daily), ALEX and ALESIA (600 mg",
      "twice daily); that Bayesian-feedback step confirmed body weight as",
      "the only covariate but did not re-estimate any parameter."
    )
  )

  ini({
    # Hsu 2021 Supplement 2 Table S1, 'NONMEM parameter estimates for the
    # final PK model for alectinib'. Estimates were made in days; the table
    # prints the hour equivalents in parentheses, which are used here.
    lka <- log(1.30); label("First-order absorption rate constant KA (1/h)") # Table S1 KA: 31.2 1/day (1.30 1/h), RSE 18.1%
    ld1 <- log(3.44); label("Duration of the zero-order input into the depot D1 (h)") # Table S1 D1: 0.143 day (3.44 h), RSE 8.50%
    lcl <- log(81.9); label("Apparent clearance CL/F at 75 kg (L/h)") # Table S1 CL/F: 1965 L/day (81.9 L/h), RSE 3.50%
    lvc <- log(4016); label("Apparent volume of distribution V/F at 75 kg (L)") # Table S1 V/F: 4016 L, RSE 4.30%

    cov_wt_cl <- fixed(0.75); label("Allometric exponent of body weight on CL/F (unitless)") # Table S1 'Effect of WT on CL/F' 0.75, footnote a: allometric coefficients fixed
    cov_wt_vc <- fixed(1); label("Allometric exponent of body weight on V/F (unitless)") # Table S1 'Effect of WT on V/F' 1, footnote a: allometric coefficients fixed

    # Between-patient variability printed as CV%; converted with
    # omega^2 = log(1 + CV^2) because the table does not define its CV.
    # Correlation CL-V 0.487 gives the covariance r * sqrt(var_CL * var_V).
    etalcl + etalvc ~ c(
      log(1 + 0.402^2),
      0.487 * sqrt(log(1 + 0.402^2) * log(1 + 0.401^2)),
      log(1 + 0.401^2)
    ) # Table S1 BPV CL/F 40.2 CV% (shrinkage 1.58%), V/F 40.1 CV% (16.1%), correlation CL-V 0.487
    etalka ~ log(1 + 0.631^2) # Table S1 BPV KA 63.1 CV% (shrinkage 69.9%)
    etald1 ~ log(1 + 0.422^2) # Table S1 BPV D1 42.2 CV% (shrinkage 42.2%)

    addSd <- 41.9; label("Additive residual error SD (ng/mL)") # Table S1 sigma1 (additive) 41.9 ng/mL, RSE 17.3%; Results text 41.9 ng/mL
    propSd <- 0.190; label("Proportional residual error SD (fraction)") # Table S1 sigma2 (proportional) 19.0%, RSE 5.80%
  })

  model({
    ka <- exp(lka + etalka)
    d1 <- exp(ld1 + etald1)
    cl <- exp(lcl + etalcl) * (WT / 75)^cov_wt_cl
    vc <- exp(lvc + etalvc) * (WT / 75)^cov_wt_vc

    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # Sequential zero-/first-order input: each dose enters the depot at a
    # constant rate over d1 (dose records need rate = -2), then is absorbed
    # first-order.
    dur(depot) <- d1

    # Dose in mg and volume in L give mg/L; x 1000 gives ng/mL.
    Cc <- 1000 * central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
