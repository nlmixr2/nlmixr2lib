Widmer_2006_imatinib_base <- function() {
  description <- paste0(
    "One-compartment population PK model with first-order absorption and ",
    "first-order elimination for oral imatinib in adults with ",
    "gastrointestinal stromal tumor or chronic myeloid leukemia (Widmer ",
    "2006). This is the COVARIATE-FREE BASE MODEL evaluated by Yang 2025 ",
    "(Table 1, footnote c): no covariate is retained, so CL/F and Vc/F are ",
    "typical values only. Inter-individual variability is estimated on ",
    "CL/F and Vc/F independently; residual error is proportional. ",
    "TRANSCRIBED FROM A SECONDARY SOURCE: parameter values come from ",
    "Table 1 of Yang 2025, an external evaluation of 15 published imatinib ",
    "population PK models, preserved here so the Yang 2025 external ",
    "evaluation vignette reproduces what Yang 2025 evaluated. For the ",
    "primary-paper re-extractions from Widmer 2006 (with 2010 erratum ",
    "PMC2911563), see Widmer_2006_imatinib (final saturable alpha-1 acid ",
    "glycoprotein binding model, n = 51), Widmer_2006_imatinib_agp_renal ",
    "(Appendix IV n = 47 AGP + Cockcroft-Gault creatinine clearance ",
    "subpopulation model), and Widmer_2006_imatinib_demographic (Appendix ",
    "I n = 59 demographic covariates model)."
  )
  reference <- paste0(
    "Widmer N, Decosterd LA, Csajka C, Leyvraz S, Duchosal MA, Rosselet A, ",
    "Rochat B, Eap CB, Henry H, Biollaz J, Buclin T. Population ",
    "pharmacokinetics of imatinib and the role of alpha-acid glycoprotein. ",
    "Br J Clin Pharmacol. 2006;62(1):97-112. ",
    "doi:10.1111/j.1365-2125.2006.02719.x. ",
    "PARAMETER SOURCE (secondary): Yang T, Rasmussen ASB, Weimann A, ",
    "Thastrup M, Rank CU, Als-Nielsen B, Malmros J, Wik HS, Lohi O, ",
    "Overgaard U, Johannsdottir IMR, Vaitkeviciene G, Dalhoff K, ",
    "Schmiegelow K, Lund TM. Published population pharmacokinetic models ",
    "of imatinib perform poorly on TDM data from pediatric patients. ",
    "Target Oncol. 2025;20(5):871-886. Table 1, row 'Widmer et al. (2006)' ",
    "and Table 1 footnote c. doi:10.1007/s11523-025-01172-2."
  )
  vignette <- "Yang_2025_imatinib_external_evaluation"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")
  dosing <- c("depot", "central")

  compartmentData <- list(
    depot = list(analyte = "imatinib", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "imatinib", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list()

  covariatesDataExcluded <- list(
    AAG = list(
      description = "Alpha-1 acid glycoprotein concentration",
      units = "g/L",
      type = "continuous",
      notes = paste0(
        "Omitted from this Yang 2025 Table 1 base model because Yang 2025 ",
        "Table 1 footnote c states that the external evaluation 'used the ",
        "demographic base model for imatinib in Widmer's paper', and Yang ",
        "2025 Table 1 lists this row's covariates as 'None'. The primary ",
        "paper's saturable AGP binding model is implemented in ",
        "Widmer_2006_imatinib.R (n = 51) and ",
        "Widmer_2006_imatinib_agp_renal.R (n = 47 with CRCL)."
      )
    ),
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      notes = paste0(
        "Omitted from this Yang 2025 base model; retained in the primary ",
        "demographic model (Widmer_2006_imatinib_demographic.R) and final ",
        "AGP model (Widmer_2006_imatinib.R)."
      )
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = paste0(
        "Omitted from this Yang 2025 base model; retained in the primary ",
        "demographic model (Widmer_2006_imatinib_demographic.R)."
      )
    ),
    SEXF = list(
      description = "Sex (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      notes = paste0(
        "Omitted from this Yang 2025 base model; retained in the primary ",
        "demographic model (Widmer_2006_imatinib_demographic.R)."
      )
    ),
    TUMTP_GIST = list(
      description = "Gastrointestinal stromal tumor indicator (1 = GIST, 0 = CML)",
      units = "(binary)",
      type = "binary",
      notes = paste0(
        "Omitted from this Yang 2025 base model; retained in the primary ",
        "demographic model (Widmer_2006_imatinib_demographic.R) and final ",
        "AGP model (Widmer_2006_imatinib.R)."
      )
    ),
    CRCL = list(
      description = "Cockcroft-Gault creatinine clearance",
      units = "mL/min",
      type = "continuous",
      notes = paste0(
        "Omitted from this Yang 2025 base model; see ",
        "Widmer_2006_imatinib_agp_renal.R for the Appendix IV n = 47 AGP ",
        "subpopulation model encoding Cockcroft-Gault CRCL on CLu and Vd."
      )
    )
  )

  population <- list(
    species = "human",
    n_subjects = 59L,
    n_studies = 1L,
    n_observations = "321 imatinib plasma concentrations (Widmer 2006 Methods; Yang 2025 Table 1)",
    age_range = "20-79 years",
    age_median = "55 years",
    weight_range = "44-110 kg",
    weight_median = "71 kg",
    sex_female_pct = 44.1,
    disease_state = paste0(
      "Adults with gastrointestinal stromal tumor (GIST, n = 38), chronic ",
      "myeloid leukemia (CML, n = 20), or acute lymphoblastic leukemia ",
      "(ALL, n = 1) (Widmer 2006 Table 1; Yang 2025 Table 1)"
    ),
    dose_range = "Oral imatinib 150-800 mg total daily dose",
    regions = "Switzerland",
    bioanalytical = "HPLC, limit of quantification 50 ng/mL (Widmer 2006 Methods; Yang 2025 Table 1)",
    notes = paste0(
      "Parameters in this file preserve the covariate-free base model ",
      "transcribed from Yang 2025 Table 1. Demographic medians, ranges, ",
      "and sex split verified from Widmer 2006 Table 1 (p. 99)."
    )
  )

  ini({
    # ----- Structural parameters (Yang 2025 Table 1, Widmer row) -----
    lka <- log(0.61); label("First-order absorption rate constant ka (1/h)")  # Yang 2025 Table 1: Ka = 0.61; Widmer 2006 Table 2 Demographic: ka = 0.61 /h
    lcl <- log(14.3); label("Apparent oral clearance CL/F (L/h)")  # Yang 2025 Table 1: CL/F = 14.3; Widmer 2006 Table 2 Demographic: CL = 14.3 L/h
    lvc <- log(347); label("Apparent central volume of distribution Vc/F (L)")  # Yang 2025 Table 1: Vc/F = 347; Widmer 2006 Table 2 Demographic: Vd = 347 L

    # ----- Inter-individual variability -----
    # Yang 2025 Table 1 reports 'CV%(CL): 36%' and 'CV%(Vc): 63%' with no
    # covariance term, so the two etas are carried as independent diagonal
    # elements. The tabulated CV% is taken as omega (the log-scale standard
    # deviation), so the variance is (CV/100)^2 -- the convention used
    # throughout Yang_2025_imatinib_external_evaluation.Rmd.
    etalcl ~ 0.1296  # Yang 2025 Table 1: CV%(CL) 36% -> omega^2 = 0.36^2
    etalvc ~ 0.3969  # Yang 2025 Table 1: CV%(Vc) 63% -> omega^2 = 0.63^2

    # ----- Residual unexplained variability -----
    propSd <- 0.31; label("Proportional residual error (fraction)")  # Yang 2025 Table 1: Prop 31%; Widmer 2006 Table 2 Demographic: sigma = 31%
  })

  model({
    # ----- 1. Individual parameters -----
    ka <- exp(lka)
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)

    # ----- 2. Micro-constants -----
    kel <- cl / vc

    # ----- 3. ODE system -----
    d/dt(depot)   <- -ka * depot
    d/dt(central) <-  ka * depot - kel * central

    # ----- 4. Observation and error -----
    # central is mg and vc is L, so central/vc is mg/L; x 1000 gives ng/mL.
    Cc <- 1000 * central / vc
    Cc ~ prop(propSd)
  })
}
