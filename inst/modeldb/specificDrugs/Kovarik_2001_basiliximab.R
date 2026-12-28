Kovarik_2001_basiliximab <- function() {
  description <- paste(
    "Two-compartment population PK model for basiliximab (chimeric anti-CD25",
    "IgG1 monoclonal antibody) in adult de novo liver allograft recipients,",
    "parameterized as the central volume and first-order rate constants k,",
    "k12 and k21 (NONMEM ADVAN3 TRANS1) with intravenous bolus input and",
    "linear elimination. Exponential IIV on all four parameters (diagonal) and",
    "a combined exponential (proportional) plus additive residual error. No",
    "covariates were entered; the model was the Bayesian prior for the phase 3",
    "covariate screen.",
    sep = " "
  )
  reference <- paste(
    "Kovarik JM, Nashan B, Neuhaus P, Clavien PA, Gerbeau C, Hall ML, Korn A,",
    "on behalf of the Simulect Liver Transplant Study Group. A population",
    "pharmacokinetic screen to identify demographic-clinical covariates of",
    "basiliximab in liver transplantation. Clin Pharmacol Ther.",
    "2001;69(4):201-209. doi:10.1067/mcp.2001.114887.",
    sep = " "
  )
  vignette <- "Kovarik_2001_basiliximab"
  units <- list(time = "day", dosing = "mg", concentration = "ug/mL")

  covariateData <- list()

  covariatesDataExcluded <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Screened against the phase 3 empirical Bayes estimates by loess and",
        "linear regression (range 40-138 kg); not correlated with distribution",
        "volumes or clearance (P >= .18, <= 1.1% of the interpatient",
        "variability). Not part of the model (Results, 'Demographic-clinical",
        "covariates').",
        sep = " "
      ),
      source_name = "weight"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Screened as for WT (range 20-68 years); no significant correlation",
        "with distribution volumes or clearance. Not part of the model.",
        sep = " "
      ),
      source_name = "age"
    ),
    SEXF = list(
      description = "Biological sex, 1 = female, 0 = male",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = paste(
        "Screened by unpaired t test on clearance (P = .84). Not part of the",
        "model.",
        sep = " "
      ),
      source_name = "sex"
    )
  )

  compartmentData <- list(
    central = list(analyte = "basiliximab", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "basiliximab", units = "mg", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 23L,
    n_studies = 1L,
    disease_state = "Adult de novo liver allograft recipients (primary liver transplant)",
    dose_range = paste(
      "Phase 2 model-development study: basiliximab intravenous bolus with",
      "intensive sampling (334 serum concentrations, 14.5 +/- 2.2 per patient;",
      "dose regimen described in Kovarik 1998, Clin Pharmacol Ther 64:66-72).",
      "Phase 3 application: 20 mg IV bolus within 6 h after graft perfusion",
      "(day 0) and 20 mg on day 4 (total 40 mg).",
      sep = " "
    ),
    co_medication = "Cyclosporine (ciclosporin) microemulsion and corticosteroids",
    regions = "Multinational (Europe, North America)",
    notes = paste(
      "The population model (Table I) was fitted with NONMEM IV (FOCE) to the",
      "phase 2 intensive-sampling data of 23 de novo liver transplant",
      "recipients; the demographics of that cohort are reported in Kovarik",
      "1998, not in this paper. The model then served as the Bayesian prior",
      "for individual estimates in 184 phase 3 basiliximab-treated patients",
      "(1533 samples, 8.3 +/- 1.4 per patient, sampled up to week 12): 124 men",
      "and 64 women of the 188 intent-to-treat patients, age 49 +/- 10 years",
      "(range 20-68), weight 78 +/- 18 kg (range 40-138), 90% white, 4% Asian,",
      "4% black, 2% other (Results, 'Phase 3 study population'). Covariates",
      "screened on the phase 3 empirical Bayes estimates (weight, age, sex,",
      "ethnicity, history of alcoholism, hepatitis C status, postoperative",
      "bleeding, cumulative ascites drainage) were not entered into the model;",
      "only the cumulative drained ascites volume correlated with clearance",
      "(r = 0.539).",
      sep = " "
    )
  )

  ini({
    # Table I, 'Basiliximab population pharmacokinetic parameters from phase 2
    # data' (population estimate +/- SE). Rate constants in 1/day.
    lkel <- log(0.243); label("Elimination rate constant from the central compartment (1/day)") # Table I, k = 0.243 day^-1
    lk12 <- log(0.104); label("Central-to-peripheral rate constant (1/day)") # Table I, k12 = 0.104 day^-1
    lk21 <- log(0.319); label("Peripheral-to-central rate constant (1/day)") # Table I, k21 = 0.319 day^-1
    lvc <- log(5.47); label("Central volume of distribution (L)") # Table I, VC = 5.47 L

    # Exponential interpatient variability; Table I 'Interpatient variance'
    # column (the printed %CV equals 100*sqrt(variance)). No covariances
    # are reported, so the OMEGA matrix is diagonal.
    etalkel ~ 0.174 # Table I, k interpatient variance 0.174 (41.7% CV)
    etalk12 ~ 0.462 # Table I, k12 interpatient variance 0.462 (68.0% CV)
    etalk21 ~ 0.885 # Table I, k21 interpatient variance 0.885 (94.1% CV)
    etalvc ~ 0.097 # Table I, VC interpatient variance 0.097 (31.1% CV)

    # Heteroscedastic residual error: an exponential term with variance
    # sigma^2 and an additive constant term beta (Methods, 'Pharmacokinetic
    # evaluation'; Table I 'Error model').
    propSd <- sqrt(0.034); label("Proportional (exponential) residual error (fraction)") # Table I, sigma^2 = 0.034 (SD = 0.184)
    addSd <- 0.084; label("Additive residual error (ug/mL)") # Table I, beta = 0.084 ug/mL
  })

  model({
    kel <- exp(lkel + etalkel)
    k12 <- exp(lk12 + etalk12)
    k21 <- exp(lk21 + etalk21)
    vc <- exp(lvc + etalvc)

    d/dt(central) <- -(kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Dose in mg and volume in L give mg/L, numerically equal to ug/mL.
    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
