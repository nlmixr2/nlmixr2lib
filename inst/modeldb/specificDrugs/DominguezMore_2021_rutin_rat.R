DominguezMore_2021_rutin_rat <- function() {
  description <- paste(
    "Preclinical (rat). Two-compartment intravenous population PK model for",
    "the flavonoid rutin (quercetin-3-O-rutinoside) in male Wistar rats,",
    "given either as the pure compound or within a hydroethanolic extract of",
    "Physalis peruviana calyces (Dominguez More 2021). Parameterised in",
    "micro-constants (V, k, k12, k21) with correlated inter-individual",
    "variability on logit(V) and log(k) and combined additive-plus-proportional",
    "residual error. The extract matrix acts as a binary covariate on logit(V)",
    "and log(k), raising central volume and elimination rate constant; dose",
    "level was screened and not retained (linear PK within both sources)."
  )
  reference <- paste(
    "Dominguez More GP, Cardona MI, Sepulveda PM, Echeverry SM,",
    "Oliveira Simoes CM, Aragon DM, Sanjuan VM.",
    "Matrix Effects of the Hydroethanolic Extract of Calyces of",
    "Physalis peruviana L. on Rutin Pharmacokinetics in Wistar Rats",
    "Using Population Modeling. Pharmaceutics. 2021;13(4):535.",
    "doi:10.3390/pharmaceutics13040535",
    sep = " "
  )
  vignette <- "DominguezMore_2021_rutin_physalis"

  units <- list(time = "h", dosing = "ug/kg", concentration = "ng/mL")

  compartmentData <- list(
    central = list(analyte = "rutin", units = "ug/kg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "rutin", units = "ug/kg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    FORM_RUTIN_EXTRACT = list(
      description = "Source of the administered rutin: within the Physalis peruviana calyx extract matrix versus the isolated pure compound",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (pure rutin)",
      notes = paste(
        "Time-fixed per animal; each rat received a single intravenous bolus",
        "of either pure rutin (1.45 or 2.9 mg/kg) or hydroethanolic extract of",
        "Physalis peruviana calyces (250, 500, or 1000 mg/kg, standardised to",
        "14.80 +/- 0.3 ug rutin per mg extract, equivalent to 3.7, 7.4, or",
        "14.8 mg/kg rutin; Table 1). Named GEXT ('covariate extract') in",
        "Table 4 and Eqs. 5-6, and tCOVARIATE_2_G_EXT in Supplement Table S1."
      ),
      source_name = "GEXT"
    )
  )

  covariatesDataExcluded <- list(
    DOSE = list(
      description = "Administered intravenous dose level",
      units = "mg/kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Screened as a categorical covariate across pure rutin (1.45 and",
        "2.9 mg/kg) and P. peruviana extract (250, 500, and 1000 mg/kg,",
        "equivalent to 3.7, 7.4, and 14.8 mg/kg rutin) and not retained",
        "(Section 3.4: 'the doses were not a significant source of variability',",
        "confirming linear PK within both sources)."
      ),
      source_name = "doses"
    )
  )

  population <- list(
    species = "rat (Wistar, male)",
    n_subjects = 25L,
    n_studies = 1L,
    age_range = "7-11 weeks",
    weight_range = "250-300 g",
    sex_female_pct = 0,
    race_ethnicity = "not applicable",
    disease_state = "healthy (fasted 12 h prior to dosing)",
    dose_range = paste(
      "Single intravenous lateral-tail-vein bolus (1 mL/250 g body weight):",
      "pure rutin 1.45 or 2.9 mg/kg (dissolved in DMSO <0.1% and 0.9% NaCl),",
      "or P. peruviana calyx extract 250, 500, or 1000 mg/kg in 0.9% NaCl",
      "(equivalent to 3.7, 7.4, or 14.8 mg/kg rutin)"
    ),
    regions = "Colombia (Universidad Nacional de Colombia, Bogota)",
    notes = paste(
      "Fifty male Wistar rats in total were randomly assigned to 10 groups",
      "(n = 5 per group; Table 1). The five intravenous arms (Groups 1-2 pure",
      "rutin, Groups 5-7 extract; n = 25 rats) informed this model; the five",
      "oral arms (n = 25 rats) informed the companion metabolite model",
      "DominguezMore_2021_quercetin_rat. Blood plasma was sampled at 0, 0.05,",
      "0.166, 0.333, 0.5, 0.75, 1, 1.5, 2, 3, 4, 6, 8, and 12 h and assayed",
      "by a validated UHPLC-UV method (260 nm, range 100-10,000 ng/mL). No",
      "free quercetin was detected in any intravenous sample. Fitted in",
      "Monolix 2019R1 (AIC 4121; validated by VPC with 1000 simulations; see",
      "Sections 2.3-2.6, 3.4, Table 1, Table 4, and Supplement Table S1)."
    )
  )

  ini({
    # ----------------------------------------------------------------------
    # Structural disposition -- Table 4, 'Fixed Effects' block (reference:
    # pure rutin). Parameterised in micro-constants (V, k, k12, k21) per
    # Eqs. 3-4 and Figure 3a.
    #
    # Eq. 5 places V on the LOGIT scale:
    #   log(V / (1 - V)) = log(Vpop / (1 - Vpop)) + beta_V * GEXT + eta_V
    # with Vpop = 0.0646 L/kg (Table 4). The remaining micro-constants are
    # log-transformed (Eqs. 6-8).
    # ----------------------------------------------------------------------
    logitvc <- log(0.0646 / (1 - 0.0646)); label("Logit of central volume of distribution V (unitless)")  # Table 4: Vpop = 0.0646 L/kg (SE 0.00662, RSE 10.2%); Eq. 5 logit-normal
    lkel    <- log(1.47);                  label("Elimination rate constant k (1/h)")                     # Table 4: kpop = 1.47 1/h (SE 0.0812, RSE 5.54%)
    lk12    <- log(2.6);                   label("Central-to-peripheral distribution rate constant k12 (1/h)")  # Table 4: k12_pop = 2.6 1/h (SE 1.1, RSE 42.3%)
    lk21    <- log(13.6);                  label("Peripheral-to-central distribution rate constant k21 (1/h)")  # Table 4: k21_pop = 13.6 1/h (SE 4.37, RSE 32.2%)

    # ----------------------------------------------------------------------
    # Extract-matrix covariate effects -- Table 4 and Eqs. 5-6.
    # beta_V acts additively on logit(V); beta_k acts additively on log(k).
    # ----------------------------------------------------------------------
    cov_form_rutin_extract_vc  <- 0.478; label("Extract-matrix shift on logit(V) (unitless)")  # Table 4: beta_VGEXT = 0.478 (SE 0.128, RSE 26.8%); Eq. 5
    cov_form_rutin_extract_kel <- 0.395; label("Extract-matrix shift on log(k) (unitless)")    # Table 4: beta_kGEXT = 0.395 (SE 0.0622, RSE 15.8%); Eq. 6

    # ----------------------------------------------------------------------
    # Inter-individual variability -- Table 4 'Standard Deviation of the
    # Random Effects' and 'Correlations' blocks. Tabulated Omega values are
    # SDs and are squared to variances; covariance = r * SD_V * SD_k =
    # -0.701 * 0.306 * 0.147 = -0.031532382. No random effects on k12 or k21
    # (Eqs. 7-8).
    # ----------------------------------------------------------------------
    etalogitvc + etalkel ~ c(
      0.093636,
      -0.031532, 0.021609
    )  # Table 4: 'Omega V' = 0.306 (RSE 15.3%) -> 0.306^2; 'Omega k' = 0.147 (RSE 15.8%) -> 0.147^2; 'Corr k V' = -0.701 (RSE 15.8%) -> -0.031532

    # ----------------------------------------------------------------------
    # Residual error -- Table 4 'Error Model Parameters' (combined additive
    # and proportional model, Section 3.4). Additive SD a is in ng/mL
    # (assay concentration unit; see Table 2 and Section 3.2).
    # ----------------------------------------------------------------------
    addSd  <- 38.9;  label("Additive residual error (ng/mL)")        # Table 4: a = 38.9 ng/mL (SE 6.47, RSE 16.6%)
    propSd <- 0.128; label("Proportional residual error (fraction)") # Table 4: b = 0.128 (SE 0.00801, RSE 6.28%)
  })

  model({
    # 1. Individual parameters (Eqs. 5-8)
    logitvc_ind <- logitvc + cov_form_rutin_extract_vc * FORM_RUTIN_EXTRACT + etalogitvc
    vc  <- expit(logitvc_ind)
    kel <- exp(lkel + cov_form_rutin_extract_kel * FORM_RUTIN_EXTRACT + etalkel)
    k12 <- exp(lk12)
    k21 <- exp(lk21)

    # 2. Two-compartment disposition with linear elimination (Eqs. 3-4, Figure 3a)
    d/dt(central)     <- -(kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <-  k12 * central - k21 * peripheral1

    # 3. Observation: dose in ug/kg and vc in L/kg yield ug/L = ng/mL
    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
