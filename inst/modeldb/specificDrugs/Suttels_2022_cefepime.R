Suttels_2022_cefepime <- function() {
  description <- paste(
    "Two-compartment intravenous population PK model for cefepime derived by",
    "quality-score-weighted meta-analysis of 10 published PopPK studies",
    "(353 patients, 3,899 samples) for the Tucuxi Bayesian TDM software and",
    "externally evaluated in 119 non-critically ill hospitalized adults",
    "(168 steady-state trough concentrations; Suttels 2022). Clearance is",
    "additive in a non-renal intercept (0.9 L/h) and a renal arm linear in",
    "glomerular filtration rate (0.85 * GFR [L/h], typical 6.0 L/h at",
    "100 mL/min = 6 L/h). Central volume scales linearly with body weight",
    "(0.2 * WT, typical 14.0 L at 70 kg); peripheral volume (14.0 L) and",
    "intercompartmental clearance (17.0 L/h) are covariate-free. Uncorrelated",
    "log-normal interindividual variability on CL (45% CV), Vc (50% CV) and",
    "Vp (35% CV), none on Q, and proportional residual error (25% CV). All",
    "parameters are fixed literature-meta-analysis consensus priors (not",
    "re-estimated on the 119-patient retrospective TDM cohort).",
    sep = " "
  )

  reference <- paste(
    "Suttels V, Andre P, Thoma Y, Veuve F, Decosterd L, Guery B, Buclin T.",
    "Therapeutic drug monitoring of cefepime in a non-critically ill",
    "population: retrospective assessment and potential role for model-based",
    "dosing. JAC Antimicrob Resist. 2022;4(2):dlac043.",
    "doi:10.1093/jacamr/dlac043. PMID:35465238. PMCID:PMC9021014.",
    "Model parameters from Supplementary data Appendix and Table S4.",
    sep = " "
  )

  vignette <- "Suttels_2022_cefepime"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    central = list(
      analyte = "cefepime",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "cefepime",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list(
    CRCL = list(
      description = "Estimated glomerular filtration rate / creatinine clearance",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Drives the renal clearance arm of Table S4: CL = 0.9 + 0.85 * GFR",
        "[L/h], standardized to GFR = 6 L/h (= 100 mL/min). model() converts",
        "CRCL from mL/min to L/h via CRCL * 0.06 (= 60 / 1000). Supplementary",
        "Table S3 specifies that eCLcr in the meta-analyzed studies was",
        "usually derived from serum creatinine with the Cockcroft-Gault",
        "formula (raw mL/min, not BSA-normalized), whereas the institutional",
        "dosing table (Table S1) and clinical summaries in the main text",
        "used 4-variable MDRD eGFR (mL/min/1.73 m^2). Both enter with the",
        "same numeric conversion (100 -> 6 L/h); supply Cockcroft-Gault CrCl",
        "(mL/min) to match the Tucuxi a priori predictions of Figure 2b and",
        "Figure S1.",
        sep = " "
      ),
      source_name = "GFR (Table S4) / eCLcr (Table S3)"
    ),
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Linearly scales central volume of distribution per Table S4:",
        "Vc = 0.2 * BW = 14.0 * (WT / 70)^1, with reference weight 70 kg.",
        "Retrospective comparative cohort (Table 2, n = 104): mean 73.7 kg,",
        "range 31-130 kg.",
        sep = " "
      ),
      source_name = "BW"
    )
  )

  # Covariates present in individual studies of the 10-study systematic review
  # (Supplementary Table S3) but excluded when synthesizing the consensus
  # Table S4 model ("We decided to retain only the covariates most regularly
  # found to influence PK parameters, i.e. glomerular filtration rate (GFR) on
  # drug clearance and body weight (BW) on central distribution volumes").
  covariatesDataExcluded <- list(
    CREAT = list(
      description = "Serum creatinine",
      units = "umol/L",
      type = "continuous",
      notes = paste(
        "Present as a direct covariate on CL in one meta-analyzed study",
        "(Georges 2008, Ref. 6 in Table S3); excluded from the aggregated",
        "Table S4 model in favor of GFR/eCLcr. Comparative cohort (Table 2,",
        "n = 104): mean 87 umol/L, range 22-437 umol/L.",
        sep = " "
      ),
      source_name = "Creatinine"
    ),
    BSA = list(
      description = "Body surface area",
      units = "m^2",
      type = "continuous",
      notes = paste(
        "Present as a covariate on CL in one meta-analyzed study (Rhodes",
        "2017, Ref. 10 in Table S3); excluded from the aggregated Table S4",
        "model.",
        sep = " "
      ),
      source_name = "BSA"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 353L,
    n_studies = 10L,
    n_samples = 3899L,
    n_subjects_validation = 119L,
    n_subjects_comparative = 104L,
    n_samples_validation = 168L,
    age_range = "20-92 years (mean 63 years; 36% >= 65 years; validation comparative cohort n = 104, Table 2)",
    weight_range = "31-130 kg (mean 73.7 kg; validation comparative cohort n = 104, Table 2)",
    sex_female_pct = 35,
    race_ethnicity = "Not reported for overall cohort (Table 1 neurotoxicity cases: 8/9 Caucasian, 1 not stated; single Swiss tertiary centre)",
    disease_state = paste(
      "Model derivation: 10 published cefepime PopPK studies across healthy",
      "subjects, ICU patients (pneumonia, severe sepsis, some on",
      "haemodialysis), bronchial carcinoma and febrile neutropenia (Table S2).",
      "External evaluation: non-critically ill hospitalized adults receiving",
      "intermittent 30-min IV cefepime infusions (63.5% agranulocytosis;",
      "pulmonary 35.6%, GI 25%, BSI 14.4% infections; Table 2). Critically",
      "ill, paediatric, haemodialysed and continuous-infusion patients",
      "excluded from the evaluation cohort.",
      sep = " "
    ),
    renal_function = paste(
      "Serum creatinine mean 87 umol/L (range 22-437 umol/L) in comparative",
      "cohort (n = 104, Table 2). Model standardized to GFR = 6 L/h",
      "(100 mL/min; Table S4).",
      sep = " "
    ),
    dose_range = paste(
      "Evaluation cohort initial table-based dosing: 1000 mg q24h to",
      "2000 mg q8h (median 2000 mg q12h; mean TDD 4625 mg/24h) as 30-min",
      "intermittent IV infusions (Table S1, Level 1a/1b). Derivation studies:",
      "typically 2 g q12h or 2 g q8h (Table S2).",
      sep = " "
    ),
    regions = "Switzerland (CHUV, Lausanne) for external evaluation; international literature for 10-study derivation meta-analysis",
    assay = paste(
      "HPLC-MS/MS plasma total cefepime; LLOQ 0.05-0.08 ug/L; intra-/inter-assay",
      "bias -6.8% to +8.0%, CV 2.2% to 9.7% (Materials and methods). Target",
      "total trough 4-16 mg/L (best 8 mg/L; P. aeruginosa 8-16 mg/L, best",
      "12 mg/L), assuming ~80% average unbound fraction.",
      sep = " "
    ),
    notes = paste(
      "Parameters in Table S4 are rounded quality-score-weighted averages",
      "from 10 published PopPK studies (Ette 1995, Breilh 2001, Tam 2003,",
      "Roos 2006, Georges 2008, Nicasio 2009, Delattre 2012, Jonckheere",
      "2016, Rhodes 2017, Ullah 2019; Tables S2-S3), weighted by",
      "log10(N_patients) + log10(N_samples), rounded and implemented in",
      "Tucuxi without re-estimation on the 119-patient CHUV cohort. Baseline",
      "demographics of the comparative subset (n = 104) are in main Table 2;",
      "neurotoxicity cases (n = 9) are in main Table 1.",
      sep = " "
    )
  )

  ini({
    # =========================================================================
    # All parameters are from Suttels 2022 Supplementary data Appendix and
    # Table S4 ('PopPK model used in this study'). Because every value is a
    # rounded literature-meta-analysis consensus prior held constant during
    # external evaluation in Tucuxi (no NLME re-estimation on the 119-patient
    # cohort), all entries are wrapped in fixed().
    # =========================================================================

    # Structural clearance parameters: CL = 0.9 + 0.85 * GFR [L/h] (Table S4)
    # At reference GFR = 6 L/h (100 mL/min): CL = 0.9 + 0.85 * 6 = 6.0 L/h.
    lcl_nonrenal <- fixed(log(0.9))
    label("Non-renal cefepime clearance intercept (L/h)") # Table S4 equation 'CL = 0.9 + 0.85*GFR [L/h]'

    cov_crcl_cl_renal <- fixed(0.85)
    label("Renal cefepime clearance slope on GFR in L/h (unitless)") # Table S4 equation and Coefficient = 0.85

    # Central volume: Vc = 0.2 * BW = 14.0 * (WT / 70)^1 (Table S4)
    lvc <- fixed(log(14.0))
    label("Central volume of distribution at 70 kg body weight (L)") # Table S4 'Central distribution volume [L]' Typical value = 14.0

    cov_wt_vc <- fixed(1)
    label("Body-weight exponent on central volume of distribution (unitless)") # Table S4 'Central distribution volume [L]' BW coefficient = 1 ('Vc = 0.2 * BW')

    # Peripheral volume and intercompartmental clearance (covariate-free)
    lvp <- fixed(log(14.0))
    label("Peripheral volume of distribution (L)") # Table S4 'Peripheral distribution Volume [L]' Typical value = 14.0

    lq <- fixed(log(17.0))
    label("Intercompartmental clearance (L/h)") # Table S4 'Intercompartmental clearance [L/h]' Typical value = 17.0

    # Interindividual variability: Table S4 reports proportional CV% on CL
    # (45%), Vc (50%), and Vp (35%), and no IIV on Q ('not assumed to vary
    # among patients'). Converted to log-normal variance via log(CV^2 + 1).
    # No parameter correlations are reported (diagonal matrix).
    etalcl ~ fixed(0.1844027) # Table S4 CL CV% = 45%; log(0.45^2 + 1) = 0.1844027
    etalvc ~ fixed(0.2231436) # Table S4 Vc CV% = 50%; log(0.50^2 + 1) = 0.2231436
    etalvp ~ fixed(0.1155583) # Table S4 Vp CV% = 35%; log(0.35^2 + 1) = 0.1155583

    # Residual variability: Table S4 ('merely a proportional one', Prop. CV% = 25%)
    propSd <- fixed(0.25)
    label("Proportional residual error (fraction)") # Table S4 'Residual variability' Prop. CV% = 25%
  })

  model({
    # 1. Convert CRCL (mL/min) to GFR in L/h (100 mL/min = 6 L/h; Appendix & Table S4)
    gfr_lh <- CRCL * 0.06

    # 2. Individual PK parameters (Table S4)
    cl_nonren <- exp(lcl_nonrenal)
    cl_renal <- cov_crcl_cl_renal * gfr_lh
    cl <- (cl_nonren + cl_renal) * exp(etalcl)

    vc <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc
    vp <- exp(lvp + etalvp)
    q <- exp(lq)

    # 3. Micro-constants
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # 4. ODE system (2-compartment IV disposition)
    d/dt(central) <- -(kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # 5. Plasma concentration (mg / L = mg/L) and proportional residual error
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
