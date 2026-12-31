Maritaz_2025_nivolumab <- function() {
  description <- "Two-compartment population PK model for intravenous nivolumab in adult patients with metastatic renal cell carcinoma (NIVOREN) or metastatic melanoma (NIVIPIT) (Maritaz 2025)"
  reference <- paste(
    "Maritaz C, Combarel D, Dalban C, Blondel L, Broutin S, Marabelle A,",
    "Albiges L, Paci A. Nivolumab plasma concentration and clearance",
    "associated with overall survival in patients with renal cell carcinoma.",
    "J Immunother Cancer. 2025;13(1):e010059.",
    "doi:10.1136/jitc-2024-010059.",
    "Intercompartmental clearance Q and peripheral volume VP fixed from",
    "Bajaj et al. (2017) CPT Pharmacometrics Syst Pharmacol 6(1):58-66;",
    "see modellib('Bajaj_2017_nivolumab').",
    sep = " "
  )
  vignette <- "Maritaz_2025_nivolumab"
  units <- list(time = "h", dosing = "mg", concentration = "ug/mL")

  compartmentData <- list(
    central = list(analyte = "nivolumab", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "nivolumab", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    CONMED_IPI_ANY = list(
      description = "Concomitant ipilimumab indicator (1 = IV nivolumab combined with intratumoral ipilimumab, 0 = IV nivolumab monotherapy)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (IV nivolumab monotherapy without concomitant ipilimumab) in the canonical column. The source model applies Beta_Cl_infusion modality (IV) to IV-only monotherapy (see notes).",
      notes = paste(
        "Reuses canonical CONMED_IPI_ANY (1 = any ipilimumab coadministration,",
        "0 = no ipilimumab). Here concomitant ipilimumab was administered",
        "intratumorally alongside 1 mg/kg IV nivolumab Q3W during the first 4",
        "induction cycles of NIVIPIT, followed by 3 mg/kg IV nivolumab Q2W",
        "monotherapy from Cycle 5 onward, while NIVOREN received IV nivolumab",
        "monotherapy throughout (Supplement Table S4). Because Supplementary",
        "Table S10 names the row 'Beta_Cl_infusion modality (IV)' (Table S11:",
        "'Beta_Cl_IV') with estimate 0.82, the effect is applied in model() as",
        "exp(cov_conmed_ipi_any_cl * (1 - CONMED_IPI_ANY)), preserving the printed",
        "coefficient on IV-only monotherapy (CONMED_IPI_ANY = 0). Time-varying",
        "coding within NIVIPIT (1 during Cycles 1-4, 0 from Cycle 5 onward) is",
        "required so this covariate is not collinear with TUMTP_MEL."
      ),
      source_name = "infusion modality (IV)"
    ),
    TUMTP_MEL = list(
      description = "Melanoma tumor-type indicator (1 = metastatic melanoma [NIVIPIT], 0 = metastatic renal cell carcinoma [NIVOREN])",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (metastatic renal cell carcinoma, NIVOREN)",
      notes = paste(
        "Time-fixed per subject. Supplementary Table S10 does not print the",
        "reference category; cross-checking against Main Table 2 (NIVOREN RCC",
        "median CL = 6.0 mL/h, Cycle 3 trough = 48.0 ug/mL, Cycle 7 trough =",
        "72.6 ug/mL) uniquely identifies RCC as reference (0) and melanoma as",
        "1 (exp(1.21) multiplier on CL)."
      ),
      source_name = "Tumor type"
    ),
    ECOG_GE1 = list(
      description = "Baseline Eastern Cooperative Oncology Group (ECOG) performance-status indicator (1 if ECOG >= 1, 0 if ECOG = 0)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (ECOG performance status = 0)",
      notes = paste(
        "Supplementary Table S10 reports Beta_Cl_ECOG PS = 0.38 (RSE 47.3%)",
        "without printing the covariate coding. Encoded as binary ECOG >= 1",
        "following the cited Bajaj 2017 base model (Bajaj_2017_nivolumab),",
        "which is populated in both NIVIPIT (11/37) and NIVOREN (77/132) and",
        "reproduces Main Table 2 NIVOREN median CL (6.0 mL/h) and Cycle 7",
        "trough (72.6 ug/mL); alternative readings (ECOG >= 2 per Main Table 1",
        "grouping or ordinal 0-3) are documented in the validation article."
      ),
      source_name = "ECOG PS"
    ),
    SEXF = list(
      description = "Biological sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male) in the canonical column. The source model uses female as reference (see notes).",
      notes = paste(
        "Time-fixed per subject. Supplementary Table S10 reports Beta_Cl_Sex =",
        "0.59 (RSE 19.2%) without stating the reference category. Cross-checking",
        "against Main Table 2 (NIVOREN 75.2% male, median CL = 6.0 mL/h) and",
        "Bajaj 2017 identifies female as reference (0) and male as 1. Applied in",
        "model() as exp(cov_sexf_cl * (1 - SEXF)) to preserve the canonical SEXF",
        "(1 = female) column and the printed coefficient 0.59."
      ),
      source_name = "Sex"
    ),
    OCC = list(
      description = "Integer pharmacokinetic occasion index (1 to 10) for inter-occasion variability on clearance",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = paste(
        "Supplement Methods lists 10 scheduled PK sampling cycles (C1, C2, C3,",
        "C4, C5, C7, C10, C13, C15, C20) without specifying an explicit Monolix",
        "occasion count. Ten occasions (OCC = 1..10) are encoded, sharing the",
        "common IOV variance Gamma_Cl^2 = 0.76^2 = 0.5776 (Table S10). Pass",
        "OCC = 1 for single-occasion simulations."
      ),
      source_name = "OCC"
    )
  )

  covariatesDataExcluded <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened in the full covariate model (Supplement Results and Table S9; mean 79 kg in NIVIPIT, 75 kg in NIVOREN) and excluded during backward elimination.",
      source_name = "body weight"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened in the full covariate model (Supplement Results and Table S9; range 27-78 years in NIVIPIT, 33-82 years in NIVOREN) and excluded during backward elimination.",
      source_name = "age"
    ),
    CREAT = list(
      description = "Serum creatinine concentration",
      units = "umol/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened in the full covariate model (Supplement Results and Table S9; mean 74.0 umol/L in NIVIPIT, 102 umol/L in NIVOREN) and excluded during backward elimination.",
      source_name = "serum creatinine"
    ),
    CRCL = list(
      description = "CKD-EPI estimated glomerular filtration rate",
      units = "mL/min/1.73 m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened in the full covariate model (Supplement Results and Table S9; mean 103.3 in NIVIPIT, 67.9 in NIVOREN) and excluded during backward elimination.",
      source_name = "GFR (CKD-EPI)"
    ),
    AST = list(
      description = "Aspartate aminotransferase",
      units = "U/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened in the full covariate model (Supplement Results and Table S9; mean 27.0 IU/L in NIVIPIT, 23.6 IU/L in NIVOREN) and excluded during backward elimination.",
      source_name = "AST"
    ),
    TBILI = list(
      description = "Total bilirubin concentration",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened in the full covariate model (Supplement Results and Table S9; mean 9.9 mg/L in NIVIPIT, 9.0 mg/L in NIVOREN) and excluded during backward elimination.",
      source_name = "bilirubin"
    ),
    ALB = list(
      description = "Serum albumin concentration",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened in the full covariate model (Supplement Results and Table S9; mean 42.4 g/L in NIVIPIT, 37.2 g/L in NIVOREN) and excluded during backward elimination.",
      source_name = "albumin"
    ),
    CRP = list(
      description = "C-reactive protein concentration",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened in the full covariate model (Supplement Results and Table S9; mean 12.3 mg/L in NIVIPIT, not reported in NIVOREN) and excluded during backward elimination.",
      source_name = "CRP"
    ),
    NLR = list(
      description = "Neutrophil-to-lymphocyte ratio",
      units = "(ratio)",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened in the full covariate model (Supplement Results) and excluded during backward elimination.",
      source_name = "N/L"
    ),
    LDH = list(
      description = "Serum lactate dehydrogenase concentration",
      units = "U/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened in the full covariate model (Supplement Results and Table S9; mean 355.2 IU/L in NIVIPIT, 224.8 IU/L in NIVOREN) and excluded during backward elimination.",
      source_name = "LDH"
    ),
    TUMSZ = list(
      description = "Baseline tumor burden (tumor size)",
      units = "mm",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened in the full covariate model (Supplement Results and Table S9; mean 49.1 mm in NIVIPIT, 77.7 mm in NIVOREN) and excluded during backward elimination. Main Methods also mentions race and PD-L1 expression status as prespecified covariates not retained in the final model.",
      source_name = "tumor size"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 175L,
    n_studies = 2L,
    age_range = "27-82 years (NIVIPIT 27-78 years; NIVOREN 33-82 years in Table 1, 34-82 years in Table S9)",
    age_median = "64.0 years (NIVOREN PK cohort, n = 137; NIVIPIT median not reported)",
    weight_range = "NIVIPIT mean 79 kg (SD 14.8, CV 18.7%); NIVOREN mean 75 kg (SD 14.3, CV 19.1%)",
    sex_female_pct = 26.3,
    disease_state = "Metastatic renal cell carcinoma after anti-angiogenic failure (NIVOREN, n = 137, 78.3%) and metastatic melanoma (NIVIPIT, n = 38, 21.7%)",
    dose_range = "NIVIPIT: 1 mg/kg IV infusion Q3W for first 4 cycles with intratumoral ipilimumab, then 3 mg/kg IV over 60 min Q2W; NIVOREN: 3 mg/kg IV over 60 min Q2W",
    regions = "France (Gustave Roussy, Villejuif and GETUG-AFU 26 NIVOREN multicenter phase II network)",
    ecog_distribution = "NIVIPIT (n = 37): ECOG 0/1/2 = 26/11/0; NIVOREN (n = 132): ECOG 0/1/2/3 = 55/60/15/2 (Supplement Table S9; Main Table 1 groups NIVOREN as 0-1: 116 [87.9%], 2-3: 16 [12.1%])",
    samples = "394 plasma LC-MS/MS samples (157 from NIVIPIT, 237 from NIVOREN; Supplement Table S4); scheduled at Cycles 1 (post), 2 (pre/post), 3, 4 (pre/post), 5, 7, 10, 13, 15, and 20",
    notes = "Pooled PPK development cohort (N = 175; 129 men, 46 women) from NIVIPIT (n = 38) and NIVOREN (n = 137). Demographics from Main Table 1 and Supplement Tables S4 and S9; final Monolix SAEM parameter estimates from Supplement Table S10. LC-MS/MS quantified total (free + bound) nivolumab in human plasma (range 2.5-500 mg/L)."
  )

  ini({
    # Structural PK parameters -- Supplement Table S10 (Monolix SAEM final model).
    # Cl_pop is the typical clearance at the reference covariate combination:
    # female (SEXF = 1), metastatic RCC (TUMTP_MEL = 0), ECOG PS = 0 (ECOG_GE1 = 0),
    # and intratumoral ipilimumab + IV nivolumab (CONMED_IPI_ANY = 1).
    # Q_pop and VP_pop were fixed from Bajaj et al. (2017) (Supplement Results).
    lcl <- log(0.0014); label("Typical clearance CL_pop for reference covariates (L/h)") # Supplement Table S10 'Cl_pop (L/h)' = 0.0014 (SE 0.00034, RSE 24.6%)
    lvc <- log(3.52); label("Typical central volume of distribution VC_pop (L)") # Supplement Table S10 'VC_pop (L)' = 3.52 (SE 0.2, RSE 5.8%)
    lq <- fixed(log(0.032)); label("Intercompartmental clearance Q_pop, from Bajaj 2017 (L/h)") # Supplement Table S10 'Q_pop (L/h)' = 0.032 (blank SE/RSE; fixed from Bajaj 2017)
    lvp <- fixed(log(2.78)); label("Peripheral volume of distribution VP_pop, from Bajaj 2017 (L)") # Supplement Table S10 'VP_pop (L)' = 2.78 (blank SE/RSE; fixed from Bajaj 2017)

    # Covariate effects on CL -- Supplement Table S10 (Monolix log-linear form:
    # CL = Cl_pop * exp(sum beta_k * X_k)).
    cov_conmed_ipi_any_cl <- 0.82; label("Exponential effect of IV monotherapy vs intratumoral ipilimumab combination on CL; applied as (1 - CONMED_IPI_ANY) (unitless)") # Supplement Table S10 'Beta_Cl_infusion modality (IV)' = 0.82 (SE 0.2, RSE 24.5%)
    cov_tumtp_mel_cl <- 1.21; label("Exponential effect of melanoma tumor type vs RCC on CL (unitless)") # Supplement Table S10 'Beta_Cl_Tumor type' = 1.21 (SE 0.18, RSE 14.7%)
    cov_ecog_ge1_cl <- 0.38; label("Exponential effect of ECOG performance status >= 1 vs 0 on CL (unitless)") # Supplement Table S10 'Beta_Cl_ECOG PS' = 0.38 (SE 0.18, RSE 47.3%)
    cov_sexf_cl <- 0.59; label("Exponential effect of male sex vs female on CL; applied as (1 - SEXF) (unitless)") # Supplement Table S10 'Beta_Cl_Sex' = 0.59 (SE 0.11, RSE 19.2%)

    # Inter-individual variability -- Supplement Table S10 reports Monolix SDs
    # of lognormal random effects; nlmixr2 ini() takes variances (SD^2).
    # Omega_VP has blank SE/RSE in Table S10 and is encoded as fixed per Monolix convention.
    etalcl ~ 0.25^2 # Supplement Table S10 'Omega_Cl' = 0.25 (SE 0.077, RSE 31.1%); variance 0.0625
    etalvc ~ 0.29^2 # Supplement Table S10 'Omega_VC' = 0.29 (SE 0.048, RSE 16.7%); variance 0.0841
    etalvp ~ fixed(0.1^2) # Supplement Table S10 'Omega_VP' = 0.1 (blank SE/RSE); variance 0.01

    # Inter-occasion variability on log-CL across 10 scheduled PK cycles
    # (C1, C2, C3, C4, C5, C7, C10, C13, C15, C20; Supplement Methods).
    # Shared Monolix SD Gamma_Cl = 0.76 squared to variance 0.5776.
    etaiov_cl_1 ~ 0.76^2 # Supplement Table S10 'Gamma_Cl' = 0.76 (SE 0.064, RSE 8.43%); variance 0.5776
    etaiov_cl_2 ~ fixed(0.76^2) # Occasion 2 shared IOV variance on CL (equal to occasion 1)
    etaiov_cl_3 ~ fixed(0.76^2) # Occasion 3 shared IOV variance on CL (equal to occasion 1)
    etaiov_cl_4 ~ fixed(0.76^2) # Occasion 4 shared IOV variance on CL (equal to occasion 1)
    etaiov_cl_5 ~ fixed(0.76^2) # Occasion 5 shared IOV variance on CL (equal to occasion 1)
    etaiov_cl_6 ~ fixed(0.76^2) # Occasion 6 shared IOV variance on CL (equal to occasion 1)
    etaiov_cl_7 ~ fixed(0.76^2) # Occasion 7 shared IOV variance on CL (equal to occasion 1)
    etaiov_cl_8 ~ fixed(0.76^2) # Occasion 8 shared IOV variance on CL (equal to occasion 1)
    etaiov_cl_9 ~ fixed(0.76^2) # Occasion 9 shared IOV variance on CL (equal to occasion 1)
    etaiov_cl_10 ~ fixed(0.76^2) # Occasion 10 shared IOV variance on CL (equal to occasion 1)

    # Residual error -- Supplement Table S10 Monolix proportional error 'B'.
    propSd <- 0.31; label("Proportional residual error (fraction)") # Supplement Table S10 'B' = 0.31 (SE 0.024, RSE 7.52%)
  })

  model({
    # 1. Derived occasion and covariate indicators
    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    oc3 <- (OCC == 3)
    oc4 <- (OCC == 4)
    oc5 <- (OCC == 5)
    oc6 <- (OCC == 6)
    oc7 <- (OCC == 7)
    oc8 <- (OCC == 8)
    oc9 <- (OCC == 9)
    oc10 <- (OCC == 10)

    iov_cl <- oc1 * etaiov_cl_1 + oc2 * etaiov_cl_2 + oc3 * etaiov_cl_3 +
      oc4 * etaiov_cl_4 + oc5 * etaiov_cl_5 + oc6 * etaiov_cl_6 +
      oc7 * etaiov_cl_7 + oc8 * etaiov_cl_8 + oc9 * etaiov_cl_9 +
      oc10 * etaiov_cl_10

    # Source applies Beta_Cl_infusion modality (IV) to IV-only monotherapy
    # (CONMED_IPI_ANY = 0) and Beta_Cl_Sex to males (SEXF = 0).
    iv_only <- 1 - CONMED_IPI_ANY
    sex_male <- 1 - SEXF

    # 2. Individual PK parameters
    cl <- exp(lcl + etalcl + iov_cl) *
      exp(cov_conmed_ipi_any_cl * iv_only) *
      exp(cov_tumtp_mel_cl * TUMTP_MEL) *
      exp(cov_ecog_ge1_cl * ECOG_GE1) *
      exp(cov_sexf_cl * sex_male)
    vc <- exp(lvc + etalvc)
    q <- exp(lq)
    vp <- exp(lvp + etalvp)

    # 3. Micro-constants
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # 4. Two-compartment IV disposition
    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # 5. Observation and residual error (dose in mg, vc in L -> mg/L = ug/mL)
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
