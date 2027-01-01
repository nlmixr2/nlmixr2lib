FDA_2021_ozanimod <- function() {
  description <- paste(
    "Two-compartment population PK model for ozanimod (parent drug) with",
    "sequential zero-order release into the depot (duration D1) and",
    "first-order absorption (KA) in healthy volunteers, patients with",
    "relapsing multiple sclerosis (RMS), and patients with moderately to",
    "severely active ulcerative colitis (UC). Sponsor-fitted model (Clinical",
    "PK Report CLG-Certara-UC-358-1) from FDA Multi-disciplinary Review NDA",
    "209899/S-001 (May 27, 2021). CL/F depends on body weight, age, MDRD",
    "eGFR, total bilirubin, and disease type (healthy, RMS vs UC reference);",
    "Vc/F depends on disease type; Ka depends on body weight, sex, and",
    "disease type. Dose records must include rate = -2 so rxode2 applies the",
    "modeled zero-order input duration dur(depot) <- d1. Companion metabolite",
    "model: FDA_2021_ozanimod_CC112273."
  )

  reference <- paste(
    "U.S. Food and Drug Administration (FDA), Center for Drug Evaluation and",
    "Research. Multi-disciplinary Review and Evaluation, NDA 209899 / S-001",
    "(Zeposia, ozanimod capsules; Celgene / Bristol Myers Squibb; ulcerative",
    "colitis efficacy supplement), approved May 27, 2021 (Reference ID",
    "4802024). Section 15.3.2, Figure 12 (doc p. 144) and Table 66 'Parameter",
    "Estimates for the Final PopPK Model for Ozanimod' (doc p. 146; sponsor",
    "Clinical PK Report CLG-Certara-UC-358-1, Table 27). URL:",
    "https://www.accessdata.fda.gov/drugsatfda_docs/nda/2023/209899Orig1s001.pdf.",
    "Reference covariate medians (WT 70 kg, AGE 36 years, TBILI 7 umol/L,",
    "eGFR 99.9 mL/min/1.73 m^2; reference white male non-smoker UC patient)",
    "and covariate functional forms verified against the companion European",
    "Medicines Agency (EMA) Type II Variation Assessment Report for the same",
    "sponsor report CLG-Certara-UC-358-1 (EMA/619305/2021,",
    "EMEA/H/C/004835/II/0002/G, pp. 47-56, Table 20; URL:",
    "https://www.ema.europa.eu/en/documents/variation-report/zeposia-h-c-4835-ii-0002-g-epar-assessment-report-variation_en.pdf).",
    "Log-scale SD residual error convention verified against FDA NDA 209899",
    "(original application) Office of Clinical Pharmacology Review, signed",
    "December 9, 2019 (Reference ID 4529672, Section 4.2, Table 1, p. 45; URL:",
    "https://www.accessdata.fda.gov/drugsatfda_docs/nda/2020/209899Orig1s000ClinPharmR.pdf)."
  )

  vignette <- "FDA_2021_ozanimod"

  paper_specific_residual_sds <- c("expSd_Cc_hv", "expSd_Cc_patient")

  # Oral dose is in mg ozanimod free base (0.92 mg free base = 1.0 mg ozanimod
  # HCl); volumes in L yield central / vc in mg/L, multiplied by 1000 for ng/mL.
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  compartmentData <- list(
    depot = list(analyte = "ozanimod", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "ozanimod", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "ozanimod", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Baseline body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power scaling (WT / 70)^theta on CL/F and KA. Reference 70 kg matches",
        "the pooled dataset median (FDA S-001 Table 62, doc p. 139) and the",
        "typical-subject specification in EMA/619305/2021 p. 55."
      ),
      source_name = "Body weight"
    ),
    AGE = list(
      description = "Baseline age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power scaling (AGE / 36)^theta on CL/F. Reference 36 years matches",
        "the pooled dataset median (FDA S-001 Table 62, doc p. 139) and",
        "EMA/619305/2021 p. 55."
      ),
      source_name = "Age"
    ),
    CRCL = list(
      description = "Baseline estimated glomerular filtration rate (MDRD eGFR, BSA-normalized)",
      units = "mL/min/1.73 m^2",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Derived using the Modification of Diet in Renal Disease (MDRD) formula",
        "(FDA S-001 Table 65 footnote, doc p. 145). Power scaling (CRCL / 99.9)^theta",
        "on CL/F; reference median 99.9 mL/min/1.73 m^2 from EMA/619305/2021 p. 55."
      ),
      source_name = "eGFR"
    ),
    TBILI = list(
      description = "Baseline total serum bilirubin",
      units = "umol/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power scaling (TBILI / 7)^theta on CL/F. Reference median 7 umol/L",
        "from EMA/619305/2021 p. 55."
      ),
      source_name = "Bilirubin"
    ),
    SEXF = list(
      description = "Biological sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Exponential covariate effect exp(cov_sexf_ka * SEXF) on KA.",
      source_name = "Sex (female)"
    ),
    DIS_HEALTHY = list(
      description = "Healthy volunteer disease-status indicator (1 = healthy volunteer, 0 = patient with UC or RMS)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (patient; UC is the model reference when DIS_HEALTHY = 0 and DIS_RMS = 0)",
      notes = paste(
        "Paired with DIS_RMS against the UC reference population (both 0 = UC).",
        "Enters exponentially on CL/F, VC/F, and KA, and also switches the",
        "log-scale residual error SD between healthy subjects (expSd_Cc_hv) and",
        "RMS/UC patients (expSd_Cc_patient)."
      ),
      source_name = "Disease type (healthy)"
    ),
    DIS_RMS = list(
      description = "Relapsing multiple sclerosis (RMS) disease-status indicator (1 = RMS patient, 0 = UC patient or healthy volunteer)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (non-RMS; UC is the model reference when DIS_HEALTHY = 0 and DIS_RMS = 0)",
      notes = paste(
        "Paired with DIS_HEALTHY against the UC reference population (both 0 = UC).",
        "Enters exponentially on CL/F, VC/F, and KA."
      ),
      source_name = "Disease type (RMS)"
    )
  )

  covariatesDataExcluded <- list(
    ALT = list(
      description = "Baseline alanine aminotransferase",
      units = "U/L",
      type = "continuous",
      notes = "Screened on CL/F and VC/F in FDA S-001 Table 65 (doc p. 145); not retained in final model."
    ),
    AST = list(
      description = "Baseline aspartate aminotransferase",
      units = "U/L",
      type = "continuous",
      notes = "Screened on CL/F and VC/F in FDA S-001 Table 65 (doc p. 145); not retained in final model."
    ),
    HEPIMP = list(
      description = "Baseline hepatic impairment indicator (NCI-ODWG)",
      units = "(binary)",
      type = "binary",
      notes = "Screened on CL/F and VC/F in FDA S-001 Table 65 (doc p. 145); not retained in final ozanimod model."
    ),
    RACE_WHITE = list(
      description = "White race indicator",
      units = "(binary)",
      type = "binary",
      notes = "Race screened on CL/F in FDA S-001 Table 65 (doc p. 145); not retained in final ozanimod model."
    ),
    SMOKE = list(
      description = "Baseline smoking status indicator",
      units = "(binary)",
      type = "binary",
      notes = "Screened on CL/F in FDA S-001 Table 65 (doc p. 145); not retained in final ozanimod model."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 2977L,
    n_studies = 10L,
    n_observations = 18834L,
    age_range = "18.0-74.0 years (pooled PopPK dataset; FDA S-001 Table 62, doc p. 139)",
    age_median = "36.0 years (overall); 40.0 years (UC studies RPC01-202 and RPC01-3101)",
    weight_range = "37.8-173 kg (pooled PopPK dataset; FDA S-001 Table 62, doc p. 139)",
    weight_median = "70.0 kg (overall); 70.0 kg (RPC01-202) and 73.0 kg (RPC01-3101)",
    sex_female_pct = 56.5,
    race_ethnicity = c(White = 91.7, Black = 4.1, Asian = 3.2, Other = 1.0),
    disease_state = "Healthy volunteers (9.0%), relapsing multiple sclerosis (60.4%), and moderately to severely active ulcerative colitis (30.6%)",
    dose_range = "Ozanimod 0.23 mg, 0.46 mg, and 0.92 mg oral capsules (equivalent to 0.25, 0.5, and 1.0 mg ozanimod HCl), single and once-daily dosing with 7-day dose escalation",
    renal_function = "Normal 69.9%, mild impairment 29.1%, moderate impairment 1.0% (FDA S-001 Table 61)",
    hepatic_function = "Normal 90.7%, mild impairment 8.8%, moderate impairment 0.4% per NCI-ODWG (FDA S-001 Table 61)",
    smoking_status = "15.9% smokers, 84.1% non-smokers overall (4.2%-5.3% smokers in UC studies; FDA S-001 Table 61)",
    notes = paste(
      "Ten clinical studies pooled (Phase 1 healthy: RPC01-1910, RPC01-1911,",
      "RPC01-1912, RPC01-1913, RPC01-1914; RMS: RPC01-1001, RPC01-201B,",
      "RPC01-301; UC: RPC01-202, RPC01-3101). FDA S-001 p. 139 reports 3,120",
      "ozanimod plasma concentrations from 982 UC patients; EMA/619305/2021",
      "p. 55 reports 18,834 total ozanimod concentrations from 2,977 subjects",
      "overall. Demographic percentages are from FDA S-001 Tables 61-62",
      "(N = 2,890 in the CC112273 summary tables). Sponsor-fitted model",
      "(Clinical PK Report CLG-Certara-UC-358-1)."
    )
  )

  ini({
    # ---- Structural PK parameters (reference: 70 kg, 36 yr, eGFR 99.9, TBILI 7, male UC) ----
    lka <- log(0.0448); label("First-order absorption rate constant (1/h)")           # FDA S-001 Table 66 (p. 146) 'KA [h^-1]' = 0.0448 (RSE 2.31%)
    lcl <- log(174);    label("Apparent oral clearance (L/h)")                        # FDA S-001 Table 66 (p. 146) 'CL/F [L/h]' = 174 (RSE 1.08%)
    lq  <- log(16.4);   label("Apparent intercompartmental clearance (L/h)")          # FDA S-001 Table 66 (p. 146) 'Q/F [L/h]' = 16.4 (RSE 15.7%)
    lvc <- log(119);    label("Apparent central volume of distribution (L)")          # FDA S-001 Table 66 (p. 146) 'VC/F [L]' = 119 (RSE 10.3%)
    lvp <- log(840);    label("Apparent peripheral volume of distribution (L)")       # FDA S-001 Table 66 (p. 146) 'VP/F [L]' = 840 (RSE 7.99%)
    ld1 <- log(6.74);   label("Zero-order input duration into depot (h)")             # FDA S-001 Table 66 (p. 146) 'D1 [h]' = 6.74 (RSE 0.0237%)

    # ---- Covariate effects on CL/F ----
    cov_wt_cl          <-  0.523;  label("Power exponent of body weight on CL/F (unitless)")          # FDA S-001 Table 66 (p. 146) 'Body weight on CL/F' = 0.523 (RSE 4.74%)
    cov_age_cl         <- -0.144;  label("Power exponent of age on CL/F (unitless)")                  # FDA S-001 Table 66 (p. 146) 'Age on CL/F' = -0.144 (RSE 14.5%)
    cov_crcl_cl        <-  0.126;  label("Power exponent of MDRD eGFR on CL/F (unitless)")            # FDA S-001 Table 66 (p. 146) 'eGFR on CL/F' = 0.126 (RSE 22%)
    cov_tbili_cl       <-  0.0538; label("Power exponent of total bilirubin on CL/F (unitless)")      # FDA S-001 Table 66 (p. 146) 'Bilirubin on CL/F' = 0.0538 (RSE 21.3%)
    cov_dis_healthy_cl <-  0.0590; label("Log-scale effect of healthy status on CL/F vs UC (unitless)") # FDA S-001 Table 66 (p. 146) 'Disease type on CL/F (healthy)' = 0.0590 (RSE 32.9%)
    cov_dis_rms_cl     <- -0.0834; label("Log-scale effect of RMS status on CL/F vs UC (unitless)")   # FDA S-001 Table 66 (p. 146) 'Disease type on CL/F (RMS)' = -0.0834 (RSE 16.5%)

    # ---- Covariate effects on VC/F ----
    cov_dis_healthy_vc <- -0.0140; label("Log-scale effect of healthy status on VC/F vs UC (unitless)") # FDA S-001 Table 66 (p. 146) 'Disease type on VC/F (healthy)' = -0.0140 (RSE 689%)
    cov_dis_rms_vc     <- -0.923;  label("Log-scale effect of RMS status on VC/F vs UC (unitless)")     # FDA S-001 Table 66 (p. 146) 'Disease type on VC/F (RMS)' = -0.923 (RSE 9.84%)

    # ---- Covariate effects on KA ----
    cov_wt_ka          <- -0.353;  label("Power exponent of body weight on KA (unitless)")            # FDA S-001 Table 66 (p. 146) 'Body weight on KA' = -0.353 (RSE 10.2%)
    cov_sexf_ka        <-  0.0861; label("Log-scale effect of female sex on KA (unitless)")           # FDA S-001 Table 66 (p. 146) 'Sex on KA (female)' = 0.0861 (RSE 18.3%)
    cov_dis_healthy_ka <- -0.0981; label("Log-scale effect of healthy status on KA vs UC (unitless)") # FDA S-001 Table 66 (p. 146) 'Disease type on KA (healthy)' = -0.0981 (RSE 20.1%)
    cov_dis_rms_ka     <- -0.175;  label("Log-scale effect of RMS status on KA vs UC (unitless)")     # FDA S-001 Table 66 (p. 146) 'Disease type on KA (RMS)' = -0.175 (RSE 10.6%)

    # ---- Inter-individual variability (diagonal variances) ----
    etalka ~ 0.0286 # FDA S-001 Table 66 (p. 146) 'Variance for KA' = 0.0286 (RSE 8.7%)
    etalcl ~ 0.0612 # FDA S-001 Table 66 (p. 146) 'Variance for CL/F' = 0.0612 (RSE 4.12%)
    etalvc ~ 1.58   # FDA S-001 Table 66 (p. 146) 'Variance for VC/F' = 1.58 (RSE 7.58%)
    etald1 ~ 0.0483 # FDA S-001 Table 66 (p. 146) 'Variance for D1' = 0.0483 (RSE 11.9%)

    # ---- Stratified log-scale additive residual error (SD on natural-log scale) ----
    expSd_Cc_patient <- 0.322; label("Log-scale residual SD for RMS or UC patients (unitless)") # FDA S-001 Table 66 (p. 146) 'Additive error for subjects with RMS or UCs' = 0.322 (RSE 1.04%)
    expSd_Cc_hv      <- 0.151; label("Log-scale residual SD for healthy volunteers (unitless)") # FDA S-001 Table 66 (p. 146) 'Additive error for healthy' = 0.151 (RSE 0.0144%)
  })

  model({
    # 1. Individual PK parameters
    cl <- exp(lcl + etalcl + cov_dis_healthy_cl * DIS_HEALTHY + cov_dis_rms_cl * DIS_RMS) *
      (WT / 70)^cov_wt_cl *
      (AGE / 36)^cov_age_cl *
      (CRCL / 99.9)^cov_crcl_cl *
      (TBILI / 7)^cov_tbili_cl

    vc <- exp(lvc + etalvc + cov_dis_healthy_vc * DIS_HEALTHY + cov_dis_rms_vc * DIS_RMS)
    vp <- exp(lvp)
    q  <- exp(lq)

    ka <- exp(lka + etalka + cov_sexf_ka * SEXF + cov_dis_healthy_ka * DIS_HEALTHY + cov_dis_rms_ka * DIS_RMS) *
      (WT / 70)^cov_wt_ka

    d1 <- exp(ld1 + etald1)

    # 2. Micro-constants
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # 3. Two-compartment ODE with sequential zero-order (D1) and first-order (KA) absorption
    d/dt(depot)       <- -ka * depot
    d/dt(central)     <-  ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <-                               k12 * central - k21 * peripheral1

    # 4. Zero-order release duration into depot (dose rows require rate = -2)
    dur(depot) <- d1

    # 5. Observation (mg/L * 1000 = ng/mL) and stratified log-normal residual error
    Cc   <- central / vc * 1000
    w_rv <- expSd_Cc_hv * DIS_HEALTHY + expSd_Cc_patient * (1 - DIS_HEALTHY)
    Cc ~ lnorm(w_rv)
  })
}
