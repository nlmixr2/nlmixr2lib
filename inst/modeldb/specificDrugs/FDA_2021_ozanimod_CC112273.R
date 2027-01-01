FDA_2021_ozanimod_CC112273 <- function() {
  description <- paste(
    "Two-compartment population PK model for CC112273, the major active",
    "metabolite of ozanimod (~73% of circulating active drug exposure), with",
    "first-order formation (KA), lag time (TLAG), and IIV on relative",
    "bioavailability (F1 = 1) in healthy volunteers, patients with relapsing",
    "multiple sclerosis (RMS), and patients with moderately to severely active",
    "ulcerative colitis (UC). Sponsor-fitted model (Clinical PK Report",
    "CLG-Certara-UC-358-1) from FDA Multi-disciplinary Review NDA 209899/S-001",
    "(May 27, 2021). Modeled directly from oral ozanimod dose in molar units",
    "(0.92 mg ozanimod free base = 2274.6 nmol, MW 404.46 g/mol) to yield",
    "CC112273 concentrations in nmol/L (multiply by 0.35939 for ng/mL using",
    "CC112273 MW 359.39 g/mol). CL/F depends on body weight, age, total",
    "bilirubin, sex, race, disease type, smoking status, and hepatic",
    "impairment; Vc/F depends on body weight, sex, and hepatic impairment;",
    "Ka depends on body weight, sex, hepatic impairment, and disease type.",
    "Companion parent-drug model: FDA_2021_ozanimod."
  )

  reference <- paste(
    "U.S. Food and Drug Administration (FDA), Center for Drug Evaluation and",
    "Research. Multi-disciplinary Review and Evaluation, NDA 209899 / S-001",
    "(Zeposia, ozanimod capsules; Celgene / Bristol Myers Squibb; ulcerative",
    "colitis efficacy supplement), approved May 27, 2021 (Reference ID",
    "4802024). Section 15.3.2, Figure 10 (doc p. 140) and Table 64 'Parameter",
    "Estimates for the Final PopPK Model for CC112273' (doc pp. 142-143;",
    "sponsor Clinical PK Report CLG-Certara-UC-358-1, Table 18). URL:",
    "https://www.accessdata.fda.gov/drugsatfda_docs/nda/2023/209899Orig1s001.pdf.",
    "Reference covariate medians (WT 70 kg, AGE 36 years, TBILI 7 umol/L;",
    "reference white male non-smoker UC patient with normal hepatic function)",
    "and covariate functional forms verified against the companion European",
    "Medicines Agency (EMA) Type II Variation Assessment Report for the same",
    "sponsor report CLG-Certara-UC-358-1 (EMA/619305/2021,",
    "EMEA/H/C/004835/II/0002/G, pp. 47-55, Tables 18-19; URL:",
    "https://www.ema.europa.eu/en/documents/variation-report/zeposia-h-c-4835-ii-0002-g-epar-assessment-report-variation_en.pdf).",
    "Log-scale SD residual error convention verified against FDA NDA 209899",
    "(original application) Office of Clinical Pharmacology Review, signed",
    "December 9, 2019 (Reference ID 4529672, Section 4.2, Table 1, p. 45; URL:",
    "https://www.accessdata.fda.gov/drugsatfda_docs/nda/2020/209899Orig1s000ClinPharmR.pdf)."
  )

  vignette <- "FDA_2021_ozanimod"

  paper_specific_residual_sds <- c("expSd_Cc_hv", "expSd_Cc_patient")

  # Oral ozanimod dose in nmol (0.92 mg free base / 404.46 g/mol = 2274.6 nmol;
  # 1.0 mg ozanimod HCl / 440.92 g/mol = 2268.0 nmol); volumes in L yield
  # CC112273 concentration directly in nmol/L (matching EMA/619305/2021 Table 19;
  # multiply by 0.35939 for ng/mL per FDA S-001 Table 6 footnote).
  units <- list(time = "h", dosing = "nmol", concentration = "nmol/L")

  compartmentData <- list(
    depot = list(analyte = "ozanimod", units = "nmol", specimen = "administration site", verified = TRUE),
    central = list(analyte = "CC112273", units = "nmol", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "CC112273", units = "nmol", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Baseline body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power scaling (WT / 70)^theta on CL/F, VC/F, and KA. Reference 70 kg",
        "matches FDA S-001 Table 62 (doc p. 139) and EMA/619305/2021 pp. 54-55."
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
        "FDA S-001 Table 62 (doc p. 139) and EMA/619305/2021 pp. 54-55."
      ),
      source_name = "Age"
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
      notes = "Exponential covariate effects on CL/F, VC/F, and KA.",
      source_name = "Sex (female)"
    ),
    RACE_WHITE = list(
      description = "White race indicator (1 = White, 0 = non-White)",
      units = "(binary)",
      type = "binary",
      reference_category = "1 (White; typical-value reference in Table 64)",
      notes = paste(
        "FDA S-001 Table 64 estimates 'Race on CL/F (non-white)' = -0.336 with",
        "White as the reference category (91.7% White in Table 61). Canonical",
        "RACE_WHITE encodes 1 = White / 0 = non-White, so the model applies the",
        "effect to (1 - RACE_WHITE): exp(cov_nonwhite_cl * (1 - RACE_WHITE))."
      ),
      source_name = "Race (non-white; inverted via 1 - RACE_WHITE)"
    ),
    DIS_HEALTHY = list(
      description = "Healthy volunteer disease-status indicator (1 = healthy volunteer, 0 = patient with UC or RMS)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (patient; UC is the model reference when DIS_HEALTHY = 0 and DIS_RMS = 0)",
      notes = paste(
        "Paired with DIS_RMS against the UC reference population (both 0 = UC).",
        "Enters exponentially on CL/F and KA, and switches the log-scale",
        "residual error SD between healthy subjects (expSd_Cc_hv) and RMS/UC",
        "patients (expSd_Cc_patient)."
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
        "Enters exponentially on CL/F and KA."
      ),
      source_name = "Disease type (RMS)"
    ),
    SMOKE = list(
      description = "Baseline smoking status indicator (1 = current smoker, 0 = non-smoker)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (non-smoker)",
      notes = paste(
        "Most influential covariate on CC112273 CL/F: exp(0.735) = 2.085 (+108%",
        "higher CL/F, ~52% lower steady-state AUC in smokers vs non-smokers;",
        "EMA/619305/2021 p. 54)."
      ),
      source_name = "Smoking status (smoker)"
    ),
    HEPIMP = list(
      description = "Baseline hepatic impairment indicator per NCI-ODWG (1 = mild or moderate hepatic impairment, 0 = normal hepatic function)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (normal hepatic function)",
      notes = paste(
        "NCI-ODWG classification using total bilirubin and AST or ALT (FDA S-001",
        "Table 61 footnote, doc p. 138; 8.8% mild, 0.4% moderate, 0% severe).",
        "Enters exponentially on CL/F, VC/F, and KA."
      ),
      source_name = "Hepatic impairment"
    )
  )

  covariatesDataExcluded <- list(
    CRCL = list(
      description = "Baseline MDRD estimated glomerular filtration rate",
      units = "mL/min/1.73 m^2",
      type = "continuous",
      notes = "eGFR and renal function categories were screened on CL/F in FDA S-001 Table 63 (doc p. 141); not retained in final CC112273 model."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 2890L,
    n_studies = 10L,
    n_observations = 18901L,
    age_range = "18.0-74.0 years (FDA S-001 Table 62, doc p. 139)",
    age_median = "36.0 years (overall); 40.0 years (UC studies RPC01-202 and RPC01-3101)",
    weight_range = "37.8-173 kg (FDA S-001 Table 62, doc p. 139)",
    weight_median = "70.0 kg (overall); 70.0 kg (RPC01-202) and 73.0 kg (RPC01-3101)",
    sex_female_pct = 56.5,
    race_ethnicity = c(White = 91.7, Black = 4.1, Asian = 3.2, Other = 1.0),
    disease_state = "Healthy volunteers (N = 259, 9.0%), relapsing multiple sclerosis (N = 1,746, 60.4%), and moderately to severely active ulcerative colitis (N = 885, 30.6%)",
    dose_range = "Ozanimod 0.23 mg, 0.46 mg, and 0.92 mg oral capsules (equivalent to 0.25, 0.5, and 1.0 mg ozanimod HCl), single and once-daily dosing with 7-day dose escalation",
    renal_function = "Normal 69.9% (N = 2,021), mild impairment 29.1% (N = 840), moderate impairment 1.0% (N = 29) (FDA S-001 Table 61)",
    hepatic_function = "Normal 90.7% (N = 2,622), mild impairment 8.8% (N = 255), moderate impairment 0.4% (N = 13) per NCI-ODWG (FDA S-001 Table 61)",
    smoking_status = "15.9% smokers (N = 459), 84.1% non-smokers (N = 2,431) overall; 4.2%-5.3% smokers in UC studies (FDA S-001 Table 61)",
    notes = paste(
      "Ten clinical studies pooled (Phase 1 healthy: RPC01-1910, RPC01-1911,",
      "RPC01-1912, RPC01-1913, RPC01-1914; RMS: RPC01-1001, RPC01-201B,",
      "RPC01-301; UC: RPC01-202, RPC01-3101). FDA S-001 Tables 61-62 summarize",
      "N = 2,890 subjects overall; FDA S-001 p. 139 reports 2,561 CC112273",
      "concentrations from 885 UC patients; EMA/619305/2021 p. 47 reports",
      "18,901 total CC112273 concentrations within the 961-day long-term",
      "stability window. Sponsor-fitted model (Clinical PK Report",
      "CLG-Certara-UC-358-1)."
    )
  )

  ini({
    # ---- Structural PK parameters (reference: 70 kg, 36 yr, TBILI 7, white male non-smoker UC, normal hepatic) ----
    lka     <- log(0.0593);    label("First-order formation rate constant from ozanimod to CC112273 (1/h)") # FDA S-001 Table 64 (p. 142) 'KA [h^-1]' = 0.0593 (RSE 0.0547%)
    lcl     <- log(13.9);      label("Apparent clearance of CC112273 (L/h)")                                # FDA S-001 Table 64 (p. 142) 'CL/F [L/h]' = 13.9 (RSE 3.23%)
    lq      <- log(66.0);      label("Apparent intercompartmental clearance of CC112273 (L/h)")             # FDA S-001 Table 64 (p. 142) 'Q/F [L/h]' = 66.0 (RSE 2.10%)
    lvc     <- log(870);       label("Apparent central volume of distribution of CC112273 (L)")             # FDA S-001 Table 64 (p. 142) 'VC/F [L]' = 870 (RSE 6.39%)
    lvp     <- log(3909);      label("Apparent peripheral volume of distribution of CC112273 (L)")          # FDA S-001 Table 64 (p. 142) 'VP/F [L]' = 3909 (RSE 1.53%)
    ltlag   <- log(0.917);     label("Lag time for CC112273 formation (h)")                                 # FDA S-001 Table 64 (p. 142) 'TLAG [h]' = 0.917 (RSE 0.773%)
    lfdepot <- fixed(log(1.00)); label("Relative bioavailability of CC112273 formation (fraction)")         # FDA S-001 Table 64 (p. 142) 'F1' = 1.00 Fixed

    # ---- Covariate effects on CL/F ----
    cov_wt_cl          <- -0.429;  label("Power exponent of body weight on CL/F (unitless)")                   # FDA S-001 Table 64 (p. 142) 'Body weight on CL/F' = -0.429 (RSE 18.2%)
    cov_age_cl         <- -0.238;  label("Power exponent of age on CL/F (unitless)")                           # FDA S-001 Table 64 (p. 142) 'Age on CL/F' = -0.238 (RSE 22.2%)
    cov_tbili_cl       <- -0.0560; label("Power exponent of total bilirubin on CL/F (unitless)")               # FDA S-001 Table 64 (p. 142) 'Bilirubin on CL/F' = -0.0560 (RSE 53.7%)
    cov_sexf_cl        <- -0.396;  label("Log-scale effect of female sex on CL/F (unitless)")                  # FDA S-001 Table 64 (p. 142) 'Sex on CL/F (female)' = -0.396 (RSE 8.94%)
    cov_nonwhite_cl    <- -0.336;  label("Log-scale effect of non-White race on CL/F (unitless)")              # FDA S-001 Table 64 (p. 142) 'Race on CL/F (non-white)' = -0.336 (RSE 17.2%)
    cov_dis_healthy_cl <-  0.119;  label("Log-scale effect of healthy status on CL/F vs UC (unitless)")        # FDA S-001 Table 64 (p. 142) 'Disease type on CL/F (healthy)' = 0.119 (RSE 47.2%)
    cov_dis_rms_cl     <-  0.155;  label("Log-scale effect of RMS status on CL/F vs UC (unitless)")            # FDA S-001 Table 64 (p. 142) 'Disease type on CL/F (RMS)' = 0.155 (RSE 22.8%)
    cov_smoke_cl       <-  0.735;  label("Log-scale effect of current smoking on CL/F (unitless)")             # FDA S-001 Table 64 (p. 142) 'Smoking status on CL/F (smoker)' = 0.735 (RSE 5.50%)
    cov_hepimp_cl      <- -0.0945; label("Log-scale effect of hepatic impairment on CL/F (unitless)")          # FDA S-001 Table 64 (p. 142) 'Hepatic impairment on CL/F' = -0.0945 (RSE 55.0%)

    # ---- Covariate effects on VC/F ----
    cov_wt_vc     <- 2.73;  label("Power exponent of body weight on VC/F (unitless)")                          # FDA S-001 Table 64 (p. 142) 'Body weight on VC/F' = 2.73 (RSE 4.78%)
    cov_sexf_vc   <- 0.507; label("Log-scale effect of female sex on VC/F (unitless)")                         # FDA S-001 Table 64 (p. 142) 'Sex on VC/F (female)' = 0.507 (RSE 8.34%)
    cov_hepimp_vc <- 0.136; label("Log-scale effect of hepatic impairment on VC/F (unitless)")                 # FDA S-001 Table 64 (p. 142) 'Hepatic impairment on VC/F' = 0.136 (RSE 78.6%)

    # ---- Covariate effects on KA ----
    cov_wt_ka          <-  2.38;   label("Power exponent of body weight on KA (unitless)")                     # FDA S-001 Table 64 (p. 142) 'Body weight on KA' = 2.38 (RSE 5.28%)
    cov_sexf_ka        <-  0.807;  label("Log-scale effect of female sex on KA (unitless)")                    # FDA S-001 Table 64 (p. 142) 'Sex on KA (female)' = 0.807 (RSE 1.82%)
    cov_hepimp_ka      <-  0.125;  label("Log-scale effect of hepatic impairment on KA (unitless)")            # FDA S-001 Table 64 (p. 142) 'Hepatic impairment on KA' = 0.125 (RSE 95.0%)
    cov_dis_healthy_ka <- -0.228;  label("Log-scale effect of healthy status on KA vs UC (unitless)")          # FDA S-001 Table 64 (p. 142) 'Disease type on KA (healthy)' = -0.228 (RSE 5.03%)
    cov_dis_rms_ka     <- -0.0147; label("Log-scale effect of RMS status on KA vs UC (unitless)")              # FDA S-001 Table 64 (p. 142) 'Disease type on KA (RMS)' = -0.0147 (RSE 31.4%)

    # ---- Inter-individual variability (diagonal variances) ----
    etalka     ~ 0.0875 # FDA S-001 Table 64 (p. 142) 'Variance for KA' = 0.0875 (RSE 8.50%)
    etalcl     ~ 0.469  # FDA S-001 Table 64 (p. 142) 'Variance for CL/F' = 0.469 (RSE 3.10%)
    etalvc     ~ 0.0443 # FDA S-001 Table 64 (p. 142) 'Variance for VC/F' = 0.0443 (RSE 17.1%)
    etalfdepot ~ 0.0508 # FDA S-001 Table 64 (p. 142) 'Variance for F1' = 0.0508 (RSE 6.68%)

    # ---- Stratified log-scale additive residual error (SD on natural-log scale) ----
    expSd_Cc_patient <- 0.264; label("Log-scale residual SD for RMS or UC patients (unitless)") # FDA S-001 Table 64 (p. 143) 'Additive error for subjects with RMS or UC' = 0.264 (RSE 1.04%)
    expSd_Cc_hv      <- 0.136; label("Log-scale residual SD for healthy volunteers (unitless)") # FDA S-001 Table 64 (p. 143) 'Additive error for healthy' = 0.136 (RSE 0.777%)
  })

  model({
    # 1. Individual PK parameters
    cl <- exp(
      lcl + etalcl +
        cov_sexf_cl * SEXF +
        cov_nonwhite_cl * (1 - RACE_WHITE) +
        cov_dis_healthy_cl * DIS_HEALTHY +
        cov_dis_rms_cl * DIS_RMS +
        cov_smoke_cl * SMOKE +
        cov_hepimp_cl * HEPIMP
    ) *
      (WT / 70)^cov_wt_cl *
      (AGE / 36)^cov_age_cl *
      (TBILI / 7)^cov_tbili_cl

    vc <- exp(lvc + etalvc + cov_sexf_vc * SEXF + cov_hepimp_vc * HEPIMP) *
      (WT / 70)^cov_wt_vc

    vp <- exp(lvp)
    q  <- exp(lq)

    ka <- exp(
      lka + etalka +
        cov_sexf_ka * SEXF +
        cov_hepimp_ka * HEPIMP +
        cov_dis_healthy_ka * DIS_HEALTHY +
        cov_dis_rms_ka * DIS_RMS
    ) *
      (WT / 70)^cov_wt_ka

    tlag   <- exp(ltlag)
    fdepot <- exp(lfdepot + etalfdepot)

    # 2. Micro-constants
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # 3. Two-compartment ODE with first-order formation and lag time
    d/dt(depot)       <- -ka * depot
    d/dt(central)     <-  ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <-                               k12 * central - k21 * peripheral1

    # 4. Bioavailability and formation lag time
    f(depot)    <- fdepot
    alag(depot) <- tlag

    # 5. Observation (nmol/L) and stratified log-normal residual error
    Cc   <- central / vc
    w_rv <- expSd_Cc_hv * DIS_HEALTHY + expSd_Cc_patient * (1 - DIS_HEALTHY)
    Cc ~ lnorm(w_rv)
  })
}
