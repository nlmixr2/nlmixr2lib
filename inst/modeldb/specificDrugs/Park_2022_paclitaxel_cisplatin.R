Park_2022_paclitaxel_cisplatin <- function() {
  description <- paste(
    "Semi-mechanistic Friberg-type kinetic-pharmacodynamic (K-PD) model of",
    "absolute neutrophil count (ANC) in adults with advanced non-small cell",
    "lung cancer (stage IIIB/IV) receiving first-line paclitaxel plus",
    "cisplatin combination chemotherapy with reactive G-CSF support",
    "(filgrastim or lenograstim) for grade 4 neutropenia (Park 2022,",
    "n = 173, 1,686 ANC observations across 828 cycles). Because drug",
    "concentrations were unavailable in routine electronic medical records,",
    "paclitaxel and cisplatin exposures are driven by parallel one-compartment",
    "K-PD virtual compartments (bolus input in total mg, elimination rates",
    "KDEp and KDEc) whose virtual infusion rates enter a shared-IR50 additive",
    "Minto response surface (U50 = 1, p = 1) inhibiting marrow proliferation.",
    "Neutrophil maturation follows a proliferating pool (prol), three transit",
    "compartments (transit1-transit3) and circulating neutrophils (circ) with",
    "feedback (Circ0/circ)^gamma and Kprol0 = Ktr0 = Kcirc = 4/MTT. Co-administered",
    "G-CSF enters via a constant binary indicator (CONMED_GCSF = 1 during the",
    "1.5-day effect window after G-CSF administration) that multiplies Ktr by",
    "(1 + theta_Ktr * GCSF) and Kprol by (1 + theta_Ktr * GCSF) *",
    "(1 + theta_Prol * GCSF). Female sex lowers IR50 by 33.4% and diabetes",
    "mellitus increases IR50 by 48.5%."
  )
  reference <- paste(
    "Park K, Kim Y, Son M, Chae D, Park K.",
    "A Pharmacometric Model to Predict Chemotherapy-Induced Myelosuppression",
    "and Associated Risk Factors in Non-Small Cell Lung Cancer.",
    "Pharmaceutics. 2022;14(5):914.",
    "doi:10.3390/pharmaceutics14050914 (PMID 35631500; PMCID PMC9145791).",
    "Structural equations in Methods Sections 2.2.1-2.2.4 (Equations 1-18);",
    "covariate equation in Results Section 3.4 (Equation 19); final parameter",
    "estimates in Table 2; demographics in Table 1.",
    sep = " "
  )
  vignette <- "Park_2022_paclitaxel_cisplatin"

  units <- list(
    time = "day",
    dosing = "mg",
    concentration = "10^9 cells/L (observed variable is ANC = circ; no plasma drug concentration is modelled)"
  )
  dosing <- c("depot_kpd_paclitaxel", "depot_kpd_cisplatin")

  compartmentData <- list(
    depot_kpd_paclitaxel = list(
      analyte = "paclitaxel",
      units = "mg",
      specimen = "not applicable",
      verified = TRUE
    ),
    depot_kpd_cisplatin = list(
      analyte = "cisplatin",
      units = "mg",
      specimen = "not applicable",
      verified = TRUE
    ),
    prol = list(
      analyte = "proliferating neutrophil progenitor cells",
      units = "10^9 cells/L",
      specimen = "not applicable",
      verified = TRUE
    ),
    transit1 = list(
      analyte = "maturing neutrophil precursors (stage 1)",
      units = "10^9 cells/L",
      specimen = "not applicable",
      verified = TRUE
    ),
    transit2 = list(
      analyte = "maturing neutrophil precursors (stage 2)",
      units = "10^9 cells/L",
      specimen = "not applicable",
      verified = TRUE
    ),
    transit3 = list(
      analyte = "maturing neutrophil precursors (stage 3)",
      units = "10^9 cells/L",
      specimen = "not applicable",
      verified = TRUE
    ),
    circ = list(
      analyte = "neutrophils",
      units = "10^9 cells/L",
      specimen = "whole blood",
      verified = TRUE
    )
  )

  covariateData <- list(
    SEXF = list(
      description = "Biological sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = paste(
        "Time-fixed per subject. Same orientation as source column SEX",
        "(1 = female, 0 = male; Equation 19 and Table 2 footnote). Enters IR50",
        "multiplicatively as (1 + cov_sexf_edk50 * SEXF), decreasing IR50 by",
        "33.4% in female patients (46/173 = 26.6% female in Table 1)."
      ),
      source_name = "SEX"
    ),
    DIS_DIAB = list(
      description = "Diabetes mellitus comorbidity indicator (1 = diabetes mellitus, 0 = no diabetes mellitus)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no diabetes mellitus)",
      notes = paste(
        "Time-fixed per subject. Same orientation as source column DM",
        "(1 = patients with diabetes mellitus, 0 = without diabetes mellitus;",
        "Equation 19 and Table 2 footnote). Enters IR50 multiplicatively as",
        "(1 + cov_dis_diab_edk50 * DIS_DIAB), increasing IR50 by 48.5% in",
        "patients with diabetes mellitus (32/173 = 18.5% in Table 1)."
      ),
      source_name = "DM"
    ),
    CONMED_GCSF = list(
      description = "Time-varying concomitant G-CSF treatment indicator (1 = active G-CSF effect window, 0 = otherwise)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no active G-CSF effect)",
      notes = paste(
        "Time-varying. Set to 1 for 1.5 days following each G-CSF",
        "administration (filgrastim or lenograstim, assumed equipotent per",
        "Methods Section 2.1; effect duration 1.5 days per Results Section 3.3",
        "citing Krzyzanski 2010), and 0 otherwise. Multiplies Ktr by",
        "(1 + cov_conmed_gcsf_ktr * CONMED_GCSF) (Equation 16) and Kprol by",
        "(1 + cov_conmed_gcsf_ktr * CONMED_GCSF) * (1 + cov_conmed_gcsf_kprol * CONMED_GCSF)",
        "(Equation 18). In the source cohort, 37/173 patients (21.4%)",
        "received 63 G-CSF treatments (Results Section 3.1, Table 1)."
      ),
      source_name = "GCSF"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 173L,
    n_studies = 1L,
    n_observations = 1686L,
    n_cycles = 828L,
    age_range = "38.0-82.0 years (mean 61.0 +/- 9.2)",
    age_median = "62.0 years",
    weight_range = "38.0-107.0 kg (mean 63.5 +/- 11.3)",
    weight_median = "63.1 kg",
    height_range = "140.0-186.0 cm (median 165.0)",
    bsa_range = "1.24-2.30 m^2 (mean 1.70 +/- 0.18; median 1.70)",
    sex_female_pct = 26.6,
    race_ethnicity = "Korean (single centre, Severance Hospital, Yonsei University, Seoul, Korea; race not separately tabulated)",
    disease_state = "Advanced non-small cell lung cancer (NSCLC), stage IIIB (24.9%) or IV (75.1%); histology adenocarcinoma (68.8%), squamous cell carcinoma (28.9%), unspecified (2.3%); ECOG 0 (86.1%) or 1 (13.9%); diabetes mellitus in 18.5% (32/173), hypertension in 49.1%, pulmonary tuberculosis history in 12.1%",
    dose_range = "Up to 6 cycles (28-day cycles) of paclitaxel 175 mg/m^2 IV over 3 h on day 1 and cisplatin 75 mg/m^2 IV over 3 h on day 2 (25% dose reduction after grade 4 neutropenia); reactive G-CSF (filgrastim or lenograstim) in 37 patients (63 administrations)",
    regions = "South Korea",
    baseline_anc = "Mean 5.521 +/- 2.328 x 10^9 cells/L; median 5.183 (range 0.901-17.080) x 10^9 cells/L (Table 1 reports 5521 x 10^6 cells/L)",
    notes = paste(
      "Retrospective EMR cohort collected between January 2009 and December",
      "2013 (Methods Section 2.1, Table 1). Approximately two ANC samples",
      "were collected per cycle (pre- and post-treatment) plus additional",
      "samples during G-CSF therapy. Screened covariates not retained by SCM",
      "(forward p <= 0.01, backward p <= 0.001): BSA, ALT, CLcr, age, HTN,",
      "TB, smoking history and ECOG performance status (Methods Section 2.3)."
    )
  )

  ini({
    # Structural myelosuppression parameters (Table 2, Final model; Equations 1-7)
    lrbase <- log(5.34)
    label("Baseline circulating absolute neutrophil count Circ0 (10^9 cells/L)") # Table 2: Circ0 = 5.34 x 10^9 cells/L (RSE 2.8%; bootstrap median 5.34, 95% CI 5.10-5.60)

    lmtt <- log(4.64)
    label("Baseline mean transit time MTT = 4 / Ktr0 (day)") # Table 2: MTT = 4.64 D (RSE 3.3%; bootstrap median 4.69, 95% CI 4.44-5.08)

    lpow_feedback <- log(0.188)
    label("Feedback exponent gamma on (Circ0 / Circ) (unitless)") # Table 2: gamma = 0.188 (RSE 6.4%; bootstrap median 0.193, 95% CI 0.173-0.214)

    # K-PD drug-effect parameters (Table 2, Final model; Equations 8-9, 11, 19)
    # IR50 is shared between paclitaxel and cisplatin (Results Section 3.2:
    # IR50,p = IR50,c), with additive hyperbolic response surface U50 = 1 and p = 1.
    ledk50 <- log(88.9)
    label("Shared paclitaxel/cisplatin K-PD virtual infusion rate for half-maximal inhibition IR50, reference male non-DM (mg/day)") # Table 2: IR50 theta_TV = 88.9 mg/D (RSE 7.8%; bootstrap median 86.6, 95% CI 74.0-104.3)

    lkel_paclitaxel <- log(0.0326)
    label("Paclitaxel K-PD virtual-compartment elimination rate constant KDEp (1/day)") # Table 2: KDEp = 0.0326 /D (RSE 13.2%; bootstrap median 0.0343, 95% CI 0.0240-0.0497)

    lkel_cisplatin <- log(0.188)
    label("Cisplatin K-PD virtual-compartment elimination rate constant KDEc (1/day)") # Table 2: KDEc = 0.188 /D (RSE 24.5%; bootstrap median 0.176, 95% CI 0.122-0.353)

    # Covariate effects on IR50 (Table 2, Final model; Equation 19)
    cov_sexf_edk50 <- -0.334
    label("Fractional change in IR50 for female sex vs male (unitless)") # Table 2: IR50 theta_sex = -0.334 (RSE 16.4%; bootstrap median -0.323, 95% CI -0.433 to -0.222)

    cov_dis_diab_edk50 <- 0.485
    label("Fractional change in IR50 for diabetes mellitus vs non-DM (unitless)") # Table 2: IR50 theta_DM = 0.485 (RSE 31.5%; bootstrap median 0.483, 95% CI 0.222-0.770)

    # G-CSF constant-model stimulation effects (Table 2; Equations 16 and 18)
    cov_conmed_gcsf_ktr <- 3.50
    label("Relative G-CSF stimulation factor on maturation transit rate theta_Ktr (unitless)") # Table 2: theta_Ktr = 3.50 (RSE 8.7%; bootstrap median 3.48, 95% CI 2.26-4.69)

    cov_conmed_gcsf_kprol <- 0.217
    label("Additional relative G-CSF stimulation factor solely on proliferation rate theta_Prol (unitless)") # Table 2: theta_Prol = 0.217 (RSE 8.5%; bootstrap median 0.226, 95% CI 0.163-0.291)

    # Inter-individual variability (Table 2, exponential model; Section 2.4).
    # Table 2 reports CV%; converted to log-normal variance omega^2 = log(CV^2 + 1).
    # Diagonal OMEGA; no IIV estimated on gamma, theta_Ktr or theta_Prol.
    etalrbase ~ log(0.230^2 + 1)          # Table 2: IIV of Circ0 = 23.0% CV (RSE 11.4%; bootstrap median 23.1%)
    etalmtt ~ log(0.162^2 + 1)            # Table 2: IIV of MTT = 16.2% CV (RSE 16.3%; bootstrap median 15.7%)
    etaledk50 ~ log(0.233^2 + 1)          # Table 2: IIV of IR50 = 23.3% CV (RSE 24.5%; bootstrap median 24.0%)
    etalkel_paclitaxel ~ log(0.956^2 + 1) # Table 2: IIV of KDEp = 95.6% CV (RSE 13.8%; bootstrap median 88.7%)
    etalkel_cisplatin ~ log(0.920^2 + 1)  # Table 2: IIV of KDEc = 92.0% CV (RSE 24.1%; bootstrap median 93.1%)

    # Residual unexplained variability (Table 2, combined error model; Section 2.4)
    propSd <- 0.300
    label("Proportional residual error SD on ANC (fraction)") # Table 2: sigma_prop = 30.0% CV (RSE 3.9%; bootstrap median 29.3%, 95% CI 26.2-32.8%)

    addSd <- 0.527
    label("Additive residual error SD on ANC (10^9 cells/L)") # Table 2: sigma_additive = 0.527 x 10^9 cells/L (RSE 8.5%; bootstrap median 0.535, 95% CI 0.384-0.663)
  })

  model({
    # 1. Individual structural and K-PD parameters (Equations 1-9, 19)
    rbase <- exp(lrbase + etalrbase)
    mtt <- exp(lmtt + etalmtt)
    pow_feedback <- exp(lpow_feedback)
    edk50 <- exp(ledk50 + etaledk50) *
      (1 + cov_sexf_edk50 * SEXF) *
      (1 + cov_dis_diab_edk50 * DIS_DIAB)
    kel_paclitaxel <- exp(lkel_paclitaxel + etalkel_paclitaxel)
    kel_cisplatin <- exp(lkel_cisplatin + etalkel_cisplatin)

    # 2. Baseline maturation rate and G-CSF constant-model multipliers (Equations 6, 7, 16, 18)
    # Three transit compartments (n = 3) -> Ktr0 = (n + 1) / MTT = 4 / MTT;
    # steady-state assumptions: Kprol0 = Ktr0 and Kcirc = Ktr0 (Section 2.2.1).
    ktr0 <- 4 / mtt
    eg_ktr <- 1 + cov_conmed_gcsf_ktr * CONMED_GCSF
    eg_kprol <- (1 + cov_conmed_gcsf_ktr * CONMED_GCSF) *
      (1 + cov_conmed_gcsf_kprol * CONMED_GCSF)
    ktr <- ktr0 * eg_ktr
    kprol <- ktr0 * eg_kprol
    kcirc <- ktr0

    # 3. K-PD virtual compartments and combination drug effect (Equations 8, 9, 11)
    # Shared IR50 (IR50,p = IR50,c = edk50) with additive hyperbolic surface
    # (U50 = 1, p = 1; Section 3.2 and Table 2).
    d/dt(depot_kpd_paclitaxel) <- -kel_paclitaxel * depot_kpd_paclitaxel
    d/dt(depot_kpd_cisplatin) <- -kel_cisplatin * depot_kpd_cisplatin
    vir_paclitaxel <- kel_paclitaxel * depot_kpd_paclitaxel
    vir_cisplatin <- kel_cisplatin * depot_kpd_cisplatin
    u_drug <- (vir_paclitaxel + vir_cisplatin) / edk50
    edrug <- 1 - u_drug / (1 + u_drug)

    # 4. Semi-mechanistic Friberg myelosuppression ODEs (Equations 1-5)
    d/dt(prol) <- kprol * prol * edrug * (rbase / circ)^pow_feedback - ktr * prol
    d/dt(transit1) <- ktr * (prol - transit1)
    d/dt(transit2) <- ktr * (transit1 - transit2)
    d/dt(transit3) <- ktr * (transit2 - transit3)
    d/dt(circ) <- ktr * transit3 - kcirc * circ

    # 5. Steady-state initial conditions (Section 2.2.1)
    prol(0) <- rbase
    transit1(0) <- rbase
    transit2(0) <- rbase
    transit3(0) <- rbase
    circ(0) <- rbase

    # 6. Observation and combined residual error model (Section 2.4, Table 2)
    ANC <- circ
    ANC ~ add(addSd) + prop(propSd)
  })
}
