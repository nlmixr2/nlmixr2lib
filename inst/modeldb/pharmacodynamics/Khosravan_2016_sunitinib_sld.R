Khosravan_2016_sunitinib_sld <- function() {
  description <- "Indirect-response PK-PD model for target tumor sum of longest diameters (SLD) in adults with advanced renal cell carcinoma (RCC) or gastrointestinal stromal tumor (GIST) receiving oral sunitinib: an Emax effect (Emax fixed to 1) of plasma sunitinib concentration inhibits the zero-order growth input kin, and a tolerance function exp(-ktol x t) erodes the first-order loss rate kout; baseline depends on ECOG PS >= 1, Asian race and continuous daily dosing, kout depends on continuous daily dosing, and EC50 depends on continuous daily dosing and GIST tumor type (Khosravan 2016). The upstream sunitinib PK layer is the Khosravan 2016 two-compartment model held fixed at its final estimates (sequential PK-PD)."
  reference <- paste(
    "Khosravan R, Motzer RJ, Fumagalli E, Rini BI.",
    "Population Pharmacokinetic/Pharmacodynamic Modeling of Sunitinib by Dosing",
    "Schedule in Patients with Advanced Renal Cell Carcinoma or Gastrointestinal",
    "Stromal Tumor.",
    "Clin Pharmacokinet. 2016;55(10):1251-1269.",
    "doi:10.1007/s40262-016-0404-5.",
    sep = " "
  )
  vignette <- "Khosravan_2016_sunitinib"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  covariateData <- list(
    AGE = list(
      description = "Age at baseline",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters the upstream sunitinib PK layer: CL/F x (1 - 0.00702 x (AGE - 58)) (Eq. 1).",
      source_name = "AGE"
    ),
    RACE_ASIAN = list(
      description = "Asian race indicator (1 = Asian, 0 = non-Asian)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (non-Asian)",
      notes = "Paper indicator RAC. Enters the upstream sunitinib PK layer: CL/F x (1 - 0.152 x RAC) (Eq. 1), and SLD baseline: BASE x (1 - 0.348 x RAC) (Eq. 5).",
      source_name = "RAC"
    ),
    SEXF = list(
      description = "Female sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Paper indicator SEX. Enters the upstream sunitinib PK layer: CL/F x (1 - 0.193 x SEX) (Eq. 1) and Vc/F x (1 - 0.213 x SEX) (Eq. 2).",
      source_name = "SEX"
    ),
    TUMTP_GIST = list(
      description = "Gastrointestinal stromal tumor (GIST) indicator (1 = GIST, 0 = RCC)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (RCC)",
      notes = "Paper indicator TUMR. Enters the upstream sunitinib PK layer (Eqs. 1-2) and SLD EC50: EC50 x (1 + 4.82 x TUMR) (Eq. 7).",
      source_name = "TUMR"
    ),
    WT = list(
      description = "Baseline body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Paper covariate BWT. Enters the upstream sunitinib PK layer: Vc/F x (BWT / 77.4)^0.281 (Eq. 2).",
      source_name = "BWT"
    ),
    ECOG_GE1 = list(
      description = "Baseline ECOG performance status >= 1 indicator (1 = ECOG PS >= 1, 0 = ECOG PS 0)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (ECOG PS 0)",
      notes = "Paper indicator BEC (1 = ECOG PS >= 1, 0 = ECOG PS 0; ESM 1 Section 1.1). SLD baseline: BASE x (1 + 0.574 x BEC) (Eq. 5).",
      source_name = "BEC"
    ),
    REGI_CDD = list(
      description = "Continuous-daily-dosing schedule indicator (1 = continuous daily dosing, 0 = intermittent schedule 4/2, 2/1 or 2/2)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (intermittent schedule)",
      notes = "Paper indicator SCH (1 = CDD, 0 = intermittent schedules; ESM 1 Section 1.1). Enters SLD baseline (1 - 0.430 x SCH) (Eq. 5), Kout (1 + 1.01 x SCH) (Eq. 6), and EC50 (1 + 2.43 x SCH) (Eq. 7).",
      source_name = "SCH"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "sunitinib", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "sunitinib", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "sunitinib", units = "mg", specimen = "plasma", verified = TRUE),
    sld = list(
      analyte = "sum of longest diameters of target lesions",
      units = "cm",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 647L,
    n_studies = 10L,
    age_range = "23-84 years (mean 57.6, SD 11.2, median 58)",
    weight_range = "39.1-154 kg (mean 77.4, SD 19.3, median 77.2; n = 641)",
    bsa_range = "1.24-2.6 m^2 (mean 1.87, SD 0.255, median 1.87; n = 629)",
    sex_female_pct = 34.2,
    race_ethnicity = c(White = 73.0, Black = 3.2, Asian = 15.9, Hispanic = 4.5, Unknown = 3.4),
    disease_state = "Adults with advanced renal cell carcinoma (RCC; 395 patients, 61.1%; 6 studies) or imatinib-resistant/intolerant gastrointestinal stromal tumor (GIST; 252 patients, 38.9%; 4 studies).",
    dose_range = "Sunitinib 25-75 mg orally once daily across Schedules 4/2 (63.4%), CDD (32.8%), 2/2 (3.1%), and 2/1 (0.8%).",
    regions = "Multinational (pooled Pfizer phase I-III clinical studies).",
    ecog_ps = "0: 45.9% (297), 1: 33.4% (216), 2: 20.4% (132), unknown: 0.3% (2)",
    notes = "Baseline demographics from Khosravan 2016 Table 1 (working PK dataset, N = 647). The sequential SLD PK/PD analysis used the subset of PK patients with target tumor RECIST measurements (exact subset n not reported)."
  )

  ini({
    # ---- Upstream sunitinib PK (Khosravan 2016 Table 2 and Eqs. 1-2) ----
    # Held constant from the final sunitinib PK model (sequential PK/PD; ESM 1 Section 1.2)
    lka <- fixed(log(0.126)); label("Sunitinib absorption rate constant ka, upstream PK (1/h)") # Table 2 sunitinib 'Ka, h-1' = 0.126 (0.106-0.146)
    ltlag <- fixed(log(0.527)); label("Sunitinib absorption lag time tlag, upstream PK (h)") # Table 2 sunitinib 'tlag, h' = 0.527 (0.508-0.546)
    lcl <- fixed(log(34.1)); label("Sunitinib apparent clearance CL/F, upstream PK (L/h)") # Table 2 sunitinib 'CL/F, L/h' = 34.1 (32.7-35.5); Eq. 1
    lvc <- fixed(log(2700)); label("Sunitinib apparent central volume Vc/F, upstream PK (L)") # Table 2 sunitinib 'Vc/F, L' = 2700 (2543-2857); Eq. 2
    lvp <- fixed(log(774)); label("Sunitinib apparent peripheral volume Vp/F, upstream PK (L)") # Table 2 sunitinib 'Vp/F, L' = 774 (713-835)
    lq <- fixed(log(0.688)); label("Sunitinib apparent intercompartmental clearance Q/F, upstream PK (L/h)") # Table 2 sunitinib 'Q/F, L/h' = 0.688 (0.651-0.725)
    cov_age_cl <- fixed(-0.00702); label("Linear coefficient of (AGE - 58) on sunitinib CL/F, upstream PK (1/year)") # Table 2 'AGE on CL/F' = -0.00702; Eq. 1
    cov_race_asian_cl <- fixed(-0.152); label("Fractional change in sunitinib CL/F for Asian race, upstream PK (unitless)") # Table 2 'RAC on CL/F' = -0.152; Eq. 1
    cov_sexf_cl <- fixed(-0.193); label("Fractional change in sunitinib CL/F for females, upstream PK (unitless)") # Table 2 'SEX on CL/F' = -0.193; Eq. 1
    cov_tumtp_gist_cl <- fixed(0.293); label("Fractional change in sunitinib CL/F for GIST vs RCC, upstream PK (unitless)") # Table 2 'TUMR on CL/F' = 0.293; Eq. 1
    cov_wt_vc <- fixed(0.281); label("Power exponent of WT/77.4 on sunitinib Vc/F, upstream PK (unitless)") # Table 2 'BWT on Vc/F' = 0.281; Eq. 2
    cov_sexf_vc <- fixed(-0.213); label("Fractional change in sunitinib Vc/F for females, upstream PK (unitless)") # Table 2 'SEX on Vc/F' = -0.213; Eq. 2
    cov_tumtp_gist_vc <- fixed(0.420); label("Fractional change in sunitinib Vc/F for GIST vs RCC, upstream PK (unitless)") # Table 2 'TUMR on Vc/F' = 0.420; Eq. 2

    # Upstream PK IIV: Table 2 %CV converted via omega^2 = log(1 + CV^2)
    etalcl ~ fixed(0.058756) # Table 2 sunitinib interpatient variability 'CL/F' = 24.6%
    etalvc ~ fixed(0.051548) # Table 2 sunitinib interpatient variability 'Vc/F' = 23.0%
    etalka ~ fixed(1.3232) # Table 2 sunitinib interpatient variability 'Ka' = 166%

    # ---- PD parameters (Khosravan 2016 Table 3, 'Tumor sum of longest diameters'; Eqs. 5-7) ----
    lrbase <- log(14.3); label("Baseline target tumor SLD BASE (cm)") # Table 3 SLD 'BASE, cm' = 14.3 (12.9-15.7); Eq. 5
    lkout <- log(0.000267); label("First-order SLD loss rate constant Kout at time zero (1/h)") # Table 3 SLD 'Kout, h-1' = 0.000267 (0.000224-0.00031); Eq. 6
    lemax <- fixed(log(1)); label("Maximum fractional inhibition of SLD input kin Emax (unitless)") # Table 3 SLD 'Emax' = 1 (FIXED)
    lec50 <- log(30.5); label("Sunitinib concentration at half-maximal inhibition EC50 (ng/mL)") # Table 3 SLD 'EC50, ng/mL' = 30.5 (19.3-41.7); Eq. 7
    lktol <- log(0.0000141); label("Tolerance rate constant Ktol on Kout (1/h)") # Table 3 SLD 'Ktol, h-1' = 0.0000141 (0.00000881-0.0000194)

    cov_ecog_ge1_rbase <- 0.574; label("Fractional change in baseline SLD for ECOG PS >= 1 (unitless)") # Table 3 SLD 'BEC on BASE' = 0.574 (0.321-0.827); Eq. 5
    cov_race_asian_rbase <- -0.348; label("Fractional change in baseline SLD for Asian race (unitless)") # Table 3 SLD 'RAC on BASE' = -0.348 (-0.496 to -0.200); Eq. 5
    cov_regi_cdd_rbase <- -0.430; label("Fractional change in baseline SLD for CDD schedule (unitless)") # Table 3 SLD 'SCH on BASE' = -0.430 (-0.531 to -0.329); Eq. 5
    cov_regi_cdd_kout <- 1.01; label("Fractional change in SLD Kout for CDD schedule (unitless)") # Table 3 SLD 'SCH on Kout' = 1.01 (0.557-1.46); Eq. 6
    cov_regi_cdd_ec50 <- 2.43; label("Fractional change in SLD EC50 for CDD schedule (unitless)") # Table 3 SLD 'SCH on EC50' = 2.43 (0.901-3.96); Eq. 7
    cov_tumtp_gist_ec50 <- 4.82; label("Fractional change in SLD EC50 for GIST vs RCC (unitless)") # Table 3 SLD 'TUMR on EC50' = 4.82 (2.15-7.49); Eq. 7

    # PD IIV: Table 3 intersubject variability %CV; omega^2 = log(1 + CV^2)
    etalrbase ~ 0.61025 # Table 3 SLD 'BASE' intersubject variability = 91.7% (86.7-96.4%)
    etalkout ~ 0.41955 # Table 3 SLD 'Kout' intersubject variability = 72.2% (61.2-81.7%)
    etalec50 ~ 1.4615 # Table 3 SLD 'EC50' intersubject variability = 182% (165-197%)
    etalktol ~ 0.54279 # Table 3 SLD 'Ktol' intersubject variability = 84.9% (51.3-108%)

    # Residual error: Table 3 'Residual variability, %'
    propSd <- 0.143; label("Proportional residual error on SLD (fraction)") # Table 3 SLD 'Residual variability, %' = 14.3% (14.1-14.5%)
  })

  model({
    # ---- Upstream sunitinib PK (Eqs. 1-2) ----
    ka <- exp(lka + etalka)
    tlag <- exp(ltlag)
    cl <- exp(lcl + etalcl) *
      (1 + cov_age_cl * (AGE - 58)) *
      (1 + cov_race_asian_cl * RACE_ASIAN) *
      (1 + cov_sexf_cl * SEXF) *
      (1 + cov_tumtp_gist_cl * TUMTP_GIST)
    vc <- exp(lvc + etalvc) *
      (WT / 77.4)^cov_wt_vc *
      (1 + cov_sexf_vc * SEXF) *
      (1 + cov_tumtp_gist_vc * TUMTP_GIST)
    vp <- exp(lvp)
    q <- exp(lq)
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    alag(depot) <- tlag

    # Sunitinib plasma concentration (mg / L * 1000 = ng/mL)
    Cc <- central / vc * 1000

    # ---- PD: indirect response with tolerance on Kout (Fig. 5B; Eqs. 5-7) ----
    rbase <- exp(lrbase + etalrbase) *
      (1 + cov_ecog_ge1_rbase * ECOG_GE1) *
      (1 + cov_race_asian_rbase * RACE_ASIAN) *
      (1 + cov_regi_cdd_rbase * REGI_CDD)
    kout <- exp(lkout + etalkout) * (1 + cov_regi_cdd_kout * REGI_CDD)
    kin <- rbase * kout
    emax <- exp(lemax)
    ec50 <- exp(lec50 + etalec50) *
      (1 + cov_regi_cdd_ec50 * REGI_CDD) *
      (1 + cov_tumtp_gist_ec50 * TUMTP_GIST)
    ktol <- exp(lktol + etalktol)

    cc_pos <- max(Cc, 0)
    edrug <- emax * cc_pos / (ec50 + cc_pos)

    # Tolerance acts as Kout x exp(-Ktol x t), t from first sunitinib dose
    d/dt(sld) <- kin * (1 - edrug) - kout * exp(-ktol * t) * sld
    sld(0) <- rbase

    sld ~ prop(propSd)
  })
}
