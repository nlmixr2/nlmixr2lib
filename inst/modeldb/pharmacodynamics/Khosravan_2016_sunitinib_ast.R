Khosravan_2016_sunitinib_ast <- function() {
  description <- "Indirect-response PK-PD model for serum aspartate aminotransferase (AST) in adults with advanced renal cell carcinoma (RCC) or gastrointestinal stromal tumor (GIST) receiving oral sunitinib: plasma sunitinib concentration inhibits the first-order loss rate kout as kout / (1 + kPD x Cc), raising AST; GIST tumor type on baseline, and ECOG PS >= 1 and GIST tumor type on kPD (Khosravan 2016). The upstream sunitinib PK layer is the Khosravan 2016 two-compartment model held fixed at its final estimates (sequential PK-PD)."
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
      notes = "Paper indicator RAC. Enters upstream PK CL/F (Eq. 1).",
      source_name = "RAC"
    ),
    SEXF = list(
      description = "Female sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Paper indicator SEX. Enters upstream PK CL/F (Eq. 1) and Vc/F (Eq. 2).",
      source_name = "SEX"
    ),
    TUMTP_GIST = list(
      description = "Gastrointestinal stromal tumor (GIST) indicator (1 = GIST, 0 = RCC)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (RCC)",
      notes = "Paper indicator TUMR. Enters upstream PK CL/F and Vc/F (Eqs. 1-2), AST baseline (1 + 0.117 x TUMR) (Eq. 9), and AST kPD (1 - 0.175 x TUMR) (Eq. 10).",
      source_name = "TUMR"
    ),
    WT = list(
      description = "Baseline body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Paper covariate BWT. Enters upstream PK Vc/F (WT / 77.4)^0.281 (Eq. 2).",
      source_name = "BWT"
    ),
    ECOG_GE1 = list(
      description = "Baseline ECOG performance status >= 1 indicator (1 = ECOG PS >= 1, 0 = ECOG PS 0)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (ECOG PS 0)",
      notes = "Paper indicator BEC. Enters AST kPD: kPD x (1 + 0.200 x BEC) (Eq. 10).",
      source_name = "BEC"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "sunitinib", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "sunitinib", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "sunitinib", units = "mg", specimen = "plasma", verified = TRUE),
    ast = list(analyte = "aspartate aminotransferase (AST)", units = "U/L", specimen = "serum", verified = TRUE)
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
    notes = "Baseline demographics from Khosravan 2016 Table 1 (working PK dataset, N = 647; baseline AST available in n = 637, mean 24.8 +/- 13.1 U/L, median 22, range 3-114 U/L)."
  )

  ini({
    # ---- Upstream sunitinib PK (Khosravan 2016 Table 2 and Eqs. 1-2) ----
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

    etalcl ~ fixed(0.058756) # Table 2 sunitinib interpatient variability 'CL/F' = 24.6%
    etalvc ~ fixed(0.051548) # Table 2 sunitinib interpatient variability 'Vc/F' = 23.0%
    etalka ~ fixed(1.3232) # Table 2 sunitinib interpatient variability 'Ka' = 166%

    # ---- PD parameters (Khosravan 2016 Table 3, 'AST'; Eqs. 9-10) ----
    lrbase <- log(21.5); label("Baseline AST BASE (U/L)") # Table 3 AST 'BASE, U/L' = 21.5 (20.7-22.3); Eq. 9
    lkout <- log(0.0142); label("First-order AST loss rate constant Kout (1/h)") # Table 3 AST 'Kout, h-1' = 0.0142 (0.0114-0.0170)
    lslope <- log(0.00572); label("Linear sunitinib effect KPD on Kout (mL/ng)") # Table 3 AST 'KPD, mL/ng' = 0.00572 (0.00536-0.00608); Eq. 10

    cov_tumtp_gist_rbase <- 0.117; label("Fractional change in baseline AST for GIST vs RCC (unitless)") # Table 3 AST 'TUMR on BASE' = 0.117 (0.0564-0.178); Eq. 9
    cov_ecog_ge1_slope <- 0.200; label("Fractional change in AST KPD for ECOG PS >= 1 (unitless)") # Table 3 AST 'BEC on KPD' = 0.200 (0.0928-0.307); Eq. 10
    cov_tumtp_gist_slope <- -0.175; label("Fractional change in AST KPD for GIST vs RCC (unitless)") # Table 3 AST 'TUMR on KPD' = -0.175 (-0.256 to -0.0941); Eq. 10

    # PD IIV: Table 3 intersubject variability %CV; omega^2 = log(1 + CV^2)
    etalrbase ~ 0.096331 # Table 3 AST 'BASE' intersubject variability = 31.8% (30.2-33.3%)
    etalkout ~ 0.892 # Table 3 AST 'Kout' intersubject variability = 120% (105-133%)
    etalslope ~ 0.10818 # Table 3 AST 'KPD' intersubject variability = 33.8% (31.0-36.3%)

    # Residual error: Table 3 'Residual variability, %'
    propSd <- 0.257; label("Proportional residual error on AST (fraction)") # Table 3 AST 'Residual variability, %' = 25.7% (25.6-25.8%)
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

    # ---- PD: indirect response with KPD inhibiting Kout (Fig. 5B; Eqs. 9-10) ----
    rbase <- exp(lrbase + etalrbase) * (1 + cov_tumtp_gist_rbase * TUMTP_GIST)
    kout <- exp(lkout + etalkout)
    kin <- rbase * kout
    slope <- exp(lslope + etalslope) *
      (1 + cov_ecog_ge1_slope * ECOG_GE1) *
      (1 + cov_tumtp_gist_slope * TUMTP_GIST)

    # Reciprocal inhibition on Kout: kout / (1 + KPD * Cc); matches text ('KPD on Kout') and Fig. 7G
    cc_pos <- max(Cc, 0)
    d/dt(ast) <- kin - (kout / (1 + slope * cc_pos)) * ast
    ast(0) <- rbase

    ast ~ prop(propSd)
  })
}
