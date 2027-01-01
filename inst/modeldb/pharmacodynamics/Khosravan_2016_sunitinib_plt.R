Khosravan_2016_sunitinib_plt <- function() {
  description <- "Semi-mechanistic transit-compartments-in-series-with-feedback-loop (Friberg-type) PK-PD model for platelet count in adults with advanced renal cell carcinoma (RCC) or gastrointestinal stromal tumor (GIST) receiving oral sunitinib: a proliferating pool, three transit compartments and a circulating pool with (BASE/circ)^POW feedback, and a sigmoid Emax effect of plasma sunitinib concentration inhibiting proliferation; body weight and Asian race on baseline, ECOG PS >= 1 and Asian race on MTT, body weight on Emax, and GIST tumor type on EC50 (Khosravan 2016). The upstream sunitinib PK layer is the Khosravan 2016 two-compartment model held fixed at its final estimates (sequential PK-PD)."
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
      notes = "Paper indicator RAC. Enters upstream PK CL/F (Eq. 1), platelet baseline (1 - 0.255 x RAC) (Eq. 17), and platelet MTT (1 - 0.195 x RAC) (Eq. 18).",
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
      notes = "Paper indicator TUMR. Enters upstream PK CL/F and Vc/F (Eqs. 1-2) and platelet EC50: EC50 x (1 - 0.108 x TUMR) (Eq. 20).",
      source_name = "TUMR"
    ),
    WT = list(
      description = "Baseline body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Paper covariate BWT. Enters upstream PK Vc/F (WT / 77.4)^0.281 (Eq. 2), platelet baseline (1 - 0.00327 x (BWT - 77.3)) (Eq. 17), and platelet Emax (1 - 0.00742 x (BWT - 77.3)) (Eq. 19).",
      source_name = "BWT"
    ),
    ECOG_GE1 = list(
      description = "Baseline ECOG performance status >= 1 indicator (1 = ECOG PS >= 1, 0 = ECOG PS 0)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (ECOG PS 0)",
      notes = "Paper indicator BEC. Enters platelet MTT: MTT x (1 + 0.118 x BEC) (Eq. 18).",
      source_name = "BEC"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "sunitinib", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "sunitinib", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "sunitinib", units = "mg", specimen = "plasma", verified = TRUE),
    prol = list(
      analyte = "platelet count precursor (proliferating pool)",
      units = "10^9/L",
      specimen = "not applicable",
      verified = TRUE
    ),
    transit1 = list(
      analyte = "platelet count precursor (transit 1)",
      units = "10^9/L",
      specimen = "not applicable",
      verified = TRUE
    ),
    transit2 = list(
      analyte = "platelet count precursor (transit 2)",
      units = "10^9/L",
      specimen = "not applicable",
      verified = TRUE
    ),
    transit3 = list(
      analyte = "platelet count precursor (transit 3)",
      units = "10^9/L",
      specimen = "not applicable",
      verified = TRUE
    ),
    circ = list(analyte = "platelet count", units = "10^9/L", specimen = "whole blood", verified = TRUE)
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
    notes = "Baseline demographics from Khosravan 2016 Table 1 (working PK dataset, N = 647; baseline platelet count available in n = 635, mean 316 +/- 137 x 10^9/L, median 280, range 102-1070 x 10^9/L)."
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

    # ---- PD parameters (Khosravan 2016 Table 3, 'Platelets'; Eqs. 17-20) ----
    lrbase <- log(297); label("Baseline platelet count BASE (10^9/L)") # Table 3 Platelets 'BASE, 10^9/L' = 297 (287-307); Eq. 17
    lmtt <- log(88.4); label("Mean transit time MTT from proliferation to circulation (h)") # Table 3 Platelets 'MTT, h' = 88.4 (84.2-92.6); Eq. 18
    lemax <- log(0.154); label("Maximum fractional inhibition of proliferation Emax (unitless)") # Table 3 Platelets 'Emax' = 0.154 (0.135-0.173); Eq. 19
    lec50 <- log(65.0); label("Sunitinib concentration at half-maximal effect EC50 (ng/mL)") # Table 3 Platelets 'EC50, ng/mL' = 65.0 (60.0-70.0); Eq. 20
    lpow_feedback <- log(0.0895); label("Feedback exponent POW on (BASE / circ) (unitless)") # Table 3 Platelets 'POW' = 0.0895 (0.0861-0.0929)
    hill <- 3.09; label("Sigmoidicity LAM of the Emax function (unitless)") # Table 3 Platelets 'LAM' = 3.09 (2.82-3.36); natural scale (symmetric 95% CI, no log transform stated)

    cov_wt_rbase <- -0.00327; label("Linear coefficient of (WT - 77.3) on baseline platelets (1/kg)") # Table 3 Platelets 'BWT on BASE' = -0.00327 (-0.00473 to -0.00181); Eq. 17
    cov_race_asian_rbase <- -0.255; label("Fractional change in baseline platelets for Asian race (unitless)") # Table 3 Platelets 'RAC on BASE' = -0.255 (-0.321 to -0.189); Eq. 17
    cov_ecog_ge1_mtt <- 0.118; label("Fractional change in platelet MTT for ECOG PS >= 1 (unitless)") # Table 3 Platelets 'BEC on MTT' = 0.118 (0.0474-0.189); Eq. 18
    cov_race_asian_mtt <- -0.195; label("Fractional change in platelet MTT for Asian race (unitless)") # Table 3 Platelets 'RAC on MTT' = -0.195 (-0.249 to -0.141); Eq. 18
    cov_wt_emax <- -0.00742; label("Linear coefficient of (WT - 77.3) on platelet Emax (1/kg)") # Table 3 Platelets 'BWT on Emax' = -0.00742 (-0.00935 to -0.00549); Eq. 19
    cov_tumtp_gist_ec50 <- -0.108; label("Fractional change in platelet EC50 for GIST vs RCC (unitless)") # Table 3 Platelets 'TUMR on EC50' = -0.108 (-0.155 to -0.0606); Eq. 20

    # PD IIV: Table 3 intersubject variability %CV; omega^2 = log(1 + CV^2)
    etalrbase ~ 0.11184 # Table 3 Platelets 'BASE' intersubject variability = 34.4% (32.1-36.4%)
    etalmtt ~ 0.047686 # Table 3 Platelets 'MTT' intersubject variability = 22.1% (19.7-24.3%)
    etalemax ~ 0.068365 # Table 3 Platelets 'Emax' intersubject variability = 26.6% (20.1-31.8%)
    etalec50 ~ 0.043558 # Table 3 Platelets 'EC50' intersubject variability = 21.1% (18.0-23.8%)

    # Residual error: Table 3 'Residual variability, %'
    propSd <- 0.240; label("Proportional residual error on platelet count (fraction)") # Table 3 Platelets 'Residual variability, %' = 24.0% (23.9-24.1%)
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

    # ---- PD: transit compartments in series with feedback loop (Fig. 5A; Eqs. 17-20) ----
    rbase <- exp(lrbase + etalrbase) *
      (1 + cov_wt_rbase * (WT - 77.3)) *
      (1 + cov_race_asian_rbase * RACE_ASIAN)
    mtt <- exp(lmtt + etalmtt) *
      (1 + cov_ecog_ge1_mtt * ECOG_GE1) *
      (1 + cov_race_asian_mtt * RACE_ASIAN)
    pow_feedback <- exp(lpow_feedback)
    ktr <- 4 / mtt
    emax <- exp(lemax + etalemax) * (1 + cov_wt_emax * (WT - 77.3))
    ec50 <- exp(lec50 + etalec50) * (1 + cov_tumtp_gist_ec50 * TUMTP_GIST)

    # max(Cc, 0) guards non-integer Hill power against negative solver noise
    cc_pos <- max(Cc, 0)
    edrug <- emax * cc_pos^hill / (ec50^hill + cc_pos^hill)
    feed <- (rbase / circ)^pow_feedback

    d/dt(prol) <- ktr * prol * (1 - edrug) * feed - ktr * prol
    d/dt(transit1) <- ktr * prol - ktr * transit1
    d/dt(transit2) <- ktr * transit1 - ktr * transit2
    d/dt(transit3) <- ktr * transit2 - ktr * transit3
    d/dt(circ) <- ktr * transit3 - ktr * circ

    prol(0) <- rbase
    transit1(0) <- rbase
    transit2(0) <- rbase
    transit3(0) <- rbase
    circ(0) <- rbase

    circ ~ prop(propSd)
  })
}
