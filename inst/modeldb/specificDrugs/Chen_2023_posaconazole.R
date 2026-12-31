Chen_2023_posaconazole <- function() {
  description <- "Integrated two-compartment population PK model for posaconazole oral suspension, delayed-release tablet, and intravenous infusion in haematology patients and healthy volunteers (Chen 2023)"
  reference <- "Chen L, Krekels EHJ, Dong Y, Chen L, Maertens JA, Blijlevens NMA, Knibbe CAJ, Bruggemann RJ. Meta-pharmacokinetic analysis of posaconazole following dosing of oral suspension, delayed-release tablet, and intravenous infusion in patients vs. healthy volunteers: Impact of clinical characteristics and race. Int J Antimicrob Agents. 2023;62(6):106995. doi:10.1016/j.ijantimicag.2023.106995"
  vignette <- "Chen_2023_posaconazole"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")
  dosing <- c("depot", "depot2", "central")

  compartmentData <- list(
    depot = list(analyte = "posaconazole", units = "mg", specimen = "administration site", verified = TRUE),
    transit1 = list(analyte = "posaconazole", units = "mg", specimen = "administration site", verified = TRUE),
    transit2 = list(analyte = "posaconazole", units = "mg", specimen = "administration site", verified = TRUE),
    transit3 = list(analyte = "posaconazole", units = "mg", specimen = "administration site", verified = TRUE),
    depot2 = list(analyte = "posaconazole", units = "mg", specimen = "administration site", verified = TRUE),
    transit4 = list(analyte = "posaconazole", units = "mg", specimen = "administration site", verified = TRUE),
    transit5 = list(analyte = "posaconazole", units = "mg", specimen = "administration site", verified = TRUE),
    transit6 = list(analyte = "posaconazole", units = "mg", specimen = "administration site", verified = TRUE),
    transit7 = list(analyte = "posaconazole", units = "mg", specimen = "administration site", verified = TRUE),
    transit8 = list(analyte = "posaconazole", units = "mg", specimen = "administration site", verified = TRUE),
    transit9 = list(analyte = "posaconazole", units = "mg", specimen = "administration site", verified = TRUE),
    transit10 = list(analyte = "posaconazole", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "posaconazole", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "posaconazole", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    DIS_HEALTHY = list(
      description = "Healthy volunteer indicator: 1 = healthy volunteer, 0 = patient (predominantly haematology patients)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (patient)",
      notes = paste(
        "Time-fixed per subject. Inverted from source NONMEM column PAT (1 = patient, 0 = HV) via",
        "DIS_HEALTHY = 1 - PAT. Selects between stratum-suffixed peripheral volume (lvp_hv vs lvp_patient),",
        "intercompartmental clearance (lq_hv vs lq_patient), oral suspension maximum bioavailability and D50",
        "(HV fed/fasted vs patient), oral suspension transit-rate modifier (FED in HV vs CONMED_PPI in patients),",
        "and delayed-release tablet fed bioavailability (0.995 in fed HV vs 0.588 in patients and fasted HV)."
      ),
      source_name = "PAT"
    ),
    DOSE = list(
      description = "Administered oral suspension dose amount driving saturable bioavailability",
      units = "mg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Per-dose-record oral suspension dose in mg entering the saturable bioavailability equation",
        "F_sus = fdepot_max * (1 - DOSE / (fdepot_dose50 + DOSE)). Set to the oral suspension dose amount",
        "on oral suspension dosing records (cmt = 'depot'); set to 0 or the administered dose on DR-tablet",
        "(cmt = 'depot2') and IV (cmt = 'central') records (unused by depot2 and central). Event-table column",
        "order: place event columns (id, time, amt, evid, cmt) before DOSE so rxode2 does not treat DOSE as amt."
      ),
      source_name = "DOSE"
    ),
    FED = list(
      description = "Food status indicator at dosing: 1 = fed, 0 = fasted (or unknown in patients)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (fasted)",
      notes = paste(
        "Time-varying per dose record. Derived in source NONMEM $PK as FED = 1 if FOOD != 0 else 0.",
        "Affects healthy volunteers (DIS_HEALTHY = 1) only: reduces oral suspension ktr by 52.2%,",
        "switches oral suspension Fmax (0.633 fed vs 0.633/2.85 fasted) and D50 (1390 mg fed vs 328.25 mg fasted),",
        "and raises DR-tablet bioavailability from 0.588 (fasted) to 0.995 (fed). Food status was unrecorded",
        "in patients; set FED = 0 for patients (ignored when DIS_HEALTHY = 0)."
      ),
      source_name = "FOOD"
    ),
    DIS_MUCOSITIS = list(
      description = "Concurrent mucositis indicator: 1 = mucositis present, 0 = absent",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no mucositis)",
      notes = paste(
        "Time-varying per dose record in patients (DIS_HEALTHY = 0). Reduces patient oral suspension",
        "bioavailability proportionally by 60.8% (Table 2: theta_Fsus,MUC = -0.608)."
      ),
      source_name = "MUC"
    ),
    ROUTE_NGT = list(
      description = "Nasogastric tube administration indicator: 1 = via nasogastric tube, 0 = oral",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (oral administration)",
      notes = paste(
        "Time-varying per dose record in patients (DIS_HEALTHY = 0). Reduces patient oral suspension",
        "bioavailability proportionally by 44.0% (Table 2: theta_Fsus,NG = -0.440)."
      ),
      source_name = "NG"
    ),
    CONMED_PPI = list(
      description = "Concomitant proton pump inhibitor use indicator: 1 = PPI co-administered, 0 = no PPI",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no PPI)",
      notes = paste(
        "Time-varying per dose record in patients (DIS_HEALTHY = 0). Reduces patient oral suspension",
        "bioavailability by 48.4% (Table 2: theta_Fsus,PPIs = -0.484) and oral suspension transit rate",
        "constant ktr by 85.7% (Table 2: theta_ktr,sus,PPIs = -0.857)."
      ),
      source_name = "PPI"
    ),
    AE_DIARRHEA = list(
      description = "Concurrent diarrhea indicator: 1 = diarrhea present, 0 = absent",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no diarrhea)",
      notes = paste(
        "Time-varying per dose record in patients (DIS_HEALTHY = 0). Reduces patient oral suspension",
        "bioavailability proportionally by 36.2% (Table 2: theta_Fsus,DIAR = -0.362)."
      ),
      source_name = "DIAR"
    ),
    CONMED_METOCLOPRAMIDE = list(
      description = "Concomitant metoclopramide use indicator: 1 = metoclopramide co-administered, 0 = absent",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no metoclopramide)",
      notes = paste(
        "Time-varying per dose record in patients (DIS_HEALTHY = 0). Reduces patient oral suspension",
        "bioavailability proportionally by 29.2% (Table 2: theta_Fsus,METO = -0.292)."
      ),
      source_name = "METO"
    ),
    ALB = list(
      description = "Serum albumin concentration",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Dichotomised inside model() at the optimal cut-off < 30 g/L (hypoalb = ifelse(ALB < 30, 1, 0))",
        "per Results 3.1 and Table 2. Hypoalbuminaemia (< 30 g/L) reduces clearance by 27.6% from 7.03 to",
        "5.09 L/h (Table 2: theta_CL,hypoalbuminaemia = -0.276). Use ALB >= 30 g/L (e.g. 40 g/L) for",
        "normoalbuminaemic patients and healthy volunteers."
      ),
      source_name = "ALB"
    ),
    SAMPLE_INTENSIVE = list(
      description = "Per-observation sampling intensity indicator: 1 = intensive sampling (patient Study 2), 0 = sparse TDM sampling (patient Study 1)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (sparse TDM sampling, patient Study 1)",
      notes = paste(
        "Switches residual unexplained variability between Study 2 intensive sampling (DR-tablet and IV:",
        "combined 16.2% proportional + 0.0712 mg/L additive; SAMPLE_INTENSIVE = 1) and Study 1 sparse TDM",
        "sampling (oral suspension: 47.6% proportional only; SAMPLE_INTENSIVE = 0), per Table 2."
      ),
      source_name = "STU"
    )
  )

  covariatesDataExcluded <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened on disposition parameters (CL, Vc, Vp, Q) per Table S1; not retained in final model."
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened on disposition parameters (CL, Vc, Vp, Q) per Table S1; not retained in final model."
    ),
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Screened on disposition parameters (CL, Vc, Vp, Q) per Table S1; not retained in final model."
    ),
    BMI = list(
      description = "Body mass index",
      units = "kg/m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened on disposition parameters per Table S1; not retained in final model."
    ),
    HCT = list(
      description = "Haematocrit",
      units = "fraction",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened on CL, Vc, Vp, Q in patient Study 2 (median 0.25-0.26, range 0.197-0.303) per Table S1 and Table S2; not retained."
    ),
    CITRULLINE = list(
      description = "Plasma citrulline concentration",
      units = "umol/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened on DR-tablet Ftab and ktr,tab in patient Study 2 (median 8.7-8.8, range 5-26.4 umol/L) per Table S1 and Table S2; not retained."
    ),
    CONMED_RANITIDINE = list(
      description = "Concomitant ranitidine use indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no ranitidine)",
      notes = "Screened on SUS Fsus and ktr,sus in patient Study 1 (37% exposed) per Table S1 and Table S2; not retained."
    ),
    RACE_CHINESE = list(
      description = "Chinese race indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (Caucasian)",
      notes = "Evaluated via external validation and covariate testing in 80 Chinese patients (292 opportunistic SUS concentrations); no significant PK difference vs Caucasian patients (Results 3.1, Fig. 2, Figs. S7-S8)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 287L,
    n_studies = 10L,
    age_range = "18-79 years (Caucasian patients); 18-54 years (HV SUS/IV); 12-82 years (Chinese external validation)",
    age_median = "50 years (Study 1 SUS), 57/54 years (Study 2 DR-tablet/IV), 39 years (Chinese SUS)",
    weight_range = "38-122 kg (Caucasian patients); 44-104 kg (HV SUS/IV); 32.1-90 kg (Chinese external validation)",
    weight_median = "71 kg (Study 1 SUS), 76.1/77.3 kg (Study 2 DR-tablet/IV), 58.5 kg (Chinese SUS)",
    sex_female_pct = 46,
    race_ethnicity = c(Caucasian = 100),
    disease_state = "Haematological malignancies (92% of the 105 Caucasian patients; 85% of the 80 Chinese external-validation patients) and healthy volunteers (182 HV)",
    dose_range = paste(
      "SUS: 100 mg SD to 400 mg bid/tid (HV and patients); DR-tablet: 100-400 mg SD or 300 mg bid Day 1 then",
      "300 mg qd (200 mg qd Day 13 in Study 2); IV: 50-300 mg SD (HV) or 300 mg bid Day 1 then 300 mg qd (patients)"
    ),
    regions = "The Netherlands, Belgium (Caucasian model-development studies); China (Xi'an, external validation cohort)",
    notes = paste(
      "Model development pooled 3,898 concentrations from 182 predominantly Caucasian HV across 8 studies",
      "(75 SUS, 67 DR-tablet, 74 IV with crossover) and 1,046 concentrations from 105 prospectively studied",
      "Caucasian patients across 2 studies (Study 1: 82 SUS; Study 2: 19 DR-tablet and 21 IV crossover).",
      "External validation used 292 opportunistic concentrations (>90% trough) from 80 Chinese patients on SUS",
      "(total 367 subjects across Table 1 and Table S2)."
    )
  )

  ini({
    # Absorption transit rates (Table 2; mmc1.docx NONMEM control stream)
    lktr <- log(2.21); label("First-order transit rate constant for oral suspension without covariates (1/h)")  # Table 2: ktr,sus,noCOV = 2.21 1/h (RSE 3.30%)
    lktr_depot2 <- log(2.52); label("First-order transit rate constant for delayed-release tablet (1/h)")  # Table 2: ktr,tab = 2.52 1/h (RSE 2.40%)

    # Bioavailability parameters (Table 2; mmc1.docx NONMEM control stream)
    lfdepot_max_patient <- log(0.429); label("Maximum oral suspension bioavailability in patients without covariates (fraction)")  # Table 2: Fsus,max = 0.429 (RSE 10.5%)
    lfdepot_max_hv <- fixed(log(0.633)); label("Maximum oral suspension bioavailability in fed healthy volunteers (fraction)")  # mmc1.docx NONMEM THETA(7) = (0.633) FIX; fasted HV = Fmax,HV,fed / 2.85
    lfdepot_dose50 <- fixed(log(1390)); label("Oral suspension dose achieving half of maximum bioavailability in fed healthy volunteers (mg)")  # mmc1.docx NONMEM THETA(10) = (1390) FIX; fasted HV and patient D50 = (3249 * D50HVFED) / (5597.4 + 5.871 * D50HVFED) = 328.25 mg
    logitfdepot_depot2 <- fixed(log(0.588 / (1 - 0.588))); label("Logit-transformed delayed-release tablet bioavailability in patients and fasted healthy volunteers (unitless)")  # Table 2: Ftab = 0.588 (fixed); mmc1.docx NONMEM THETA(8) = (0.588) FIX

    # Disposition parameters (Table 2)
    lcl <- log(7.03); label("Clearance without hypoalbuminaemia (L/h)")  # Table 2: CL,noCOV = 7.03 L/h (RSE 3.30%)
    lvc <- log(144); label("Central volume of distribution (L)")  # Table 2: Vc = 144 L (RSE 4.70%)
    lvp_hv <- log(119); label("Peripheral volume of distribution in healthy volunteers (L)")  # Table 2: Vp,HV = 119 L (RSE 3.10%)
    lvp_patient <- log(119 * (1 + 0.844)); label("Peripheral volume of distribution in patients (L)")  # Table 2: Vp,PAT = Vp,HV * (1 + 0.844) = 219.4 L (theta_Vp,PAT = 0.844, RSE 29.7%)
    lq_healthy <- log(50.6); label("Intercompartmental clearance in healthy volunteers (L/h)")  # Table 2: Q_HV = 50.6 L/h (RSE 4.90%)
    lq_patient <- log(50.6 * (1 - 0.675)); label("Intercompartmental clearance in patients (L/h)")  # Table 2: Q_PAT = Q_HV * (1 - 0.675) = 16.45 L/h (theta_Q,PAT = -0.675, RSE 10.3%)

    # Covariate effects on oral suspension bioavailability, transit rate, and clearance (Table 2; mmc1.docx)
    cov_dis_mucositis_fdepot <- -0.608; label("Proportional effect of mucositis on patient oral suspension bioavailability (unitless)")  # Table 2: theta_Fsus,MUC = -0.608 (RSE 6.80%)
    cov_conmed_ppi_fdepot <- -0.484; label("Proportional effect of PPIs on patient oral suspension bioavailability (unitless)")  # Table 2: theta_Fsus,PPIs = -0.484 (RSE 9.0%)
    cov_route_ngt_fdepot <- -0.440; label("Proportional effect of nasogastric tube on patient oral suspension bioavailability (unitless)")  # Table 2: theta_Fsus,NG = -0.440 (RSE 13.0%)
    cov_ae_diarrhea_fdepot <- -0.362; label("Proportional effect of diarrhea on patient oral suspension bioavailability (unitless)")  # Table 2: theta_Fsus,DIAR = -0.362 (RSE 19.2%)
    cov_conmed_metoclopramide_fdepot <- -0.292; label("Proportional effect of metoclopramide on patient oral suspension bioavailability (unitless)")  # Table 2: theta_Fsus,METO = -0.292 (RSE 32.4%)
    cov_conmed_ppi_ktr <- -0.857; label("Proportional effect of PPIs on patient oral suspension transit rate constant (unitless)")  # Table 2: theta_ktr,sus,PPIs = -0.857 (RSE 2.70%)
    cov_fed_ktr <- fixed(-0.522); label("Proportional effect of food on healthy-volunteer oral suspension transit rate constant (unitless)")  # mmc1.docx NONMEM THETA(9) = (-0.522) FIX
    cov_alb_cl <- -0.276; label("Proportional effect of hypoalbuminaemia (albumin below 30 g/L) on clearance (unitless)")  # Table 2: theta_CL,hypoalbuminaemia = -0.276 (RSE 20.3%)

    # Inter-individual variability (Table 2 final estimates)
    etalogitfdepot ~ 0.285  # Table 2: IIV Fsus logit-domain variance = 0.285 (RSE 22.7%, shrinkage 43.4%)
    etalogitfdepot_depot2 ~ 0.553  # Table 2: IIV Ftab logit-domain variance = 0.553 (RSE 58.4%, shrinkage 55.7%)
    etalktr ~ log(0.205^2 + 1)  # Table 2: IIV ktr,sus = 20.5% CV (RSE 10.1%, shrinkage 58.3%)
    etalktr_depot2 ~ log(0.273^2 + 1)  # Table 2: IIV ktr,tab = 27.3% CV (RSE 11.2%, shrinkage 53.0%)
    etalcl ~ log(0.321^2 + 1)  # Table 2: IIV CL = 32.1% CV (RSE 6.10%, shrinkage 14.5%)
    etalvc ~ log(0.383^2 + 1)  # Table 2: IIV Vc = 38.3% CV (RSE 11.5%, shrinkage 29.6%)

    # Residual unexplained variability (Table 2 final estimates)
    propSd_Cc_sparse <- 0.476; label("Proportional residual error for sparse TDM sampling in Study 1 (fraction)")  # Table 2: sigma_prop,study1 = 47.6% CV (RSE 5.50%, shrinkage 6.90%)
    propSd_Cc_intensive <- 0.162; label("Proportional residual error for intensive sampling in Study 2 (fraction)")  # Table 2: sigma_prop,study2 = 16.2% CV (RSE 10.8%, shrinkage 4.80%)
    addSd_Cc_intensive <- 0.0712; label("Additive residual error for intensive sampling in Study 2 (mg/L)")  # Table 2: sigma_addi,study2 = 0.0712 mg/L (RSE 31.6%, shrinkage 4.80%)
  })

  model({
    # 1. Derived covariate terms
    hypoalb <- ifelse(ALB < 30, 1, 0)

    # Oral suspension saturable bioavailability (mmc1.docx NONMEM $PK)
    fdepot_max_hv <- exp(lfdepot_max_hv)
    fdepot_max_hv_fast <- fdepot_max_hv / 2.85
    fdepot_dose50_fed <- exp(lfdepot_dose50)
    fdepot_dose50_fast <- (3249 * fdepot_dose50_fed) / (5597.4 + 5.871 * fdepot_dose50_fed)

    fdepot_max_patient <- exp(lfdepot_max_patient) *
      (1 + cov_dis_mucositis_fdepot * DIS_MUCOSITIS) *
      (1 + cov_route_ngt_fdepot * ROUTE_NGT) *
      (1 + cov_conmed_ppi_fdepot * CONMED_PPI) *
      (1 + cov_ae_diarrhea_fdepot * AE_DIARRHEA) *
      (1 + cov_conmed_metoclopramide_fdepot * CONMED_METOCLOPRAMIDE)

    fdepot_max <- ifelse(
      DIS_HEALTHY == 1,
      ifelse(FED == 1, fdepot_max_hv, fdepot_max_hv_fast),
      fdepot_max_patient
    )
    fdepot_dose50 <- ifelse(
      DIS_HEALTHY == 1 & FED == 1,
      fdepot_dose50_fed,
      fdepot_dose50_fast
    )
    tv_fdepot <- fdepot_max * (1 - DOSE / (fdepot_dose50 + DOSE))
    logit_fdepot <- log(tv_fdepot / (1 - tv_fdepot)) + etalogitfdepot
    fdepot <- expit(logit_fdepot)

    # Delayed-release tablet bioavailability (mmc1.docx NONMEM $PK: 0.995 in fed HV, 0.588 in patients and fasted HV)
    logit_fdepot_depot2 <- ifelse(
      DIS_HEALTHY == 1 & FED == 1,
      log(0.995 / (1 - 0.995)),
      logitfdepot_depot2
    ) + etalogitfdepot_depot2
    fdepot_depot2 <- expit(logit_fdepot_depot2)

    # 2. Individual PK parameters
    ktr <- exp(lktr + etalktr) *
      (1 + cov_fed_ktr * FED * DIS_HEALTHY) *
      (1 + cov_conmed_ppi_ktr * CONMED_PPI * (1 - DIS_HEALTHY))
    ktr_depot2 <- exp(lktr_depot2 + etalktr_depot2)
    cl <- exp(lcl + etalcl) * (1 + cov_alb_cl * hypoalb)
    vc <- exp(lvc + etalvc)
    vp <- ifelse(DIS_HEALTHY == 1, exp(lvp_hv), exp(lvp_patient))
    q <- ifelse(DIS_HEALTHY == 1, exp(lq_healthy), exp(lq_patient))

    # 3. Micro-constants
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # 4. ODE system (4-stage SUS chain: depot -> transit1..3 -> central;
    #    8-stage DR-tablet chain: depot2 -> transit4..10 -> central; IV -> central)
    d/dt(depot) <- -ktr * depot
    d/dt(transit1) <- ktr * depot - ktr * transit1
    d/dt(transit2) <- ktr * transit1 - ktr * transit2
    d/dt(transit3) <- ktr * transit2 - ktr * transit3

    d/dt(depot2) <- -ktr_depot2 * depot2
    d/dt(transit4) <- ktr_depot2 * depot2 - ktr_depot2 * transit4
    d/dt(transit5) <- ktr_depot2 * transit4 - ktr_depot2 * transit5
    d/dt(transit6) <- ktr_depot2 * transit5 - ktr_depot2 * transit6
    d/dt(transit7) <- ktr_depot2 * transit6 - ktr_depot2 * transit7
    d/dt(transit8) <- ktr_depot2 * transit7 - ktr_depot2 * transit8
    d/dt(transit9) <- ktr_depot2 * transit8 - ktr_depot2 * transit9
    d/dt(transit10) <- ktr_depot2 * transit9 - ktr_depot2 * transit10

    d/dt(central) <- ktr * transit3 + ktr_depot2 * transit10 - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # 5. Bioavailability
    f(depot) <- fdepot
    f(depot2) <- fdepot_depot2

    # 6. Observation and residual error
    Cc <- central / vc
    propSd <- propSd_Cc_intensive * SAMPLE_INTENSIVE + propSd_Cc_sparse * (1 - SAMPLE_INTENSIVE)
    addSd <- addSd_Cc_intensive * SAMPLE_INTENSIVE
    Cc ~ prop(propSd) + add(addSd)
  })
}
