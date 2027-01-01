Khosravan_2021_sunitinib_nausea <- function() {
  description <- "Ordered categorical logistic exposure-safety model for the worst grade of nausea in adults with gastrointestinal stromal tumour or solid tumours and children with solid tumours receiving oral sunitinib: cumulative logits of the probability of worst grade >= 1, >= 2 and >= 3 are linear in the individual average sunitinib exposure up to the time of the earliest worst grade (total dose / individual CL/F / time, Eq. 1); the exposure slope is higher with baseline ECOG PS 0 (Khosravan 2021). The sunitinib PK layer supplying CL/F and the cumulative dose is the Khosravan 2021 two-compartment model held fixed at its final estimates."
  reference <- paste(
    "Khosravan R, DuBois SG, Janeway K, Wang E.",
    "Extrapolation of pharmacokinetics and pharmacodynamics of sunitinib in",
    "children with gastrointestinal stromal tumors.",
    "Cancer Chemother Pharmacol. 2021;87(5):621-634.",
    "doi:10.1007/s00280-020-04221-x.",
    "Categorical-endpoint estimates from Online Resource 8.",
    sep = " "
  )
  vignette <- "Khosravan_2021_sunitinib"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  covariateData <- list(
    AGE = list(
      description = "Age at baseline",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters the upstream sunitinib PK layer: quadratic effect on CL/F about 55 years (Eq. 2) and power effect (AGE/55)^0.295 on Vc/F (Eq. 3).",
      source_name = "AGE"
    ),
    ECOG_GE1 = list(
      description = "Baseline ECOG performance status >= 1 indicator (1 = ECOG PS >= 1, 0 = ECOG PS 0)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (ECOG PS 0)",
      notes = "The paper's indicator is BEC0 = 1 for baseline ECOG PS 0 (Eq. 2 legend: 'BEC0 is baseline Eastern Cooperative Oncology Group performance status (ECOG PS) 0'). The model carries the paper's coefficient literally on (1 - ECOG_GE1). Enters the upstream sunitinib PK layer: CL/F x (1 - 0.0973 x BEC0) (Eq. 2). Also on the nausea exposure slope: kPD x (1 + 0.913 x BEC0) (Online Resource 8 'thetaECOG(kPD)'; read with the paper's BEC0 coding, see the vignette).",
      source_name = "BEC0"
    ),
    RACE_ASIAN = list(
      description = "Asian race indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (non-Asian)",
      notes = "Paper indicator RAC_Asian. Enters the upstream sunitinib PK layer: CL/F x (1 - 0.185 x RAC_Asian) (Eq. 2).",
      source_name = "RAC_Asian"
    ),
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Paper indicator SEX_F. Enters the upstream sunitinib PK layer: CL/F x (1 - 0.169 x SEX_F) (Eq. 2).",
      source_name = "SEX_F"
    ),
    TUMTP_GIST = list(
      description = "Gastrointestinal stromal tumour (GIST) tumour-type indicator (1 = GIST, 0 = other solid tumour)",
      units = "(binary)",
      type = "binary",
      reference_category = "1 (GIST) is the paper's reference level",
      notes = "The paper's indicator is TUM_Solid = 1 for the non-GIST solid-tumour cohorts (four adult phase I studies and the paediatric ADVL0612 study) and 0 for GIST. The model carries the paper's coefficient literally on (1 - TUMTP_GIST). Enters the upstream sunitinib PK layer: CL/F x (1 - 0.274 x TUM_Solid) and Vc/F x (1 - 0.299 x TUM_Solid) (Eqs. 2-3).",
      source_name = "TUM_Solid"
    ),
    BSA = list(
      description = "Baseline body surface area",
      units = "m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Paper covariate BBSA; reference 1.81 m^2. Enters the upstream sunitinib PK layer: Vc/F x (BBSA/1.81)^1.05 (Eq. 3).",
      source_name = "BBSA"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "sunitinib", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "sunitinib", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "sunitinib", units = "mg", specimen = "plasma", verified = TRUE),
    a_oral_absorbed = list(
      analyte = "sunitinib (cumulative amount absorbed)",
      units = "mg",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 502L,
    n_studies = 9L,
    age_range = "3-84 years (mean 53, median 55)",
    weight_range = "14.8-150 kg (mean 71.8)",
    bsa_range = "0.66-2.58 m^2 (mean 1.8)",
    sex_female_pct = 39.1,
    race_ethnicity = c(White = 77.9, Black = 4.9, Asian = 11.3, Hispanic = 4.5, Unknown = 1.4),
    disease_state = "Adults with advanced gastrointestinal stromal tumour (GIST; 372 patients, 73.5%; 4 studies) and adults and children with refractory solid tumours (134 patients; 4 adult phase I studies and the paediatric ADVL0612 study).",
    dose_range = "Sunitinib 12.5-150 mg orally once daily (or every other day in two phase I studies), mostly 50 mg (75.3%); children 15 or 20 mg/m^2. Schedules 4/2 (74.9%), 2/1 (11.1%), 2/2 (8.9%) and continuous daily dosing (5.1%).",
    regions = "Multinational (pooled Pfizer phase I-III programme and the Children's Oncology Group study ADVL0612).",
    ecog_ps = "0: 44.2%, 1: 52.1%, 2: 1.2%, unknown: 2.4% (Online Resource 3)",
    notes = "Baseline demographics from Khosravan 2021 Table 1 (continuous, n = 506) and Online Resource 3 (categorical). Table 1's median/range column is garbled for weight, height, creatinine clearance and diastolic BP (e.g. a median weight of 38.8 kg against a mean of 71.8 kg), so only the means and the age, BSA and laboratory ranges are used. 35 of the 506 patients were children (ADVL0612). 502 patients in the logistic analyses; worst nausea grade 0/1/2/3 in 348/111/36/7 patients (Results, Categorical safety endpoints)."
  )

  paper_specific_parameters <- c("nausea_base1", "nausea_base2", "nausea_base3")

  ini({
    # ---- Upstream sunitinib PK (Khosravan 2021 Table 2 and Eqs. 2-3) ----
    # Held fixed: the PK-PD models were fitted sequentially on the final
    # sunitinib PK model predictions (Methods, PK/PD model; Khosravan 2016).
    lka <- fixed(log(0.232)); label("Sunitinib absorption rate constant ka (1/h)") # Table 2 sunitinib 'ka' = 0.232 (0.174-0.290)
    ltlag <- fixed(log(0.527)); label("Sunitinib absorption lag time tlag (h)") # Table 2 sunitinib 'tlag' = 0.527 (0.522-0.532)
    lcl <- fixed(log(50.7)); label("Sunitinib apparent clearance CL/F, typical value (L/h)") # Table 2 sunitinib 'CL/F' = 50.7 (46.6-54.8); Eq. 2
    lvc <- fixed(log(3160)); label("Sunitinib apparent central volume Vc/F, typical value (L)") # Table 2 sunitinib 'Vc/F' = 3160 (2952-3367); Eq. 3
    lvp <- fixed(log(348)); label("Sunitinib apparent peripheral volume Vp/F (L)") # Table 2 sunitinib 'Vp/F' = 348 (274-422)
    lq <- fixed(log(1.05)); label("Sunitinib apparent intercompartmental clearance Q/F (L/h)") # Table 2 sunitinib 'Q/F' = 1.05 (0.678-1.42)
    cov_age_cl <- fixed(-0.00578); label("Linear coefficient of (AGE - 55) on sunitinib CL/F (1/year)") # Eq. 2: 1 - 0.00578 x (AGE - 55) - ...
    cov_age2_cl <- fixed(-0.000269); label("Quadratic coefficient of (AGE - 55)^2 on sunitinib CL/F (1/year^2)") # Eq. 2: ... - 0.000269 x (AGE - 55)^2
    cov_ecog0_cl <- fixed(-0.0973); label("Fractional change in sunitinib CL/F for baseline ECOG PS 0 (unitless)") # Eq. 2: (1 - 0.0973 x BEC0)
    cov_race_asian_cl <- fixed(-0.185); label("Fractional change in sunitinib CL/F for Asian race (unitless)") # Eq. 2: (1 - 0.185 x RAC_Asian)
    cov_sexf_cl <- fixed(-0.169); label("Fractional change in sunitinib CL/F for females (unitless)") # Eq. 2: (1 - 0.169 x SEX_F)
    cov_tum_solid_cl <- fixed(-0.274); label("Fractional change in sunitinib CL/F for non-GIST solid tumours (unitless)") # Eq. 2: (1 - 0.274 x TUM_Solid)
    cov_age_vc <- fixed(0.295); label("Power exponent of AGE/55 on sunitinib Vc/F (unitless)") # Eq. 3: (AGE/55)^0.295
    cov_bsa_vc <- fixed(1.05); label("Power exponent of BSA/1.81 on sunitinib Vc/F (unitless)") # Eq. 3: (BBSA/1.81)^1.05
    cov_tum_solid_vc <- fixed(-0.299); label("Fractional change in sunitinib Vc/F for non-GIST solid tumours (unitless)") # Eq. 3: (1 - 0.299 x TUM_Solid)

    # IIV: Table 2 reports intersubject variability as CV%; omega^2 = log(1 + CV^2)
    etalcl ~ fixed(0.12766) # Table 2 sunitinib intersubject variability 'CL/F' = 36.9%
    etalvc ~ fixed(0.11806) # Table 2 sunitinib intersubject variability 'Vc/F' = 35.4%
    etalka ~ fixed(1.1601) # Table 2 sunitinib intersubject variability 'ka' = 148%

    # ---- Ordered categorical logistic model (Khosravan 2021 Online Resource 8, nausea final model) ----
    # Cumulative logits: logit P(worst grade >= k) = BASE1 + ... + BASEk + kPD x Cavg,
    # with BASE2 and BASE3 the (negative) increments between successive thresholds.
    nausea_base1 <- -2.0; label("Logit of P(worst nausea grade >= 1) at zero exposure (unitless)") # Online Resource 8 nausea final model 'BASE1 (theta1)' = -2.0 (-2.4, -1.6)
    nausea_base2 <- -1.74; label("Logit increment from grade >= 1 to grade >= 2 (unitless)") # Online Resource 8 nausea final model 'BASE2 (theta2)' = -1.74 (-2.05, -1.43)
    nausea_base3 <- -1.98; label("Logit increment from grade >= 2 to grade >= 3 (unitless)") # Online Resource 8 nausea final model 'BASE3 (theta3)' = -1.98 (-2.68, -1.28)
    cov_cavg_nausea <- 0.023; label("Log-odds per ng/mL of average sunitinib exposure kPD, typical value (mL/ng)") # Online Resource 8 nausea final model 'kPD (theta4)' = 0.023 (0.01, 0.03)
    cov_ecog0_cavg_nausea <- 0.913; label("Fractional change in the nausea exposure slope for ECOG PS 0 (unitless)") # Online Resource 8 nausea final model 'thetaECOG(kPD) (theta5)' = 0.913 (0.38, 1.45)
    addSd_prob_nausea <- fixed(0.001); label("Placeholder additive residual SD on prob_nausea; the source likelihood is ordered categorical (fraction)") # not from source; see the vignette Assumptions
    addSd_prob_nausea_grade2 <- fixed(0.001); label("Placeholder additive residual SD on prob_nausea_grade2; the source likelihood is ordered categorical (fraction)") # not from source; see the vignette Assumptions
    addSd_prob_nausea_grade3 <- fixed(0.001); label("Placeholder additive residual SD on prob_nausea_grade3; the source likelihood is ordered categorical (fraction)") # not from source; see the vignette Assumptions
  })

  model({
    # ---- Upstream sunitinib PK (two-compartment, first-order absorption with lag) ----
    # Paper indicators: BEC0 = 1 - ECOG_GE1, TUM_Solid = 1 - TUMTP_GIST.
    ka <- exp(lka + etalka)
    tlag <- exp(ltlag)
    cl <- exp(lcl + etalcl) *
      (1 + cov_age_cl * (AGE - 55) + cov_age2_cl * (AGE - 55)^2) *
      (1 + cov_ecog0_cl * (1 - ECOG_GE1)) *
      (1 + cov_race_asian_cl * RACE_ASIAN) *
      (1 + cov_sexf_cl * SEXF) *
      (1 + cov_tum_solid_cl * (1 - TUMTP_GIST))
    vc <- exp(lvc + etalvc) * (AGE / 55)^cov_age_vc * (BSA / 1.81)^cov_bsa_vc *
      (1 + cov_tum_solid_vc * (1 - TUMTP_GIST))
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

    # ---- Average sunitinib exposure up to the time of the earliest worst grade ----
    # Eq. 1: (total dose up to EWG) / (individual CL/F) / (time after first dose).
    # The cumulative administered dose is the drug still in the depot plus the
    # cumulative amount absorbed (F = 1 on the apparent-parameter scale). Read at
    # time t, cavg_ewg is the Eq. 1 exposure for an earliest worst grade at t.
    d/dt(a_oral_absorbed) <- ka * depot
    cavg_ewg <- 0
    if (t > 0) {
      cavg_ewg <- (depot + a_oral_absorbed) / (cl * t) * 1000
    }

    # ---- Exposure-response (Online Resource 8) ----
    kpd_nausea <- cov_cavg_nausea * (1 + cov_ecog0_cavg_nausea * (1 - ECOG_GE1))
    logit_nausea <- nausea_base1 + kpd_nausea * cavg_ewg
    logit_nausea_grade2 <- nausea_base1 + nausea_base2 + kpd_nausea * cavg_ewg
    logit_nausea_grade3 <- nausea_base1 + nausea_base2 + nausea_base3 + kpd_nausea * cavg_ewg

    prob_nausea <- expit(logit_nausea)
    prob_nausea_grade2 <- expit(logit_nausea_grade2)
    prob_nausea_grade3 <- expit(logit_nausea_grade3)

    prob_nausea ~ add(addSd_prob_nausea)
    prob_nausea_grade2 ~ add(addSd_prob_nausea_grade2)
    prob_nausea_grade3 ~ add(addSd_prob_nausea_grade3)
  })
}
