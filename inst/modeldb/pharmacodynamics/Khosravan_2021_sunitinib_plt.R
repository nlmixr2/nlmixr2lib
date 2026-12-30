Khosravan_2021_sunitinib_plt <- function() {
  description <- "Semi-mechanistic transit-compartments-in-series-with-feedback-loop (Friberg-type) PK-PD model for the platelet count in adults with gastrointestinal stromal tumour or solid tumours and children with solid tumours receiving oral sunitinib: a proliferating pool, three transit compartments and a circulating pool with (BASE/circ)^POW feedback, and a sigmoid Emax effect of plasma sunitinib concentration inhibiting proliferation; tumour type on baseline and EC50, Asian race on MTT, age and body weight on Emax, and ECOG PS 0 and age on EC50 (Khosravan 2021). The upstream sunitinib PK layer is the Khosravan 2021 two-compartment model held fixed at its final estimates (sequential PK-PD)."
  reference <- paste(
    "Khosravan R, DuBois SG, Janeway K, Wang E.",
    "Extrapolation of pharmacokinetics and pharmacodynamics of sunitinib in",
    "children with gastrointestinal stromal tumors.",
    "Cancer Chemother Pharmacol. 2021;87(5):621-634.",
    "doi:10.1007/s00280-020-04221-x.",
    "PD model structures (Figure 5) from Khosravan R, Motzer RJ, Fumagalli E,",
    "Rini BI. Clin Pharmacokinet. 2016;55(10):1251-1269.",
    "doi:10.1007/s40262-016-0404-5.",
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
      notes = "Enters the upstream sunitinib PK layer: quadratic effect on CL/F about 55 years (Eq. 2) and power effect (AGE/55)^0.295 on Vc/F (Eq. 3). Also on the platelet Emax (AGE/55)^0.672 (Eq. 14) and EC50 (AGE/55)^0.571 (Eq. 15).",
      source_name = "AGE"
    ),
    ECOG_GE1 = list(
      description = "Baseline ECOG performance status >= 1 indicator (1 = ECOG PS >= 1, 0 = ECOG PS 0)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (ECOG PS 0)",
      notes = "The paper's indicator is BEC0 = 1 for baseline ECOG PS 0 (Eq. 2 legend: 'BEC0 is baseline Eastern Cooperative Oncology Group performance status (ECOG PS) 0'). The model carries the paper's coefficient literally on (1 - ECOG_GE1). Enters the upstream sunitinib PK layer: CL/F x (1 - 0.0973 x BEC0) (Eq. 2). Also on the platelet EC50: (1 - 0.217 x BEC0) (Eq. 15).",
      source_name = "BEC0"
    ),
    RACE_ASIAN = list(
      description = "Asian race indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (non-Asian)",
      notes = "Paper indicator RAC_Asian. Enters the upstream sunitinib PK layer: CL/F x (1 - 0.185 x RAC_Asian) (Eq. 2). Also on the platelet MTT: (1 - 0.152 x RAC_Asian) (Eq. 13).",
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
      notes = "The paper's indicator is TUM_Solid = 1 for the non-GIST solid-tumour cohorts (four adult phase I studies and the paediatric ADVL0612 study) and 0 for GIST. The model carries the paper's coefficient literally on (1 - TUMTP_GIST). Enters the upstream sunitinib PK layer: CL/F x (1 - 0.274 x TUM_Solid) and Vc/F x (1 - 0.299 x TUM_Solid) (Eqs. 2-3). Also on the platelet baseline (1 - 0.128 x TUM_Solid) (Table 3 'thetaTUM(BASE)') and EC50 (1 + 0.399 x TUM_Solid) (Eq. 15).",
      source_name = "TUM_Solid"
    ),
    BSA = list(
      description = "Baseline body surface area",
      units = "m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Paper covariate BBSA; reference 1.81 m^2. Enters the upstream sunitinib PK layer: Vc/F x (BBSA/1.81)^1.05 (Eq. 3).",
      source_name = "BBSA"
    ),
    WT = list(
      description = "Baseline body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Paper covariate BWT. Linear effect on the platelet Emax: (1 - 0.00943 x (BWT - 70)) (Eq. 14).",
      source_name = "BWT"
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
    n_subjects = 506L,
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
    notes = "Baseline demographics from Khosravan 2021 Table 1 (continuous, n = 506) and Online Resource 3 (categorical). Table 1's median/range column is garbled for weight, height, creatinine clearance and diastolic BP (e.g. a median weight of 38.8 kg against a mean of 71.8 kg), so only the means and the age, BSA and laboratory ranges are used. 35 of the 506 patients were children (ADVL0612)."
  )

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

    # ---- PD parameters (Khosravan 2021 Table 3, 'Platelet count'; Eqs. 13-15) ----
    lrbase <- log(311); label("Baseline platelet count BASE (10^9/L)") # Table 3 platelet 'BASE (theta1)' = 311 (299, 323)
    lmtt <- log(106); label("Mean transit time MTT from the proliferating pool to the circulation (h)") # Table 3 platelet 'MTT (theta2), h' = 106 (101, 111); Eq. 13
    lemax <- log(0.093); label("Maximum fractional inhibition of proliferation Emax, typical value (unitless)") # Table 3 platelet 'Emax (theta3)' = 0.093 (0.0861, 0.0999); Eq. 14
    lec50 <- log(32.7); label("Sunitinib concentration at half-maximal effect EC50, typical value (ng/mL)") # Table 3 platelet 'EC50 (theta4), ng/mL' = 32.7 (30.2, 35.2); Eq. 15
    lpow_feedback <- log(0.0966); label("Feedback exponent POW on (BASE / circ) (unitless)") # Table 3 platelet 'POW (theta5)' = 0.0966 (0.0938, 0.0994)
    lhill <- log(4.77); label("Sigmoidicity LAM of the Emax function (unitless)") # Table 3 platelet 'LAM (theta6)' = 4.77 (4.22, 5.32)
    cov_tum_solid_rbase <- -0.128; label("Fractional change in baseline platelets for non-GIST solid tumours (unitless)") # Table 3 platelet 'thetaTUM(BASE)' = -0.128 (not printed in Eqs. 13-15)
    cov_race_asian_mtt <- -0.152; label("Fractional change in platelet MTT for Asian race (unitless)") # Table 3 platelet 'thetaRAC(MTT)' = -0.152; Eq. 13: (1 - 0.152 x RAC_Asian)
    cov_age_emax <- 0.672; label("Power exponent of AGE/55 on platelet Emax (unitless)") # Table 3 platelet 'thetaAGE(Emax)' = 0.672; Eq. 14: (AGE/55)^0.672
    cov_wt_emax <- -0.00943; label("Linear coefficient of (WT - 70) on platelet Emax (1/kg)") # Table 3 platelet 'thetaBWT(Emax)' = -0.00943; Eq. 14: (1 - 0.00943 x (BWT - 70))
    cov_ecog0_ec50 <- -0.217; label("Fractional change in platelet EC50 for ECOG PS 0 (unitless)") # Table 3 platelet 'thetaBEC(EC50)' = 0.217; Eq. 15: (1 - 0.217 x BEC0)
    cov_tum_solid_ec50 <- 0.399; label("Fractional change in platelet EC50 for non-GIST solid tumours (unitless)") # Table 3 platelet 'thetaTUM(EC50)' = 0.399; Eq. 15: (1 + 0.399 x TUM_Solid)
    cov_age_ec50 <- 0.571; label("Power exponent of AGE/55 on platelet EC50 (unitless)") # Table 3 platelet 'thetaAGE(EC50)' = 0.571; Eq. 15: (AGE/55)^0.571

    # IIV: Table 3 reports intersubject variability as CV%; omega^2 = log(1 + CV^2)
    etalrbase ~ 0.11184 # Table 3 platelet 'BASE' intersubject variability = 34.4%
    etalmtt ~ 0.05922 # Table 3 platelet 'MTT' intersubject variability = 24.7%
    etalemax ~ 0.13422 # Table 3 platelet 'Emax' intersubject variability = 37.9%
    etalec50 ~ 0.093462 # Table 3 platelet 'EC50' intersubject variability = 31.3%

    propSd <- fixed(0); label("Proportional residual error on platelets; not reported in source (fraction)") # not reported in Khosravan 2021 (Table 3 prints no residual-error rows); fixed to zero, see the vignette Assumptions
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

    # ---- PD: transit compartments in series with feedback loop ----
    # Khosravan 2016 Figure 5A: Kprol = Ktr = Kcirc, three transit compartments;
    # ktr = (n + 1) / MTT with n = 3 (Friberg 2002, cited as reference 31).
    rbase <- exp(lrbase + etalrbase) * (1 + cov_tum_solid_rbase * (1 - TUMTP_GIST))
    mtt <- exp(lmtt + etalmtt) * (1 + cov_race_asian_mtt * RACE_ASIAN)
    pow_feedback <- exp(lpow_feedback)
    ktr <- 4 / mtt
    # Paper indicators: BEC0 = 1 - ECOG_GE1, TUM_Solid = 1 - TUMTP_GIST.
    emax <- exp(lemax + etalemax) * (AGE / 55)^cov_age_emax * (1 + cov_wt_emax * (WT - 70))
    ec50 <- exp(lec50 + etalec50) * (1 + cov_ecog0_ec50 * (1 - ECOG_GE1)) *
      (1 + cov_tum_solid_ec50 * (1 - TUMTP_GIST)) * (AGE / 55)^cov_age_ec50
    hill <- exp(lhill)
    # max(Cc, 0): past washout, integration noise can take the concentration
    # slightly negative, where the non-integer Hill power is NaN.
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
