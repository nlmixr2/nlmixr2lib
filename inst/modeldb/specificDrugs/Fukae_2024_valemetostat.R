Fukae_2024_valemetostat <- function() {
  description <- paste0(
    "Coupled population pharmacokinetic and platelet-dynamics model of ",
    "valemetostat in healthy volunteers and patients with relapsed/",
    "refractory non-Hodgkin lymphoma (Fukae 2024; PK from 174 ",
    "participants, platelets from 101 patients, pooled across five ",
    "trials). Valemetostat is an oral EZH1/EZH2 dual inhibitor given once ",
    "daily. The PK layer is a three-compartment model of TOTAL and ",
    "UNBOUND valemetostat fitted simultaneously to both analytes: ",
    "absorption is a sequential linked zero-order/first-order process ",
    "(dose released into the depot at a zero-order rate over duration D1, ",
    "then absorbed first-order with KA), and the central compartment ",
    "holds TOTAL drug from which the unbound concentration is recovered ",
    "by a saturable single-site binding sub-model with capacity BMAX ",
    "(the paper's RMAX) and dissociation constant KD, giving ",
    "Cu = 0.5*(Ctot - BMAX - KD) + 0.5*sqrt((Ctot - BMAX - KD)^2 + ",
    "4*KD*Ctot). Elimination and both inter-compartmental distributions ",
    "act on the UNBOUND concentration. Alpha-1-acid glycoprotein (AAG) ",
    "drives the binding capacity (BMAX ~ AAG^0.952) and additionally ",
    "enters CL and relative bioavailability F1 through a single COMMON ",
    "exponent (0.540), which makes unbound exposure independent of AAG ",
    "while total exposure rises with it -- the paper's central finding. ",
    "The platelet layer is a modified Friberg myelosuppression model ",
    "whose proliferating marrow pool is split into two parallel ",
    "sub-pools of different drug sensitivity (prol1 inhibited through an ",
    "effect compartment, prol2 inhibited directly by central unbound ",
    "valemetostat), both feeding a three-stage transit chain and the ",
    "circulating-platelet pool with a (BASE/circ)^gamma rebound ",
    "feedback; this two-pool structure reproduces the spontaneous ",
    "partial recovery of platelets under continued dosing. Fitted in ",
    "NONMEM 7.5 -- the PK layer by FOCE-I, the platelet layer ",
    "sequentially by SAEM with individual PK parameters fixed."
  )
  reference <- paste(
    "Fukae M, Baron K, Tachibana M, Mondick J, Shimizu T.",
    "Population pharmacokinetics of total and unbound valemetostat and",
    "platelet dynamics in healthy volunteers and patients with",
    "non-Hodgkin lymphoma.",
    "CPT Pharmacometrics Syst Pharmacol. 2024;13(10):1641-1654.",
    "doi:10.1002/psp4.13201.",
    sep = " "
  )
  vignette <- "Fukae_2024_valemetostat"

  units <- list(
    time = "h",
    dosing = "mg",
    concentration = paste0(
      "ng/mL (total Cc and unbound Cu valemetostat); ",
      "platelet count circ in 10^9/L"
    )
  )

  covariateData <- list(
    AAG = list(
      description = "Baseline serum alpha-1-acid glycoprotein concentration. The sole binding partner in the central compartment and the most influential covariate on TOTAL valemetostat exposure.",
      units = "mg/dL",
      type = "continuous",
      reference_category = NULL,
      notes = "Reported in mg/dL by Fukae 2024 rather than the register's canonical g/L; 87 mg/dL = 0.87 g/L. Reference value 87 mg/dL (Table 2 footnote reference patient). Enters in THREE places with only TWO estimated exponents: the binding capacity bmax (exponent 0.952) and a single COMMON exponent (0.540) shared by CL and F1. Because CL and F1 carry the same exponent, unbound exposure (dose*F1/CL) is algebraically independent of AAG while total exposure still rises with AAG through bmax -- the paper's key mechanistic result. Pooled PopPK cohort mean (SD) 80.3 (40.1) mg/dL; patients ran higher than healthy volunteers (53.4 vs 99.3 mg/dL). 43 of 174 participants (24.7%) had AAG imputed by linear regression (Table 1).",
      source_name = "AAG"
    ),
    WT = list(
      description = "Body weight.",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Allometric. Exponent FIXED at 0.75 on CL and at 1 on the two peripheral volumes V3/F1 and V4/F1; the central volume V2/F1 and both inter-compartmental clearances carry NO weight effect (NONMEM $PK: V2, Q3, Q4 have no WT term). Reference weight 63 kg (Table 2 footnote reference patient). Pooled PopPK cohort mean (SD) 66.5 (16.8) kg (Table 1).",
      source_name = "WT"
    ),
    DIS_HEALTHY = list(
      description = "Healthy-participant indicator; 1 = healthy volunteer, 0 = patient with relapsed/refractory non-Hodgkin lymphoma.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (R/R NHL patient)",
      notes = "Multiplicative effect on CL, 1.21 (Table 2 'CL/F1 ~ HLTHY'; NONMEM HLTH = 1 - PAT with PAT = 1 when POP = 1). 72 of 174 participants (41.4%) were healthy volunteers (Table 1). The 95% CI (0.996, 1.47) includes the null, so the effect was not statistically significant.",
      source_name = "POP"
    ),
    RACE_ASIAN = list(
      description = "Asian race indicator; 1 = Asian, 0 = non-Asian (White or Black).",
      units = "(binary)",
      type = "binary",
      reference_category = "1 (Asian; the Table 2 reference patient is Asian)",
      notes = "The paper estimates a NON-Asian effect against an Asian reference (NONMEM NONASIAN = 1 - ASIAN, with ASIAN = 1 when RACE = 1). The model carries the published ratios literally on (1 - RACE_ASIAN): 0.978 on CL (Table 2 'CL/F1 ~ non-ASIAN') and 0.913 on baseline platelets (Table 2 'BASE ~ non-Asian'). Both 95% CIs include the null. 122 of 174 (70.1%) were Asian (Table 1).",
      source_name = "RACE"
    ),
    SEXF = list(
      description = "Sex indicator; 1 = female, 0 = male.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male; the Table 2 reference patient is male)",
      notes = "Multiplicative effect on CL, 1.05 (Table 2 'CL/F1 ~ FEMALE'; NONMEM FEMALE = SEX). 95% CI (0.942, 1.17) includes the null. 106 of 174 (60.9%) were male (Table 1).",
      source_name = "SEX"
    ),
    HEPIMP = list(
      description = "Any hepatic-impairment indicator by NCI-ODWG criteria; 1 = mild or moderate impairment (pooled), 0 = normal hepatic function.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (normal hepatic function; the Table 2 reference patient has normal hepatic function)",
      notes = "Multiplicative effect on CL, 0.876 (Table 2 'CL/F1 ~ HEPAT ANY'; NONMEM HEP = 1 when HEPAT >= 1, pooling mild and moderate). NCI-ODWG classification. 95% CI (0.728, 1.05) includes the null. 30 of 174 (17.2%) had mild or moderate impairment; no severe stratum was enrolled (Table 1).",
      source_name = "HEPAT"
    ),
    STUDY_U106 = list(
      description = "DS3201-A-U106 study indicator; 1 = the participant comes from the single-dose hepatic-impairment study U106 (NCT04276662), 0 = any of the other four studies.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (J101, J107, J109 or J201)",
      notes = "A study-of-origin effect on apparent disposition: 0.736 on CL (Table 2 'CL/F1 ~ U106') and 1.29 on V2/F1, V3/F1 and V4/F1 jointly (Table 2 'Vx/F1 ~ U106'; NONMEM U6V applied to V2, V3 and V4). U106 is the only study enrolling non-Asian participants with hepatic impairment at a 50 mg single dose, so the effect absorbs residual study-level differences in apparent exposure. Both 95% CIs include the null. 28 participants were enrolled in U106 (Table S1).",
      source_name = "STUDY"
    ),
    ECOG_GE1 = list(
      description = "Eastern Cooperative Oncology Group performance-status indicator; 1 = ECOG PS >= 1, 0 = ECOG PS 0.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (ECOG PS 0)",
      notes = "Multiplicative effect on baseline platelets, 1.07 (Table 2 'BASE ~ ECOG 1+'; NONMEM ECOG1P = ECOGBL). 95% CI (0.847, 1.29) includes the null, i.e. baseline platelets were comparable across ECOG 0 and >= 1. Platelet (PKPD) layer only.",
      source_name = "ECOGBL"
    )
  )

  compartmentData <- list(
    depot = list(
      analyte = "valemetostat",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "valemetostat",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "valemetostat",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral2 = list(
      analyte = "valemetostat",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    prol1 = list(
      analyte = "proliferating marrow platelet-precursor pool, effect-compartment-inhibited sub-pool",
      units = "10^9/L",
      specimen = "not applicable",
      verified = TRUE
    ),
    prol2 = list(
      analyte = "proliferating marrow platelet-precursor pool, directly-unbound-inhibited sub-pool",
      units = "10^9/L",
      specimen = "not applicable",
      verified = TRUE
    ),
    transit1 = list(
      analyte = "maturing platelet precursors",
      units = "10^9/L",
      specimen = "not applicable",
      verified = TRUE
    ),
    transit2 = list(
      analyte = "maturing platelet precursors",
      units = "10^9/L",
      specimen = "not applicable",
      verified = TRUE
    ),
    transit3 = list(
      analyte = "maturing platelet precursors",
      units = "10^9/L",
      specimen = "not applicable",
      verified = TRUE
    ),
    circ = list(
      analyte = "platelets",
      units = "10^9/L",
      specimen = "whole blood",
      verified = TRUE
    ),
    effect = list(
      analyte = "unbound valemetostat effect-site concentration (platelet proliferation inhibition)",
      units = "ng/mL",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 174L,
    n_studies = 5L,
    n_observations = "PopPK: 3162 total (3044 quantifiable) and 1871 unbound (1705 quantifiable) valemetostat concentrations from 174 and 172 participants respectively; platelet PKPD: 2313 platelet counts from 101 patients (Fukae 2024 Results)",
    age_range = "pooled mean (SD) 55.0 (19.3) years; healthy volunteers 38.3 (17.2), R/R NHL 66.8 (9.5) (Table 1)",
    weight_range = "pooled mean (SD) 66.5 (16.8) kg (Table 1)",
    sex_female_pct = 39.1,
    race_ethnicity = c(Asian = 70.1, White = 24.1, Black = 5.7),
    disease_state = "relapsed/refractory non-Hodgkin lymphoma (including adult T-cell leukemia/lymphoma and peripheral T-cell lymphoma) pooled with healthy volunteers; 102 patients and 72 healthy volunteers in the PopPK dataset. Baseline platelet count in patients mean (SD) 209 (111) x10^9/L (Table 1).",
    dose_range = "valemetostat orally once daily; 200 mg is the clinical dose (J201), with J101 contributing a multiple-ascending-dose escalation, J107/J109 single 200 mg healthy-volunteer doses, and U106 a single 50 mg hepatic-impairment dose",
    regions = "Japan (119 of 174, 68.4%) and United States (55, 31.6%) (Table 1)",
    hepatic_function = "normal 82.8%, mild NCI-ODWG impairment 12.6%, moderate 4.6% (Table 1)",
    notes = paste0(
      "Five trials: DS3201-A-J101 (NCT02732275, phase 1 MAD in R/R NHL), ",
      "DS3201-A-J107 (JapicCTI-205338, rifampicin DDI in healthy ",
      "volunteers; post-rifampicin PK excluded from the PopPK), ",
      "DS3201-A-J109 (jRCT2071200043, food effect; fed PK excluded), ",
      "DS3201-A-J201 (NCT04102150, phase 2 in R/R ATLL) and DS3201-A-U106 ",
      "(NCT04276662, single-dose hepatic impairment). Study-level detail ",
      "is in Table S1; demographics are in Table 1. The platelet model ",
      "was fitted to the R/R NHL patients only."
    )
  )

  paper_specific_parameters <- c("fprol2")

  ini({
    # ==================================================================
    # POPULATION PK LAYER -- Fukae 2024 Table 2 'Structural model
    # parameters (population PK model)' and 'Covariate effect
    # parameters', and the Data S1 NONMEM control stream ($MODEL
    # NCOMP=4). Estimates are the Table 2 'Estimate' column. Reference
    # patient (Table 2 footnote): Asian male, 63 kg, normal hepatic
    # function, AAG 87 mg/dL, not U106.
    # ==================================================================

    # ----- Disposition; CL, Q3 and Q4 act on the UNBOUND concentration -----
    lcl  <- log(450)  ; label("Apparent clearance of UNBOUND valemetostat CL/F1 (L/h)")               # Table 2, 'CL/F1' = 450, RSE 8.56%
    lvc  <- log(96.2) ; label("Apparent central volume of distribution V2/F1 (L)")                    # Table 2, 'V2/F1' = 96.2, RSE 9.95%
    lq   <- log(35.0) ; label("Apparent inter-compartmental clearance to peripheral1 Q3/F1 (L/h)")    # Table 2, 'Q3/F1' = 35.0, RSE 43.0%
    lvp  <- log(3460) ; label("Apparent first peripheral volume of distribution V3/F1 (L)")           # Table 2, 'V3/F1' = 3460, RSE 27.2%
    lq2  <- log(208)  ; label("Apparent inter-compartmental clearance to peripheral2 Q4/F1 (L/h)")    # Table 2, 'Q4/F1' = 208, RSE 11.9%
    lvp2 <- log(2210) ; label("Apparent second peripheral volume of distribution V4/F1 (L)")          # Table 2, 'V4/F1' = 2210, RSE 20.9%

    # ----- Sequential linked zero-order / first-order absorption -----
    lka <- log(0.592) ; label("First-order absorption rate constant KA (1/h)")                        # Table 2, 'KA' = 0.592, RSE 13.5%
    ld1 <- log(0.762) ; label("Duration of the zero-order release into the depot D1 (h)")             # Table 2, 'D1' = 0.762, RSE 13.7%

    # Relative bioavailability, FIXED to 1 as the estimation anchor (NONMEM
    # F1 = EXP(AAGCL + ETA(4)), with no typical theta so the reference
    # value is exp(0) = 1); its AAG effect and IIV are applied on top.
    lfdepot <- fixed(log(1)) ; label("Relative bioavailability of the depot input F1 (fraction)")     # Data S1 NONMEM F1 = EXP(AAGCL + ETA(4)); typical F1 = 1 at reference AAG

    # ----- Saturable plasma-protein binding in the central compartment -----
    # The paper's RMAX is the canonical bmax (maximum binding capacity).
    lkd   <- log(122)  ; label("Equilibrium dissociation constant for valemetostat-AAG binding KD (ng/mL)") # Table 2, 'KD' = 122, RSE 16.4%
    lbmax <- log(4500) ; label("Total binding capacity RMAX at the reference AAG of 87 mg/dL (ng/mL)")      # Table 2, 'RMAX' = 4500, RSE 15.1%

    # ----- Allometric body-weight exponents, both FIXED -----
    cov_wt_cl <- fixed(0.750) ; label("Allometric exponent of body weight on CL (unitless)")            # Table 2, 'CL/F1 ~ WT' = 0.750, FIXED
    cov_wt_vp <- fixed(1.00)  ; label("Allometric exponent of body weight on V3/F1 and V4/F1 (unitless)") # Table 2, 'V3/F1 ~ WT' = 1.00 and 'V4/F1 ~ WT' = 1.00, both FIXED

    # ----- Continuous AAG covariate exponents (power model) -----
    cov_aag_cl   <- 0.540 ; label("COMMON exponent of AAG on both CL and F1 (unitless)")                # Table 2, 'CL/F1 ~ AAG' = 0.540 and 'F1 ~ AAG' = 0.540, both RSE 12.5% -- one estimated parameter on two rows (NONMEM THETA(24))
    cov_aag_bmax <- 0.952 ; label("Exponent of AAG on the binding capacity bmax (unitless)")            # Table 2, 'RMAX ~ AAG' = 0.952, RSE 4.65%

    # ----- Categorical covariate ratios on CL (reference: patient, Asian, male, normal hepatic, non-U106) -----
    cov_dis_healthy_cl  <- 1.21  ; label("CL ratio for healthy volunteers versus patients (unitless)")         # Table 2, 'CL/F1 ~ HLTHY' = 1.21, RSE 9.97%
    cov_nonasian_cl     <- 0.978 ; label("CL ratio for non-Asian versus Asian (unitless)")                    # Table 2, 'CL/F1 ~ non-ASIAN' = 0.978, RSE 9.15%
    cov_sexf_cl         <- 1.05  ; label("CL ratio for female versus male (unitless)")                         # Table 2, 'CL/F1 ~ FEMALE' = 1.05, RSE 5.56%
    cov_hepimp_cl       <- 0.876 ; label("CL ratio for any hepatic impairment versus normal (unitless)")       # Table 2, 'CL/F1 ~ HEPAT ANY' = 0.876, RSE 9.49%
    cov_study_u106_cl   <- 0.736 ; label("CL ratio for study U106 versus the other studies (unitless)")        # Table 2, 'CL/F1 ~ U106' = 0.736, RSE 26.8%

    # ----- Categorical covariate ratio on the volumes (U106 on V2, V3, V4) -----
    cov_study_u106_vc   <- 1.29  ; label("Volume ratio for study U106 on V2/F1, V3/F1 and V4/F1 (unitless)")   # Table 2, 'Vx/F1 ~ U106' = 1.29, RSE 25.1%

    # ----- Inter-individual variability (PK) -----
    # Table 2 reports OMEGA VARIANCES on the log scale; the printed CV%
    # reproduce as sqrt(exp(var) - 1) (0.0395 -> 20.1%, 0.850 -> 116%,
    # 0.0445 -> 21.3%, 0.343 -> 63.9%, 1.41 -> 175%).
    etalcl     ~ 0.0395  # Table 2, Omega(1,1) IIV-CL/F1 = 0.0395 [CV% = 20.1], RSE 20.3%
    etalka     ~ 0.850   # Table 2, Omega(2,2) IIV-KA = 0.850 [CV% = 116], RSE 13.6%
    etalbmax   ~ 0.0445  # Table 2, Omega(3,3) IIV-RMAX = 0.0445 [CV% = 21.3], RSE 13.3%
    etalfdepot ~ 0.343   # Table 2, Omega(4,4) IIV-F1 = 0.343 [CV% = 63.9], RSE 15.4%
    etald1     ~ 1.41    # Table 2, Omega(5,5) IIV-D1 = 1.41 [CV% = 175], RSE 23.0%

    # ----- Residual error (PK) -----
    # Table 2 reports 'Log-additive' SIGMA VARIANCES (additive error on
    # log-transformed concentrations), so the log-scale SD is
    # sqrt(variance). The printed CV% are sqrt(variance)
    # (0.328 -> 57.3%, 0.341 -> 58.4%). The J101-only unbound residual
    # (Sigma(3,3) = 0.417) and the J101 assay factor (0.671) are
    # study-specific nuisance terms and are NOT carried into this
    # forward-simulation model (see the vignette Errata).
    expSd    <- sqrt(0.328) ; label("Residual SD on the log scale, total valemetostat (unitless)")                         # Table 2, 'Log-additive - Total', Sigma(1,1) = 0.328 [CV% = 57.3], RSE 1.96%
    expSd_Cc_unbound <- sqrt(0.341) ; label("Residual SD on the log scale, unbound valemetostat, standard assay (unitless)")       # Table 2, 'Log-additive - Unbound/non-J101', Sigma(2,2) = 0.341 [CV% = 58.4], RSE 2.89%

    # ==================================================================
    # PLATELET (PKPD) LAYER -- Fukae 2024 Table 2 'Structural model
    # parameters (population PKPD model)' and the Data S1 NONMEM control
    # stream ($MODEL NCOMP=11). Modified Friberg model with two
    # proliferating pools. KPROL = KTR = KEL = 4/MMTP (Table 2 note).
    # ==================================================================
    lrbase <- log(197)   ; label("Baseline circulating platelet count BASE (10^9/L)")                 # Table 2, 'BASE' = 197, RSE 7.61%
    lmtt   <- log(134)   ; label("Mean maturation time TMMTP = (NT+1)/KTR with NT = 3 (h)")           # Table 2, 'TMMTP' = 134, RSE 4.23%
    lpow_feedback <- log(0.144) ; label("Rebound-feedback exponent GAMP on (BASE/circ) (unitless)")          # Table 2, 'GAMP' = 0.144, RSE 12.8%

    # Two distinct sigmoidal inhibition functions (Emax implicitly 1).
    lec50_effect  <- log(81.5) ; label("Unbound effect-compartment concentration for 50% inhibition of prol1, EC50effect (ng/mL)") # Table 2, 'EC50effect' = 81.5, RSE 23.4%
    hill_effect   <- 0.846     ; label("Sigmoidicity of the prol1 (effect-compartment) inhibition, GAM1 (unitless)")               # Table 2, 'GAM1' = 0.846, RSE 10.5% (natural-scale THETA)
    lec50_central <- log(115)  ; label("Unbound central concentration for 50% inhibition of prol2, EC50central (ng/mL)")           # Table 2, 'EC50central' = 115, RSE 16.5%
    hill_central  <- 2.00      ; label("Sigmoidicity of the prol2 (central-unbound) inhibition, GAM2 (unitless)")                  # Table 2, 'GAM2' = 2.00, RSE 3.93% (natural-scale THETA)

    # Proliferation-pool partition fraction. NONMEM parameterises it
    # through a logit (TVLGT = LOG(THETA(5)/(1-THETA(5))), RATIO =
    # 1/(1+EXP(-LGT))) with no IIV, so the round-trip reduces exactly to
    # the bare fraction THETA(5).
    fprol2 <- 0.436 ; label("Fraction of the baseline proliferating pool allocated to prol2 (unitless)") # Table 2, 'TRATIO' = 0.436, RSE 2.70%

    # Effect-compartment equilibration rate. The paper estimates the
    # effect-compartment half-life TRTE = 43.6 h; KEQ = ln(2)/TRTE.
    lke0 <- log(log(2) / 43.6) ; label("Effect-compartment equilibration rate constant KEQ = ln(2)/TRTE (1/h)") # Table 2, 'TRTE' = 43.6 h, RSE 23.4%; KEQ = ln(2)/43.6

    # ----- Categorical covariate ratios on baseline platelets -----
    cov_nonasian_rbase <- 0.913 ; label("Baseline-platelet ratio for non-Asian versus Asian (unitless)") # Table 2, 'BASE ~ non-Asian' = 0.913, RSE 10.3%
    cov_ecog_ge1_rbase <- 1.07  ; label("Baseline-platelet ratio for ECOG PS >= 1 versus 0 (unitless)")   # Table 2, 'BASE ~ ECOG 1+' = 1.07, RSE 10.5%

    # ----- Inter-individual variability (PKPD, 3x3 block) -----
    # Table 2 OMEGA variances with CV% = sqrt(exp(var) - 1) (0.183 ->
    # 44.8%, 0.863 -> 117%, 0.334 -> 63.0%) and the printed correlations
    # Corr = cov/sqrt(var1*var2) (0.0664 -> 0.167, -0.0651 -> -0.264,
    # -0.332 -> -0.619). Block order: BASE, EC50central, GAMP.
    etalrbase + etalec50_central + etalpow_feedback ~ c(
      0.183,
      0.0664, 0.863,
      -0.0651, -0.332, 0.334
    ) # Table 2: Omega(1,1) 0.183, Omega(1,2) 0.0664, Omega(2,2) 0.863, Omega(1,3) -0.0651, Omega(2,3) -0.332, Omega(3,3) 0.334

    # ----- Residual error (PKPD) -----
    # Table 2 proportional SIGMA variance with CV% = sqrt(variance)
    # (0.0408 -> 20.2%).
    propSd_circ <- sqrt(0.0408) ; label("Proportional residual error for platelet count (fraction)") # Table 2, 'Proportional', Sigma(1,1) = 0.0408 [CV% = 20.2], RSE 1.03%
  })

  model({
    # ---- 1. Derived covariate multipliers -------------------------------
    # Continuous covariates enter as power terms on the reference patient;
    # categorical covariates as multiplicative ratios written as
    # (1 + (ratio - 1) * indicator) so an indicator of 0 is the reference.
    # AAG enters CL and F1 through ONE shared exponent, which is what makes
    # unbound exposure (dose * F1 / CL) independent of AAG.
    aagCl <- (AAG / 87)^cov_aag_cl

    clCov <-
      (1 + (cov_dis_healthy_cl - 1) * DIS_HEALTHY) *
      (1 + (cov_nonasian_cl - 1) * (1 - RACE_ASIAN)) *
      (1 + (cov_sexf_cl - 1) * SEXF) *
      (1 + (cov_hepimp_cl - 1) * HEPIMP) *
      (1 + (cov_study_u106_cl - 1) * STUDY_U106)

    vCov <- (1 + (cov_study_u106_vc - 1) * STUDY_U106)

    # ---- 2. Individual PK parameters ------------------------------------
    cl  <- exp(lcl + etalcl) * (WT / 63)^cov_wt_cl * aagCl * clCov
    vc  <- exp(lvc) * vCov
    q   <- exp(lq)
    vp  <- exp(lvp) * (WT / 63)^cov_wt_vp * vCov
    q2  <- exp(lq2)
    vp2 <- exp(lvp2) * (WT / 63)^cov_wt_vp * vCov

    ka <- exp(lka + etalka)
    d1 <- exp(ld1 + etald1)
    f1 <- exp(lfdepot + etalfdepot) * aagCl

    bmax <- exp(lbmax + etalbmax) * (AAG / 87)^cov_aag_bmax
    kd   <- exp(lkd)

    # ---- 3. Saturable binding: unbound concentration from total ---------
    # The NONMEM scale S2 = V2/1000 makes the concentration ng/mL when the
    # dose is in mg and V2 in L. The positive root of the single-site
    # binding equilibrium gives the unbound concentration from the total.
    S2    <- vc / 1000
    cp    <- central / S2
    c_central_unbound <- 0.5 * (cp - bmax - kd) + 0.5 * sqrt((cp - bmax - kd)^2 + 4 * kd * cp)
    ac    <- c_central_unbound * S2

    # ---- 4. PK ODE system (micro-rate form, exactly as Data S1 $DES) ----
    # Elimination and both distributions act on the UNBOUND amount ac;
    # the peripheral returns carry the peripheral TOTAL amounts.
    k20 <- cl / vc
    k23 <- q / vc
    k32 <- q / vp
    k24 <- q2 / vc
    k42 <- q2 / vp2

    d/dt(depot)       <- -ka * depot
    d/dt(central)     <-  ka * depot - (k20 + k23 + k24) * ac +
                          k32 * peripheral1 + k42 * peripheral2
    d/dt(peripheral1) <-  k23 * ac - k32 * peripheral1
    d/dt(peripheral2) <-  k24 * ac - k42 * peripheral2

    # ---- 5. Dose input: zero-order release, then first-order absorption --
    # Requires rate = -2 in the event table so rxode2 applies dur().
    f(depot)   <- f1
    dur(depot) <- d1

    # ---- 6. Individual platelet parameters ------------------------------
    rbase <- exp(lrbase + etalrbase) *
      (1 + (cov_nonasian_rbase - 1) * (1 - RACE_ASIAN)) *
      (1 + (cov_ecog_ge1_rbase - 1) * ECOG_GE1)
    mtt         <- exp(lmtt)
    pow_feedback       <- exp(lpow_feedback + etalpow_feedback)
    ec50_effect  <- exp(lec50_effect)
    ec50_central <- exp(lec50_central + etalec50_central)
    ke0         <- exp(lke0)

    # KTR = KPROL = KEL = (NT + 1)/MMTP with NT = 3 (Table 2 note).
    ktr <- (3 + 1) / mtt

    # ---- 7. Two sigmoidal inhibition drivers ----------------------------
    # prol1 is inhibited by the delayed effect-site concentration; prol2
    # by the instantaneous central unbound concentration. Guards mirror
    # the Data S1 $DES (E = 0 when the driver is non-positive).
    e1 <- 0
    if (effect > 0) {
      e1 <- effect^hill_effect / (ec50_effect^hill_effect + effect^hill_effect)
    }
    e2 <- 0
    if (c_central_unbound > 0) {
      e2 <- c_central_unbound^hill_central / (ec50_central^hill_central + c_central_unbound^hill_central)
    }

    # Rebound feedback on both proliferating pools.
    fbpp <- (rbase / circ)^pow_feedback

    # ---- 8. Platelet ODE system (Data S1 $DES, NCOMP=11) ----------------
    d/dt(prol1)    <- ktr * prol1 * (1 - e1) * fbpp - ktr * prol1
    d/dt(prol2)    <- ktr * prol2 * (1 - e2) * fbpp - ktr * prol2
    d/dt(transit1) <- ktr * (prol1 + prol2) - ktr * transit1
    d/dt(transit2) <- ktr * transit1 - ktr * transit2
    d/dt(transit3) <- ktr * transit2 - ktr * transit3
    d/dt(circ)     <- ktr * transit3 - ktr * circ
    d/dt(effect)   <- ke0 * c_central_unbound - ke0 * effect

    # Steady-state initial conditions (KEL = KTR, so A_0 reduce to BASE and
    # the pool split by fprol2; Data S1 $PK A_0 block).
    prol1(0)    <- rbase * (1 - fprol2)
    prol2(0)    <- rbase * fprol2
    transit1(0) <- rbase
    transit2(0) <- rbase
    transit3(0) <- rbase
    circ(0)     <- rbase

    # ---- 9. Observations ------------------------------------------------
    # Total and unbound valemetostat (ng/mL) and circulating platelets
    # (10^9/L). The unbound output uses the standard equilibrium-dialysis
    # assay (the J101 ultracentrifugation assay factor is in the Errata).
    Cc <- cp
    Cc_unbound <- c_central_unbound

    Cc ~ lnorm(expSd)
    Cc_unbound ~ lnorm(expSd_Cc_unbound)
    circ ~ prop(propSd_circ)
  })
}
