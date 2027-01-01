Zhou_2021_remimazolam_moaas <- function() {
  description <- paste(
    "Discrete-time Markov mixed-effects model of recoded MOAA/S sedation",
    "states produced by intravenous remimazolam, with or without fentanyl,",
    "pooled across 10 phase I-III studies (1071 healthy volunteers and",
    "colonoscopy / bronchoscopy procedural-sedation patients; Zhou 2021,",
    "Clin Transl Sci). The MOAA/S score is recoded into four states (RCMOAA",
    "4 not sedated, 3 light, 2 moderate, 1 deep) plus an absorbing rescue",
    "state (RCMOAA 6, inadequate sedation). At each scoring the probability",
    "of every move out of the previous state is a multinomial logit of a",
    "transition intercept plus one Emax drug term shared by all downward",
    "moves and one shared by all upward moves, driven by a Minto",
    "response-surface interaction (beta U50) of the remimazolam and",
    "fentanyl effect-site concentrations. Remimazolam keo is higher with BMI",
    "> 25 kg/m^2 and in colonoscopy and bronchoscopy patients; upward",
    "transitions slow with age; placebo raises the rescue probability. One",
    "Markov step is one scoring (every 0.5 min during onset and 1 min during",
    "recovery in the procedural-sedation studies). The remimazolam",
    "three-compartment PK of modellib('Zhou_2021_remimazolam') is carried",
    "fixed and fentanyl follows the Scott and Stanski three-compartment",
    "typical-value model.",
    sep = " "
  )
  reference <- paste(
    "Zhou J, Curd L, Lohmer LRL, Delpratt N, Ossig J, Schippers F, Stoehr T,",
    "Schmith VD. A population pharmacodynamic Markov mixed-effects model for",
    "determining remimazolam-induced sedation when co-administered with",
    "fentanyl in procedural sedation.",
    "Clin Transl Sci. 2021;14(4):1554-1565. doi:10.1111/cts.13023.",
    "PMID 33768731. PMC8301564.",
    "Remimazolam PK layer: Zhou J, et al. Clin Transl Sci. 2021;14(1):326-334.",
    "doi:10.1111/cts.12875 (modellib('Zhou_2021_remimazolam')).",
    "Fentanyl PK: Scott J, Stanski D. Decreased fentanyl and alfentanil",
    "dose requirements with age. A simultaneous pharmacokinetic and",
    "pharmacodynamic evaluation. J Pharmacol Exp Ther. 1987;240:159-166.",
    "Interaction model: Minto CF, Schnider TW, Short TG, et al. Response",
    "surface model for anesthetic drug interactions. Anesthesiology.",
    "2000;92:1603-1616.",
    "doi:10.1097/00000542-200006000-00017.",
    sep = " "
  )
  vignette <- "Zhou_2021_remimazolam_moaas"
  units <- list(
    time = "min",
    dosing = "mg (remimazolam, central); ug (fentanyl, central_fentanyl)",
    concentration = "ug/mL (remimazolam, Cc and effect); ng/mL (fentanyl, Cc_fentanyl and effect_fentanyl); the rcmoaa outputs are probabilities in 0-1"
  )
  dosing <- c("central", "central_fentanyl")

  # One eta is shared by the downward logits G43, G32 and G21 and one by the
  # upward logits G34, G23, G24 and G12 (Figure S1 ETA(3), ETA(4)); neither
  # pairs with a single fixed effect.
  paper_specific_etas <- c("etalogit_trdown", "etalogit_trup")

  # What each ODE state holds, verified against the Figure S1 control
  # stream ($MODEL COMP=(RPKC1) (RPKP1) (RPKP2) (RPD) (FPD); 'DADT(4)=
  # KEO*(A(1)/V-A(4))', 'DADT(5)=KEOF*(CFEN-A(5))'). The source reads the
  # fentanyl plasma concentration CFEN from the data (simulated beforehand
  # from the published Scott and Stanski parameters, Methods 'Fentanyl
  # exposure'); here the same three-compartment model is integrated.
  paper_specific_parameters <- c(
    "logit_tr_awake_deep",
    "logit_tr_awake_light",
    "logit_tr_awake_moderate",
    "logit_tr_awake_rescue",
    "logit_tr_deep_awake",
    "logit_tr_deep_light",
    "logit_tr_deep_moderate",
    "logit_tr_light_awake",
    "logit_tr_light_deep",
    "logit_tr_light_moderate",
    "logit_tr_light_rescue",
    "logit_tr_moderate_awake",
    "logit_tr_moderate_deep",
    "logit_tr_moderate_light",
    "prob_transition_moderate_rescue",
    "prob_transition_deep_rescue"
  )

  compartmentData <- list(
    central = list(analyte = "remimazolam", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "remimazolam", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral2 = list(analyte = "remimazolam", units = "mg", specimen = "plasma", verified = TRUE),
    central_fentanyl = list(analyte = "fentanyl", units = "ug", specimen = "plasma", verified = TRUE),
    peripheral1_fentanyl = list(analyte = "fentanyl", units = "ug", specimen = "plasma", verified = TRUE),
    peripheral2_fentanyl = list(analyte = "fentanyl", units = "ug", specimen = "plasma", verified = TRUE),
    effect = list(analyte = "remimazolam", units = "ug/mL", specimen = "not applicable", verified = TRUE),
    effect_fentanyl = list(analyte = "fentanyl", units = "ng/mL", specimen = "not applicable", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight.",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters only the carried-forward remimazolam PK layer (allometric scaling of every clearance and volume to 70 kg, exponents 0.75 and 1; modellib('Zhou_2021_remimazolam')). Median 79.4 kg (range 40.3-170) in the 918 subjects summarised in Table S3.",
      source_name = "WT"
    ),
    SEXF = list(
      description = "Sex indicator (1 = female, 0 = male).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Enters only the carried-forward remimazolam PK layer (clearance 10% higher in women). No effect on the PD transitions (Results, 'There were no effects of age or sex on the downward transitions'). 430 of 918 subjects female (Table S3).",
      source_name = "SEX"
    ),
    RACE_BLACK = list(
      description = "African American race indicator (1 = African American, 0 = White, Asian or Other).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (White, Asian and Other pooled)",
      notes = "Enters only the carried-forward remimazolam PK layer (CL 13% and volumes 16% lower in African Americans). 161 of 918 subjects African American (Table S3).",
      source_name = "RACE"
    ),
    AGE = list(
      description = "Age.",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Linear effect on every upward-transition logit, centred and scaled on 54 years: Figure S1 'AGEEFF = SLOPE*(AGE-54)/54'. Table 1 prints the scaling as '(AGE-54)/AGE'; the control stream is followed. Median 55 years (range 18-95) (Table S3).",
      source_name = "AGE"
    ),
    BMI = list(
      description = "Body mass index.",
      units = "kg/m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Dichotomised at 25 kg/m^2 inside model(): keo is multiplied by 1.29 when BMI > 25 (Figure S1 'IF(BMI.GT.25) BMIC=1', 'BMIEFF=THETA(24)**BMIC'). 298 / 329 / 291 subjects had BMI < 25, 25-30 and > 30 kg/m^2 (Table S3).",
      source_name = "BMI"
    ),
    PROCEDURE_COLONOSCOPY = list(
      description = "Procedural-sedation patient undergoing colonoscopy (1 = yes, 0 = no).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (healthy volunteer when PROCEDURE_BRONCHOSCOPY is also 0)",
      notes = "Multiplies remimazolam keo by 1.78 relative to healthy volunteers: Figure S1 'IF (PT.EQ.2.AND.STDY.NE.18) PTI1 = 1', 'PTEFF1 = THETA(25)**PTI1'. Set PROCEDURE_COLONOSCOPY = 1 for procedural-sedation patients of the colonoscopy studies (CNS7056-002, -004, -006); both procedure indicators 0 is a healthy volunteer.",
      source_name = "PT (with STDY)"
    ),
    PROCEDURE_BRONCHOSCOPY = list(
      description = "Procedural-sedation patient undergoing bronchoscopy (1 = yes, 0 = no).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (healthy volunteer when PROCEDURE_COLONOSCOPY is also 0)",
      notes = "Multiplies remimazolam keo by 1.25 relative to healthy volunteers: Figure S1 'IF (STDY.EQ.18) PTI2 = 1', 'PTEFF2 = THETA(26)**PTI2' (study code 18 is the bronchoscopy study CNS7056-008).",
      source_name = "STDY"
    ),
    PLACEBO = list(
      description = "Placebo-arm indicator (1 = placebo for remimazolam, 0 = remimazolam).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (remimazolam arm)",
      notes = "Raises the rescue logits from the not-sedated and light-sedation states by 2.81: Figure S1 'G46 = THETA(7)+THETA(22)*PLAC', 'G36 = THETA(11)+THETA(22)*PLAC'. The source also zeroes the remimazolam PK and keo for placebo subjects; here a placebo subject simply receives no remimazolam dose, which gives the same zero effect-site concentration. Fentanyl doses still act.",
      source_name = "PLAC"
    ),
    PDV = list(
      description = "Previous recoded MOAA/S state (RCMOAA 1 = deep, 2 = moderate, 3 = light, 4 = not sedated).",
      units = "(categorical)",
      type = "categorical",
      reference_category = NULL,
      notes = "The Markov feedback state: selects which row of the transition matrix gives the probabilities of the current record's rcmoaa category (Figure S1 likelihood 'IF (PREV.EQ.4.AND.DV.EQ.3) Y = P43' etc.). Supply on every observation record as the previous scored state; the first record of a subject follows a not-sedated baseline (PDV = 4). Rescue (RCMOAA 6) is absorbing and never a previous state. The transition probabilities of every row are also output for every record, so a chain can be simulated without this column driving anything but the ordinal endpoint.",
      source_name = "PREV"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 1071L,
    n_studies = 10L,
    n_observations = "35,356 MOAA/S scores",
    age_range = "18-95 years (median 55; 224 aged 65 or older)",
    weight_range = "40.3-170 kg (median 79.4)",
    sex_female_pct = 46.8,
    race_ethnicity = c(White = 73.1, Black = 17.5, Asian = 7.7, Other = 1.6),
    disease_state = "Healthy volunteers (5 phase I studies) and adults undergoing colonoscopy or bronchoscopy under procedural sedation (2 phase II and 3 phase III studies); ASA class 1-4.",
    dose_range = "Procedural sedation: remimazolam 5-8 mg over 1 min with 1-3 mg top-ups at least 3 min apart, after fentanyl 25-225 ug total. Healthy volunteers: IV bolus 0.01-0.5 mg/kg, 1 mg/kg/h for up to 1 h, or 5 mg/min for 5 min then 3 mg/min for 15 min then 1 mg/min for 15 min. Placebo with or without fentanyl.",
    regions = "Japan, United States, European Union",
    biomarkers = "MOAA/S recoded to RCMOAA: 4 = MOAA/S 5 (not sedated), 3 = MOAA/S 4 (light), 2 = MOAA/S 3 or 2 (moderate), 1 = MOAA/S 1 or 0 (deep), 6 = inadequate sedation requiring rescue medication.",
    notes = "Studies ONO-2745-01, -02, -IVU007, CNS7056-001, -017 (healthy volunteers), CNS7056-002, -004 (phase II) and CNS7056-006, -008, -015 (phase III) (Table S1). The text counts 1071 subjects; Table S3 summarises covariates for 918 (sex 488:430, race White/Black/Asian/Other 671:161:71:15). Remimazolam Cp came from post hoc PK parameters for 319 subjects and from parameters simulated from the PopPK model for the rest. Fitted with NONMEM 7.3, Laplacian with the LIKELIHOOD option (Figure S1). Final estimates from Table 1."
  )

  paper_specific_compartments <- c("rcmoaa")

  ini({
    # ---------------------------------------------------------------------
    # Remimazolam PK layer, carried fixed from modellib('Zhou_2021_remimazolam')
    # (Zhou 2021 Clin Transl Sci 14:326, Table 2), the 'previously developed
    # PopPK model' (ref. 19) whose EBEs or simulated individual parameters
    # gave the Cp that the PD fit read from the data (Methods, 'Remimazolam
    # exposure'; Figure S1 $INPUT CL Q2 Q3 V1 V2 V3). See that file for the
    # Table 2 traces.
    # ---------------------------------------------------------------------
    lcl <- fixed(log(1.18))
    label("Remimazolam clearance CL for 70 kg (L/min)") # Zhou_2021_remimazolam Table 2: 1.18 L/min/70 kg
    lvc <- fixed(log(4.83))
    label("Remimazolam central volume V1 for 70 kg (L)") # Zhou_2021_remimazolam Table 2: 4.83 L/70 kg fixed
    lq <- fixed(log(0.284))
    label("Remimazolam intercompartmental clearance Q2 for 70 kg (L/min)") # Zhou_2021_remimazolam Table 2: 0.284 L/min/70 kg
    lvp <- fixed(log(18.7))
    label("Remimazolam peripheral1 volume V2 for 70 kg (L)") # Zhou_2021_remimazolam Table 2: 18.7 L/70 kg
    lq2 <- fixed(log(1.92))
    label("Remimazolam intercompartmental clearance Q3 for 70 kg (L/min)") # Zhou_2021_remimazolam Table 2: 1.92 L/min/70 kg
    lvp2 <- fixed(log(18))
    label("Remimazolam peripheral2 volume V3 for 70 kg (L)") # Zhou_2021_remimazolam Table 2: 18 L/70 kg
    cov_wt_cl_q <- fixed(0.75)
    label("Allometric exponent on remimazolam CL, Q2 and Q3 (unitless)") # Zhou_2021_remimazolam Methods Eq. 1
    cov_wt_vc_vp <- fixed(1)
    label("Allometric exponent on remimazolam V1, V2 and V3 (unitless)") # Zhou_2021_remimazolam Methods Eq. 1
    cov_sexf_cl <- fixed(log(1.1))
    label("Log female:male ratio of remimazolam CL (unitless)") # Zhou_2021_remimazolam Table 2: 1.1
    cov_race_black_cl <- fixed(log(0.87))
    label("Log African-American:other ratio of remimazolam CL (unitless)") # Zhou_2021_remimazolam Table 2: 0.87
    cov_race_black_vc_vp <- fixed(log(0.839))
    label("Log African-American:other ratio of remimazolam V1, V2 and V3 (unitless)") # Zhou_2021_remimazolam Table 2: 0.839

    # ---------------------------------------------------------------------
    # Fentanyl PK, Scott and Stanski 1987 (ref. 20) typical values as printed
    # in Methods, 'Fentanyl exposure'. Population-predicted only: no
    # between-subject variability and no covariates.
    # ---------------------------------------------------------------------
    lcl_fentanyl <- fixed(log(0.574))
    label("Fentanyl clearance (L/min)") # Methods 'clearance (0.574 L*min-1)'
    lvc_fentanyl <- fixed(log(12.7))
    label("Fentanyl central volume V1 (L)") # Methods 'central volume (V1; 12.7 L)'
    lvp_fentanyl <- fixed(log(54.2))
    label("Fentanyl peripheral1 volume V2 (L)") # Methods 'V2; 54.2 L'
    lvp2_fentanyl <- fixed(log(272))
    label("Fentanyl peripheral2 volume V3 (L)") # Methods 'V3, 272 L'
    lq_fentanyl <- fixed(log(4.93))
    label("Fentanyl intercompartmental clearance Q2 (L/min)") # Methods 'Q2; 4.93 L*min-1'
    lq2_fentanyl <- fixed(log(2.53))
    label("Fentanyl intercompartmental clearance Q3 (L/min)") # Methods 'Q3, 2.53 L*min-1'

    # ---------------------------------------------------------------------
    # Effect compartments and the Minto response surface, Table 1.
    # keo covariate ratios enter as THETA**indicator (Figure S1 BMIEFF,
    # PTEFF1, PTEFF2); carried as logs so that exp(e * indicator) gives the
    # printed ratio.
    # ---------------------------------------------------------------------
    lke0 <- log(0.619)
    label("Remimazolam effect-site equilibration rate constant keo, healthy volunteer with BMI <= 25 (1/min)") # Table 1 'keo for remimazolam' = 0.619 (11.9%); THETA(1)
    cov_bmi_gt25_ke0 <- log(1.29)
    label("Log ratio of remimazolam keo for BMI > 25 kg/m^2 (unitless)") # Table 1 'Effect of BMI >25 kg/m2 on keo' = 1.29 (8.5%); THETA(24)
    cov_procedure_colonoscopy_ke0 <- log(1.78)
    label("Log ratio of remimazolam keo, colonoscopy patient vs healthy volunteer (unitless)") # Table 1 'Effect of colonoscopy relative to HV on keo' = 1.78 (13.0%); THETA(25)
    cov_procedure_bronchoscopy_ke0 <- log(1.25)
    label("Log ratio of remimazolam keo, bronchoscopy patient vs healthy volunteer (unitless)") # Table 1 'Effect of bronchoscopy relative to HV on keo' = 1.25 (13.5%); THETA(26)
    lec50 <- log(0.258)
    label("Remimazolam effect-site EC50 (ug/mL)") # Table 1 'EC50 for remimazolam' = 0.258 ug/mL (8.7%); THETA(3)
    lke0_fentanyl <- log(0.569)
    label("Fentanyl effect-site equilibration rate constant keof (1/min)") # Table 1 'keo for fentanyl' = 0.569 (14.6%); THETA(18)
    lec50_fentanyl <- log(2.30)
    label("Fentanyl effect-site EC50 (ng/mL)") # Table 1 'EC50 for fentanyl' = 2.30 ng/mL (10.3%); THETA(19)
    interaction_remimazolam_fentanyl <- -2.20
    label("Minto interaction coefficient on the normalised potency U50 (unitless)") # Table 1 'Beta U parameter' = -2.20 (10.4%); THETA(20)

    # ---------------------------------------------------------------------
    # Drug effects on the transition logits (Eq. 2 with Hill = 1), Table 1.
    # One Emax raises every downward logit; one lowers every upward logit.
    # ---------------------------------------------------------------------
    emax_trdown <- 11.6
    label("Maximum drug effect on every downward-transition logit (unitless)") # Table 1 'Emax for remimazolam, downward transitions' = 11.6 (2.4%); THETA(2)
    emax_trup <- 5.12
    label("Maximum drug effect subtracted from every upward-transition logit (unitless)") # Table 1 'Emax for remimazolam, upward transitions' = 5.12 (4.1%); THETA(21)

    # ---------------------------------------------------------------------
    # Transition-logit intercepts (log relative probability of moving from
    # the first-named state to the second versus staying), Table 1 G<from><to>
    # with RCMOAA 4 = awake (not sedated), 3 = light, 2 = moderate, 1 = deep,
    # 6 = rescue.
    # ---------------------------------------------------------------------
    logit_tr_awake_deep <- -9.21
    label("Logit intercept, not sedated to deep, G41 (unitless)") # Table 1 G41 = -9.21 (2.6%); THETA(4)
    logit_tr_awake_moderate <- -8.03
    label("Logit intercept, not sedated to moderate, G42 (unitless)") # Table 1 G42 = -8.03 (2.7%); THETA(5)
    logit_tr_awake_light <- -7.24
    label("Logit intercept, not sedated to light, G43 (unitless)") # Table 1 G43 = -7.24 (2.9%); THETA(6)
    logit_tr_awake_rescue <- -6.01
    label("Logit intercept, not sedated to rescue, G46 (unitless)") # Table 1 G46 = -6.01 (3.4%); THETA(7)
    logit_tr_light_deep <- -8.49
    label("Logit intercept, light to deep, G31 (unitless)") # Table 1 G31 = -8.49 (2.6%); THETA(8)
    logit_tr_light_moderate <- -6.72
    label("Logit intercept, light to moderate, G32 (unitless)") # Table 1 G32 = -6.72 (3.2%); THETA(9)
    logit_tr_light_awake <- -0.224
    label("Logit intercept, light to not sedated, G34 (unitless)") # Table 1 G34 = -0.224 (-40.5%); THETA(10)
    logit_tr_light_rescue <- -5.37
    label("Logit intercept, light to rescue, G36 (unitless)") # Table 1 G36 = -5.37 (-3.2%); THETA(11)
    logit_tr_moderate_deep <- -9.19
    label("Logit intercept, moderate to deep, G21 (unitless)") # Table 1 G21 = -9.19 (-2.4%); THETA(12)
    logit_tr_moderate_light <- 1.09
    label("Logit intercept, moderate to light, G23 (unitless)") # Table 1 G23 = 1.09 (10.6%); THETA(13)
    logit_tr_moderate_awake <- -1.64
    label("Logit intercept, moderate to not sedated, G24 (unitless)") # Table 1 G24 = -1.64 (-8.7%); THETA(14)
    logit_tr_deep_moderate <- 1.21
    label("Logit intercept, deep to moderate, G12 (unitless)") # Table 1 G12 = 1.21 (10.9%); THETA(15)
    logit_tr_deep_light <- 0.218
    label("Logit intercept, deep to light, G13 (unitless)") # Table 1 G13 = 0.218 (67.3%); THETA(16)
    logit_tr_deep_awake <- -2.33
    label("Logit intercept, deep to not sedated, G14 (unitless)") # Table 1 G14 = -2.33 (14.5%); THETA(17)

    # Rescue from moderate and deep sedation: fixed empirical probabilities
    # outside the multinomial logit (Figure S1 'P26 = 9/7823 ;fixed
    # probability based on the observations', 'P16 = 1/2438').
    prob_transition_moderate_rescue <- fixed(9 / 7823)
    label("Probability of moving from moderate sedation to rescue per scoring (fraction)") # Figure S1 'P26 = 9/7823'
    prob_transition_deep_rescue <- fixed(1 / 2438)
    label("Probability of moving from deep sedation to rescue per scoring (fraction)") # Figure S1 'P16 = 1/2438'

    # Covariate effects on the transition logits.
    cov_age_logit_trup <- -1.19
    label("Slope of (AGE - 54)/54 on every upward-transition logit (unitless)") # Table 1 'Slope of age effect on upward transitions' = -1.19 (8%); THETA(23); Figure S1 'AGEEFF = SLOPE*(AGE-54)/54'
    cov_placebo_logit_trrescue <- 2.81
    label("Placebo shift on the rescue logits from not sedated and light sedation (unitless)") # Table 1 'Placebo dropout' = 2.81 (7.1%); THETA(22)

    # ---------------------------------------------------------------------
    # Between-subject variability.
    # Remimazolam PK block carried fixed from modellib('Zhou_2021_remimazolam')
    # (Table 2 of that paper; omega^2 = log(1 + CV^2)).
    # ---------------------------------------------------------------------
    etalcl + etalq2 + etalvp2 ~ fixed(c(
      0.0511122,
      0.0909497, 0.622210,
      0.0822611, 0.469657, 0.437662
    )) # Zhou_2021_remimazolam Table 2: CL 22.9%, Q3 92.9%, V3 74.1%; correlations 0.51, 0.55, 0.9
    etalvc ~ fixed(0.322583) # Zhou_2021_remimazolam Table 2: V1 61.7%
    etalvp ~ fixed(0.0596868) # Zhou_2021_remimazolam Table 2: V2 24.8%

    # PD, Table 1. keo and EC50 are exponential etas printed as CV% and
    # converted with omega^2 = log(1 + CV^2) as in the PK layer. The two
    # transition etas are additive on the logit scale and printed as SDs
    # ('+/-0.453', '+/-0.594'), so omega^2 = SD^2.
    etalke0 ~ 0.127006 # Table 1 'IIV on keo remimazolam' = 36.8% CV; log(1 + 0.368^2)
    etalec50 ~ 0.117435 # Table 1 'IIV on EC50 for remimazolam' = 35.3% CV; log(1 + 0.353^2)
    etalogit_trdown ~ 0.205209 # Table 1 'IIV on downward transitions' = 0.453 (SD); 0.453^2
    etalogit_trup ~ 0.352836 # Table 1 'IIV on upward transitions' = 0.594 (SD); 0.594^2
  })

  model({
    # Remimazolam PK (modellib('Zhou_2021_remimazolam')); amounts in mg and
    # volumes in L, so central / vc is mg/L = ug/mL, the unit of the EC50.
    # The PopPK switch that withholds the V1 eta in studies without early
    # sampling is an estimation device and is not carried.
    cov_cl <- exp(cov_sexf_cl * SEXF + cov_race_black_cl * RACE_BLACK)
    as_cl <- (WT / 70)^cov_wt_cl_q
    as_v <- (WT / 70)^cov_wt_vc_vp * exp(cov_race_black_vc_vp * RACE_BLACK)
    cl <- exp(lcl + etalcl) * as_cl * cov_cl
    vc <- exp(lvc + etalvc) * as_v
    q <- exp(lq) * as_cl
    vp <- exp(lvp + etalvp) * as_v
    q2 <- exp(lq2 + etalq2) * as_cl
    vp2 <- exp(lvp2 + etalvp2) * as_v
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    k13 <- q2 / vc
    k31 <- q2 / vp2

    # Fentanyl PK (Scott and Stanski); amounts in ug, so central / vc is
    # ug/L = ng/mL, the unit of the fentanyl EC50.
    cl_fentanyl <- exp(lcl_fentanyl)
    vc_fentanyl <- exp(lvc_fentanyl)
    vp_fentanyl <- exp(lvp_fentanyl)
    vp2_fentanyl <- exp(lvp2_fentanyl)
    q_fentanyl <- exp(lq_fentanyl)
    q2_fentanyl <- exp(lq2_fentanyl)
    kel_fentanyl <- cl_fentanyl / vc_fentanyl
    k12_fentanyl <- q_fentanyl / vc_fentanyl
    k21_fentanyl <- q_fentanyl / vp_fentanyl
    k13_fentanyl <- q2_fentanyl / vc_fentanyl
    k31_fentanyl <- q2_fentanyl / vp2_fentanyl

    # keo with the BMI and procedure-type ratios (Figure S1 KEO).
    bmi_gt25 <- 0
    if (BMI > 25) bmi_gt25 <- 1
    ke0 <- exp(lke0 + etalke0 + cov_bmi_gt25_ke0 * bmi_gt25 +
      cov_procedure_colonoscopy_ke0 * PROCEDURE_COLONOSCOPY +
      cov_procedure_bronchoscopy_ke0 * PROCEDURE_BRONCHOSCOPY)
    ke0_fentanyl <- exp(lke0_fentanyl)

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1 -
      k13 * central + k31 * peripheral2
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(peripheral2) <- k13 * central - k31 * peripheral2
    d/dt(central_fentanyl) <- -kel_fentanyl * central_fentanyl -
      k12_fentanyl * central_fentanyl + k21_fentanyl * peripheral1_fentanyl -
      k13_fentanyl * central_fentanyl + k31_fentanyl * peripheral2_fentanyl
    d/dt(peripheral1_fentanyl) <- k12_fentanyl * central_fentanyl -
      k21_fentanyl * peripheral1_fentanyl
    d/dt(peripheral2_fentanyl) <- k13_fentanyl * central_fentanyl -
      k31_fentanyl * peripheral2_fentanyl

    Cc <- central / vc
    Cc_fentanyl <- central_fentanyl / vc_fentanyl

    # Effect-site concentrations (Figure S1 DADT(4), DADT(5)).
    d/dt(effect) <- ke0 * (Cc - effect)
    d/dt(effect_fentanyl) <- ke0_fentanyl * (Cc_fentanyl - effect_fentanyl)

    # Minto response surface (Figure S1 $ERROR): Q is the remimazolam share
    # of the summed normalised concentrations, 0 without remimazolam.
    ec50 <- exp(lec50 + etalec50)
    ec50_fentanyl <- exp(lec50_fentanyl)
    u_remimazolam <- effect / ec50
    u_fentanyl <- effect_fentanyl / ec50_fentanyl
    q_remimazolam <- 0
    if (u_remimazolam > 0) q_remimazolam <- u_remimazolam / (u_remimazolam + u_fentanyl)
    u50 <- 1 - interaction_remimazolam_fentanyl * q_remimazolam + interaction_remimazolam_fentanyl * q_remimazolam^2
    u_combined <- (u_remimazolam + u_fentanyl) / u50

    # Emax drug terms with Hill = 1 (Figure S1 PD1, PD2).
    eff_down <- emax_trdown * u_combined / (1 + u_combined)
    eff_up <- emax_trup * u_combined / (1 + u_combined)

    # Age on upward transitions (Figure S1 AGEEFF).
    age_up <- cov_age_logit_trup * (AGE - 54) / 54

    # Transition logits (Figure S1 G41 ... G14). The source gates each
    # transition eta by a per-subject flag for whether that transition was
    # observed (ID43, ID32, ...); the flags are an estimation device and the
    # etas apply to every subject here.
    g_awake_deep <- logit_tr_awake_deep + eff_down
    g_awake_moderate <- logit_tr_awake_moderate + eff_down
    g_awake_light <- logit_tr_awake_light + etalogit_trdown + eff_down
    g_awake_rescue <- logit_tr_awake_rescue + cov_placebo_logit_trrescue * PLACEBO
    g_light_deep <- logit_tr_light_deep + eff_down
    g_light_moderate <- logit_tr_light_moderate + etalogit_trdown + eff_down
    g_light_awake <- logit_tr_light_awake + etalogit_trup - eff_up + age_up
    g_light_rescue <- logit_tr_light_rescue + cov_placebo_logit_trrescue * PLACEBO
    g_moderate_deep <- logit_tr_moderate_deep + etalogit_trdown + eff_down
    g_moderate_light <- logit_tr_moderate_light + etalogit_trup - eff_up + age_up
    g_moderate_awake <- logit_tr_moderate_awake + etalogit_trup - eff_up + age_up
    g_deep_moderate <- logit_tr_deep_moderate + etalogit_trup - eff_up + age_up
    g_deep_light <- logit_tr_deep_light - eff_up + age_up
    g_deep_awake <- logit_tr_deep_awake - eff_up + age_up

    # Transition probabilities per scoring (Figure S1 P44 ... P16).
    p_tr_awake_awake <- 1 / (1 + exp(g_awake_deep) + exp(g_awake_moderate) +
      exp(g_awake_light) + exp(g_awake_rescue))
    p_tr_awake_deep <- exp(g_awake_deep) * p_tr_awake_awake
    p_tr_awake_moderate <- exp(g_awake_moderate) * p_tr_awake_awake
    p_tr_awake_light <- exp(g_awake_light) * p_tr_awake_awake
    p_tr_awake_rescue <- exp(g_awake_rescue) * p_tr_awake_awake

    p_tr_light_light <- 1 / (1 + exp(g_light_deep) + exp(g_light_moderate) +
      exp(g_light_awake) + exp(g_light_rescue))
    p_tr_light_deep <- exp(g_light_deep) * p_tr_light_light
    p_tr_light_moderate <- exp(g_light_moderate) * p_tr_light_light
    p_tr_light_awake <- exp(g_light_awake) * p_tr_light_light
    p_tr_light_rescue <- exp(g_light_rescue) * p_tr_light_light

    p_tr_moderate_moderate <- 1 / (1 + exp(g_moderate_deep) +
      exp(g_moderate_light) + exp(g_moderate_awake))
    p_tr_moderate_deep <- exp(g_moderate_deep) * p_tr_moderate_moderate
    p_tr_moderate_light <- exp(g_moderate_light) * p_tr_moderate_moderate
    p_tr_moderate_awake <- exp(g_moderate_awake) * p_tr_moderate_moderate

    p_tr_deep_deep <- 1 / (1 + exp(g_deep_moderate) + exp(g_deep_light) +
      exp(g_deep_awake))
    p_tr_deep_moderate <- exp(g_deep_moderate) * p_tr_deep_deep
    p_tr_deep_light <- exp(g_deep_light) * p_tr_deep_deep
    p_tr_deep_awake <- exp(g_deep_awake) * p_tr_deep_deep

    # Probabilities of the current category given the previous state PDV.
    # Rows 2 and 1 of the source sum to 1 plus the fixed rescue probability
    # (P26 and P16 sit outside the softmax); they are normalised so that the
    # five categories sum to 1.
    norm_moderate <- 1 + prob_transition_moderate_rescue
    norm_deep <- 1 + prob_transition_deep_rescue
    prob_rcmoaa_deep <- p_tr_awake_deep
    prob_rcmoaa_moderate <- p_tr_awake_moderate
    prob_rcmoaa_light <- p_tr_awake_light
    prob_rcmoaa_awake <- p_tr_awake_awake
    prob_rcmoaa_rescue <- p_tr_awake_rescue
    if (PDV == 3) {
      prob_rcmoaa_deep <- p_tr_light_deep
      prob_rcmoaa_moderate <- p_tr_light_moderate
      prob_rcmoaa_light <- p_tr_light_light
      prob_rcmoaa_awake <- p_tr_light_awake
      prob_rcmoaa_rescue <- p_tr_light_rescue
    }
    if (PDV == 2) {
      prob_rcmoaa_deep <- p_tr_moderate_deep / norm_moderate
      prob_rcmoaa_moderate <- p_tr_moderate_moderate / norm_moderate
      prob_rcmoaa_light <- p_tr_moderate_light / norm_moderate
      prob_rcmoaa_awake <- p_tr_moderate_awake / norm_moderate
      prob_rcmoaa_rescue <- prob_transition_moderate_rescue / norm_moderate
    }
    if (PDV == 1) {
      prob_rcmoaa_deep <- p_tr_deep_deep / norm_deep
      prob_rcmoaa_moderate <- p_tr_deep_moderate / norm_deep
      prob_rcmoaa_light <- p_tr_deep_light / norm_deep
      prob_rcmoaa_awake <- p_tr_deep_awake / norm_deep
      prob_rcmoaa_rescue <- prob_transition_deep_rescue / norm_deep
    }

    # Ordinal endpoint: category k = 1..4 is RCMOAA k (deep, moderate,
    # light, not sedated); category 5, the remainder, is rescue (RCMOAA 6).
    # A dataset coding rescue as 6 must recode it to 5 before fitting.
    rcmoaa ~ c(prob_rcmoaa_deep, prob_rcmoaa_moderate, prob_rcmoaa_light, prob_rcmoaa_awake)
  })
}
