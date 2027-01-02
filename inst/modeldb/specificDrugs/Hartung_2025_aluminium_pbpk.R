Hartung_2025_aluminium_pbpk <- function() {
  description <- paste(
    "PBTK (whole-body, Monolix/mlxR). Physiologically based toxicokinetic",
    "model for aluminium (Al) in rats and humans (Hartung et al. 2025, Arch",
    "Toxicol), extending Hethey et al. 2021. One joint cross-species model:",
    "SPECIES_RAT = 0 selects human dynamic physiology (age- and sex-dependent",
    "organ growth from term newborn to adult, maturating renal function and",
    "calcium-linked bone turnover), SPECIES_RAT = 1 selects static Fischer-344",
    "rat physiology. Twelve compartments: two blood Al species (blood_cit =",
    "excess citrate, blood_mix = equilibrium of Al salts) with first-order",
    "citrate-to-mix conversion; an oral depot and a per-kg body-weight food",
    "depot; perfusion/retention-limited liver, spleen, muscle, bone, brain,",
    "kidney and rest-of-body (other) tissues; and a urine elimination state.",
    "Bone uptake/release are tied to calcium deposition/release (O'Flaherty /",
    "Hartung 2024); renal clearance of each Al species is a GFR x filtered-",
    "fraction well-stirred clearance with maturating (Rhodin 2009) human GFR.",
    "Dosing routes: i.v. Al chloride / parenteral nutrition (into blood_mix),",
    "i.v. Al citrate (into blood_cit), oral Al salts / antacids (into depot),",
    "continuous dietary intake per kg BW (into depot_food), and zero-order",
    "s.c./i.m. adjuvant release (into blood_cit, duration selected by the",
    "FORM_AL_* indicators). Intended for typical-value and stochastic",
    "simulation of Al exposure from food, drinking water, parenteral",
    "nutrition and Al-adjuvanted products; not a classical plasma-PK model."
  )
  reference <- paste(
    "Hartung N, Wangorsch G, Huisinga W, Weisser K. Extension and validation",
    "of a physiologically based toxicokinetic model for risk assessment of",
    "aluminium exposure in humans. Arch Toxicol. 2025;99(6):2379-2395.",
    "doi:10.1007/s00204-025-04031-1. Model structure and parameter estimates",
    "from the authors' code supplement (Zenodo doi:10.5281/zenodo.14710873,",
    "R package alpbtk 0.1.0: MLXTRAN model new_al_pk_018_dynamic.txt and",
    "Monolix run041 population estimates).",
    sep = " "
  )
  vignette <- "Hartung_2025_aluminium_pbtk"
  units <- list(time = "h", dosing = "ug", concentration = "ug/L")

  # Twelve ODE states hold Al AMOUNTS in ug (matching units$dosing = "ug").
  # Concentrations are derived in model() by dividing by the (time-varying)
  # organ volume: plasma/blood in ug/L, soft tissues in ug/g wet weight
  # (amount / (V[L] * 1000 g/L)), bone in ug/g wet weight
  # (amount / (Vbon[L] * Dbon[kg/L] * 1000)). analyte/specimen proposed from
  # the model description; verified = TRUE where traced to the MLXTRAN source.
  compartmentData <- list(
    blood_cit = list(analyte = "aluminium", units = "ug", specimen = "whole blood", verified = TRUE),
    blood_mix = list(analyte = "aluminium", units = "ug", specimen = "whole blood", verified = TRUE),
    depot = list(analyte = "aluminium", units = "ug", specimen = "administration site", verified = TRUE),
    depot_food = list(analyte = "aluminium", units = "ug", specimen = "administration site", verified = TRUE),
    liver = list(analyte = "aluminium", units = "ug", specimen = "tissue", verified = TRUE),
    spleen = list(analyte = "aluminium", units = "ug", specimen = "tissue", verified = TRUE),
    muscle = list(analyte = "aluminium", units = "ug", specimen = "tissue", verified = TRUE),
    bone = list(analyte = "aluminium", units = "ug", specimen = "tissue", verified = TRUE),
    brain = list(analyte = "aluminium", units = "ug", specimen = "tissue", verified = TRUE),
    kidney = list(analyte = "aluminium", units = "ug", specimen = "tissue", verified = TRUE),
    other = list(analyte = "aluminium", units = "ug", specimen = "tissue", verified = TRUE),
    urine = list(analyte = "aluminium", units = "ug", specimen = "urine", verified = TRUE)
  )

  # blood_cit, blood_mix, depot_food and the organ states are paper-specific
  # PBTK states (not canonical popPK compartments); depot/liver/kidney/urine
  # are canonical.
  paper_specific_compartments <- c(
    "blood_cit",
    "blood_mix",
    "depot_food",
    "spleen",
    "muscle",
    "bone",
    "brain",
    "other"
  )
  paper_specific_parameters <- c(
    "lf_baseline_newborn",
    "lsf_gfr_human",
    "lsf_gfr_rat",
    "lgut2blo",
    "lk_cit2_mix",
    "logitf_uptake_brain",
    "logitf_uptake_liver_spleen_kidney",
    "logitf_uptake_muscle",
    "lsf_dur_adjuvant",
    "ltk0_im_ah",
    "ltk0_im_ap",
    "ltk0_sc_ah",
    "ltk0_sc_ahsitu",
    "lratio_al_ca_blo2bon",
    "lratio_al_ca_bon2blo"
  )

  # Compartments that receive doses (set via the event-table cmt column):
  # blood_mix (i.v. Al chloride / parenteral nutrition), blood_cit (i.v. Al
  # citrate and zero-order s.c./i.m. adjuvant release), depot (oral Al salts /
  # antacids) and depot_food (continuous per-kg-BW dietary intake).
  dosing <- c("blood_mix", "blood_cit", "depot", "depot_food")

  covariateData <- list(
    SPECIES_RAT = list(
      description = "Species indicator: 1 = laboratory rat, 0 = human (reference)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (human)",
      notes = paste(
        "Selects the physiology set in model(): 0 = human dynamic physiology",
        "(ICRP 2002 age/sex organ growth + Rhodin 2009 GFR maturation +",
        "O'Flaherty/Hartung 2024 calcium-linked bone turnover), 1 = static",
        "Fischer-344 rat physiology (Brown 1997 / Hethey 2021, O'Flaherty 1991",
        "bone calcium). Translates the MLXTRAN SPECIES regressor (0 = rat,",
        "1 = human) via SPECIES_RAT = 1 - SPECIES."
      ),
      source_name = "SPECIES"
    ),
    AGE = list(
      description = "Baseline age at first dose (time 0)",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Human only. Drives the time-varying physiology, which is interpolated",
        "at the current age = AGE + t/8766 (t in hours). Also enters the human",
        "GFR maturation through post-menstrual age PMA = t + (0.77 + AGE) years.",
        "Ignored when SPECIES_RAT = 1."
      ),
      source_name = "AGE"
    ),
    SEXF = list(
      description = "Sex indicator: 1 = female, 0 = male",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = paste(
        "Human only. Selects the sex-specific ICRP physiology nodes and the",
        "sex-specific O'Flaherty calcium-kinetics coefficients. Rats are",
        "modelled as male (Hethey 2021)."
      ),
      source_name = "sex"
    ),
    WT = list(
      description = "Body weight (rat reference weight selector)",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Rat only. The paper assigned each rat study the nearer Hethey 2021",
        "reference rat of 0.25 kg or 0.475 kg; in model() WT < 0.3625 kg",
        "selects the 250 g Fischer-344 physiology and otherwise the 475 g one",
        "(both full static organ-volume/blood-flow/bone-calcium sets). Human",
        "body weight is not taken from WT -- it is interpolated from AGE/SEX."
      ),
      source_name = "BW"
    ),
    NEWBORN_AL_BL = list(
      description = "Healthy-newborn baseline Al tissue burden switch: 1 = initialise tissues at the newborn baseline, 0 = start empty",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no baseline)",
      notes = paste(
        "Human from-birth simulations set this to 1 so blood and tissues start",
        "at the literature healthy-newborn Al burden (Hartung 2025 Sect. S6.1),",
        "with a shared correlated log-normal inter-individual factor (SD 0.6;",
        "MLXTRAN BLMETHOD = 2). zeroRe() recovers the deterministic typical",
        "baseline (BLMETHOD = 1). 26Al tracer, rat and adult parenteral-",
        "nutrition simulations set it to 0 (BLMETHOD = 0). Presumes AGE = 0.",
        "The paper's rejected uncorrelated-organ variant (BLMETHOD = 3) is not",
        "represented."
      ),
      source_name = "BLMETHOD"
    ),
    FORM_AL_IM_AH = list(
      description = "Adjuvant formulation indicator: intramuscular Al hydroxide",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (s.c. Al hydroxide; Tk0 = 9652.51 h)",
      notes = paste(
        "Selects the zero-order release duration Tk0 of an s.c./i.m. aluminium",
        "adjuvant dose into blood_cit. 1 = i.m. Al hydroxide, Tk0 = 8620.69 h",
        "(absorption rate 0.002784/day). Mutually exclusive with",
        "FORM_AL_SC_AHSITU and FORM_AL_IM_AP; all three = 0 selects the",
        "reference s.c. Al hydroxide gel (Tk0 = 9652.51 h, 0.0024864/day)."
      ),
      source_name = "adjuvant formulation"
    ),
    FORM_AL_SC_AHSITU = list(
      description = "Adjuvant formulation indicator: subcutaneous Al hydroxide prepared in situ",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (s.c. Al hydroxide; Tk0 = 9652.51 h)",
      notes = paste(
        "1 = s.c. Al hydroxide in situ, Tk0 = 2912.904 h (absorption rate",
        "0.0082392/day). Mutually exclusive with the other FORM_AL_* indicators."
      ),
      source_name = "adjuvant formulation"
    ),
    FORM_AL_IM_AP = list(
      description = "Adjuvant formulation indicator: intramuscular Al phosphate",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (s.c. Al hydroxide; Tk0 = 9652.51 h)",
      notes = paste(
        "1 = i.m. Al phosphate, Tk0 = 2185.792 h (absorption rate 0.01098/day).",
        "Mutually exclusive with the other FORM_AL_* indicators."
      ),
      source_name = "adjuvant formulation"
    )
  )

  population <- list(
    species = "human + rat (Fischer-344)",
    n_subjects = NA_integer_,
    n_studies = NA_integer_,
    age_range = "term newborn to adult (human); 250-475 g (rat)",
    weight_range = "ICRP 2002 reference weights (human); 0.25 or 0.475 kg (rat)",
    sex_female_pct = NA_real_,
    disease_state = paste(
      "Toxicokinetic model for environmental / medicinal aluminium exposure in",
      "healthy rats and humans (children and adults). Parameters estimated on a",
      "pooled 26Al tracer database (Weisser 2017, Hethey 2021) of rat and adult-",
      "human single-dose i.v. and oral studies; validated against 27Al food,",
      "parenteral-nutrition, adjuvant and whole-body-retention data."
    ),
    dose_range = paste(
      "Reference dietary Al 0.1-0.8 mg/kg BW/week (EFSA 2008); parenteral",
      "nutrition microgram-per-day infusions; Al-adjuvant products (milligram",
      "Al); 26Al tracer microdoses."
    ),
    regions = "Germany (BfR); literature studies from multiple regions",
    notes = paste(
      "Fit in Monolix (mlxR simulation); run041 final estimates. Residual error",
      "is additive on the natural-log of each predicted amount (constant error",
      "model), encoded here as log-normal (lnorm) error on the derived",
      "concentration, which carries the same log-scale SD. The nine outputs",
      "(plasma, whole blood, liver, spleen, muscle, bone, brain, kidney and",
      "cumulative urine) were fit simultaneously."
    )
  )

  ini({
    # ===== Structural parameters (Hartung 2025 code supplement, Monolix =====
    # run041 populationParameters.txt; MLXTRAN new_al_pk_018_dynamic.txt). =====
    # Log-normally distributed parameters are entered on the log scale; the two
    # ultrafiltrable-fraction and fixed physiological parameters are constants
    # in model(). Fixed-effect typical values held in Monolix are wrapped in
    # fixed(); IIV variances are omega^2 from the same file.

    lgut2blo <- log(2.81752510029737)
    label("Log first-order oral absorption rate constant gut2blo (1/h)")   # run041 gut2blo_pop = 2.8175 (logNormal)
    lpc_liver_spleen_kidney <- fixed(log(75593.7787374092))
    label("Log tissue:blood partition coefficient, liver/spleen/kidney Klsk (unitless)")   # run041 Klsk_pop = 75593.78 (logNormal, no IIV)
    lpc_muscle <- fixed(log(110.192303817762))
    label("Log tissue:blood partition coefficient, muscle Kmus (unitless)")   # run041 Kmus_pop = 110.19 (logNormal, no IIV)
    lpc_other <- fixed(log(0.549733987600164))
    label("Log tissue:blood partition coefficient, rest of body Krob (unitless)")   # run041 Krob_pop = 0.5497 (logNormal, no IIV)
    lk_cit2_mix <- fixed(log(0.0308563980400948))
    label("Log citrate-to-mix conversion rate constant kCit2Mix (1/h)")   # run041 kCit2Mix_pop = 0.030856 (logNormal, no IIV)
    lratio_al_ca_blo2bon <- log(0.565918930604242)
    label("Log Al:Ca bone-uptake proportionality factor alpha (unitless)")   # run041 alpha_pop = 0.56592 (logNormal)
    lratio_al_ca_bon2blo <- fixed(log(1))
    label("Log Al:Ca bone-release proportionality factor beta (unitless)")   # run041 beta_pop = 1 FIXED (logNormal, random effect only)
    lsf_gfr_human <- fixed(log(1))
    label("Log human GFR scaling factor GFRH (unitless)")   # run041 GFRH_pop = 1 FIXED (logNormal)
    lsf_gfr_rat <- fixed(log(1))
    label("Log rat GFR scaling factor GFRR (unitless)")   # run041 GFRR_pop = 1 FIXED (logNormal)

    # logit-normally distributed fractional parameters (entered as logit of the
    # typical value): oral bioavailability F and the tissue intrusion
    # coefficients I* (each a fraction in (0,1)).
    logitfdepot <- log(0.00168085911176405 / (1 - 0.00168085911176405))
    label("Logit oral bioavailability F (fraction)")   # run041 F_pop = 0.0016809 = 0.168% (logitNormal)
    logitf_uptake_liver_spleen_kidney <- log(0.00108623573916793 / (1 - 0.00108623573916793))
    label("Logit intrusion coefficient, liver/spleen/kidney Ilsk (fraction)")   # run041 Ilsk_pop = 0.0010862 (logitNormal)
    logitf_uptake_muscle <- fixed(log(0.0113184063348649 / (1 - 0.0113184063348649)))
    label("Logit intrusion coefficient, muscle Imus (fraction)")   # run041 Imus_pop = 0.011318 (logitNormal, no IIV)
    logitf_uptake_brain <- fixed(log(1.84862993420365e-5 / (1 - 1.84862993420365e-5)))
    label("Logit intrusion coefficient, brain Ibra (fraction)")   # run041 Ibra_pop = 1.8486e-5 (logitNormal, no IIV)

    # ===== Aluminium-adjuvant zero-order release durations Tk0 (h) =====
    # MLXTRAN new_al_pk_018_dynamic.txt lines 35-38; each logNormal SD 0.5.
    # A single shared log-normal IIV (etalTk0) is applied to whichever duration
    # the FORM_AL_* indicators select (one adjuvant is active per subject).
    ltk0_sc_ah <- fixed(log(9652.51))
    label("Log zero-order release duration, s.c. Al hydroxide (h)")   # MLXTRAN Tk0_sc_AH = 9652.51 h (k_abs 0.0024864/day)
    ltk0_im_ah <- fixed(log(8620.69))
    label("Log zero-order release duration, i.m. Al hydroxide (h)")   # MLXTRAN Tk0_im_AH = 8620.69 h (k_abs 0.002784/day)
    ltk0_sc_ahsitu <- fixed(log(2912.904))
    label("Log zero-order release duration, s.c. Al hydroxide in situ (h)")   # MLXTRAN Tk0_sc_AHsitu = 2912.904 h (k_abs 0.0082392/day)
    ltk0_im_ap <- fixed(log(2185.792))
    label("Log zero-order release duration, i.m. Al phosphate (h)")   # MLXTRAN Tk0_im_AP = 2185.792 h (k_abs 0.01098/day)

    # Unit multipliers (typical value 1, fixed) carrying the newborn-baseline
    # and adjuvant-duration log-normal IIV so each eta pairs with a parameter.
    lf_baseline_newborn <- fixed(log(1))
    label("Log newborn-baseline multiplier (unitless)")   # MLXTRAN Mix0iiv typical = 1
    lsf_dur_adjuvant <- fixed(log(1))
    label("Log adjuvant zero-order duration multiplier (unitless)")   # MLXTRAN Tk0_* typical IIV multiplier

    # ===== Inter-individual variability (variances = omega^2 from run041) =====
    etalgut2blo ~ 6.0820   # omega_gut2blo = 2.46617 (SD, logNormal)
    etalogitfdepot ~ 0.96785   # omega_F = 0.983794 (SD on logit scale)
    etalogitf_uptake_liver_spleen_kidney ~ 1.84483   # omega_Ilsk = 1.358244 (SD on logit scale)
    etalratio_al_ca_blo2bon ~ 0.77913   # omega_alpha = 0.882682 (SD, logNormal)
    etalratio_al_ca_bon2blo ~ 0.20744   # omega_beta = 0.455459 (SD, logNormal)
    etalsf_gfr_human ~ 0.18998   # omega_GFRH = 0.435868 (SD, logNormal)
    etalsf_gfr_rat ~ 0.74651   # omega_GFRR = 0.864010 (SD, logNormal)
    etalf_baseline_newborn ~ 0.36   # correlated newborn-baseline factor, SD 0.6 (MLXTRAN Mix0iiv)
    etalsf_dur_adjuvant ~ 0.25   # adjuvant zero-order duration, SD 0.5 (MLXTRAN Tk0_* iiv)

    # ===== Residual error: additive on log-predicted amount (constant error) =====
    # run041 a1..a9; encoded as log-normal error on each derived concentration
    # (same log-scale SD). Outputs y1..y9 = plasma, blood, liver, spleen,
    # muscle, bone, brain, kidney, urine.
    expSd_Cpla <- 0.635823657153089
    label("Log-scale residual SD, plasma (unitless)")   # run041 a1
    expSd_Cblo <- 0.652678888377122
    label("Log-scale residual SD, whole blood (unitless)")   # run041 a2
    expSd_Cliv <- 0.949122072865962
    label("Log-scale residual SD, liver (unitless)")   # run041 a3
    expSd_Cspl <- 0.762466886186432
    label("Log-scale residual SD, spleen (unitless)")   # run041 a4
    expSd_Cmus <- 2.17952604105072
    label("Log-scale residual SD, muscle (unitless)")   # run041 a5
    expSd_Cbon <- 0.750739461917171
    label("Log-scale residual SD, bone (unitless)")   # run041 a6
    expSd_Cbra <- 0.850973002575046
    label("Log-scale residual SD, brain (unitless)")   # run041 a7
    expSd_Ckid <- 1.03080513485038
    label("Log-scale residual SD, kidney (unitless)")   # run041 a8
    expSd_Auri <- 0.359367563468536
    label("Log-scale residual SD, urine (unitless)")   # run041 a9
  })

  model({
    # ======================================================================
    # Current age (years). Model time t is in hours; years(1) = 24*365.25 =
    # 8766 h. Physiology is interpolated at the current age for humans.
    # ======================================================================
    agey <- AGE + t / 8766

    # Clamped segment lengths for 6-node piecewise-linear ICRP interpolation
    # at nodes 0, 1, 5, 10, 15, 20 years (constant beyond 20 y).
    s01 <- min(max(agey, 0), 1) - 0
    s15 <- min(max(agey, 1), 5) - 1
    s510 <- min(max(agey, 5), 10) - 5
    s1015 <- min(max(agey, 10), 15) - 10
    s1520 <- min(max(agey, 15), 20) - 15

    # ---- Human physiology: male and female interpolations, blended by SEXF.
    # Node values transcribed from the Hartung 2025 code supplement
    # (alpbtk inst/extdata/physiology/icrp-male-ext.csv and
    # icrp-female-ext.csv); organ volumes V in L, blood flows Q in L/h, LBW is
    # the Janmahasatian lean body weight used for GFR, Dbon in kg/L.
    # Body weight (kg)
    BWm <- 3.5 + (10 - 3.5) * s01 + (19 - 10) * s15 / 4 + (32 - 19) * s510 / 5 + (56 - 32) * s1015 / 5 + (73 - 56) * s1520 / 5
    BWf <- 3.5 + (10 - 3.5) * s01 + (19 - 10) * s15 / 4 + (32 - 19) * s510 / 5 + (53 - 32) * s1015 / 5 + (60 - 53) * s1520 / 5
    BWh <- (1 - SEXF) * BWm + SEXF * BWf
    # Lean body weight (kg, Janmahasatian)
    LBWm <- 3.3844 + (8.8967 - 3.3844) * s01 + (17.3797 - 8.8967) * s15 / 4 + (28.7735 - 17.3797) * s510 / 5 + (47.1191 - 28.7735) * s1015 / 5 + (57.4926 - 47.1191) * s1520 / 5
    LBWf <- 2.6896 + (7.1284 - 2.6896) * s01 + (13.8882 - 7.1284) * s15 / 4 + (23.0311 - 13.8882) * s510 / 5 + (35.6823 - 23.0311) * s1015 / 5 + (38.9218 - 35.6823) * s1520 / 5
    LBWh <- (1 - SEXF) * LBWm + SEXF * LBWf
    # Hematocrit
    Hctm <- 0.3846 + (0.3846 - 0.3846) * s01 + (0.3846 - 0.3846) * s15 / 4 + (0.3846 - 0.3846) * s510 / 5 + (0.434 - 0.3846) * s1015 / 5 + (0.434 - 0.434) * s1520 / 5
    Hctf <- 0.3846
    Hcth <- (1 - SEXF) * Hctm + SEXF * Hctf
    # Liver volume (L)
    Vlivm <- 0.13 + (0.33 - 0.13) * s01 + (0.57 - 0.33) * s15 / 4 + (0.83 - 0.57) * s510 / 5 + (1.3 - 0.83) * s1015 / 5 + (1.8 - 1.3) * s1520 / 5
    Vlivf <- 0.13 + (0.33 - 0.13) * s01 + (0.57 - 0.33) * s15 / 4 + (0.83 - 0.57) * s510 / 5 + (1.3 - 0.83) * s1015 / 5 + (1.4 - 1.3) * s1520 / 5
    Vliv <- (1 - SEXF) * Vlivm + SEXF * Vlivf
    # Spleen volume (L)
    Vsplm <- 0.0095 + (0.029 - 0.0095) * s01 + (0.05 - 0.029) * s15 / 4 + (0.08 - 0.05) * s510 / 5 + (0.13 - 0.08) * s1015 / 5 + (0.15 - 0.13) * s1520 / 5
    Vsplf <- 0.0095 + (0.029 - 0.0095) * s01 + (0.05 - 0.029) * s15 / 4 + (0.08 - 0.05) * s510 / 5 + (0.13 - 0.08) * s1015 / 5 + (0.13 - 0.13) * s1520 / 5
    Vspl <- (1 - SEXF) * Vsplm + SEXF * Vsplf
    # Muscle volume (L)
    Vmusm <- 0.8 + (1.9 - 0.8) * s01 + (5.6 - 1.9) * s15 / 4 + (11 - 5.6) * s510 / 5 + (24 - 11) * s1015 / 5 + (29 - 24) * s1520 / 5
    Vmusf <- 0.8 + (1.9 - 0.8) * s01 + (5.6 - 1.9) * s15 / 4 + (11 - 5.6) * s510 / 5 + (17 - 11) * s1015 / 5 + (17.5 - 17) * s1520 / 5
    Vmus <- (1 - SEXF) * Vmusm + SEXF * Vmusf
    # Bone volume (L, cartilage-free skeleton incl. marrow)
    Vbonm <- 0.1777778 + (0.5869565 - 0.1777778) * s01 + (1.3455882 - 0.5869565) * s15 / 4 + (2.7462687 - 1.3455882) * s510 / 5 + (5.1984733 - 2.7462687) * s1015 / 5 + (7.0783133 - 5.1984733) * s1520 / 5
    Vbonf <- 0.1777778 + (0.5869565 - 0.1777778) * s01 + (1.3455882 - 0.5869565) * s15 / 4 + (2.7462687 - 1.3455882) * s510 / 5 + (4.778626 - 2.7462687) * s1015 / 5 + (5.1801802 - 4.778626) * s1520 / 5
    Vbon <- (1 - SEXF) * Vbonm + SEXF * Vbonf
    # Brain volume (L)
    Vbram <- 0.38 + (0.95 - 0.38) * s01 + (1.31 - 0.95) * s15 / 4 + (1.4 - 1.31) * s510 / 5 + (1.42 - 1.4) * s1015 / 5 + (1.45 - 1.42) * s1520 / 5
    Vbraf <- 0.38 + (0.95 - 0.38) * s01 + (1.18 - 0.95) * s15 / 4 + (1.22 - 1.18) * s510 / 5 + (1.3 - 1.22) * s1015 / 5 + (1.3 - 1.3) * s1520 / 5
    Vbra <- (1 - SEXF) * Vbram + SEXF * Vbraf
    # Kidney volume (L)
    Vkidm <- 0.025 + (0.07 - 0.025) * s01 + (0.11 - 0.07) * s15 / 4 + (0.18 - 0.11) * s510 / 5 + (0.25 - 0.18) * s1015 / 5 + (0.31 - 0.25) * s1520 / 5
    Vkidf <- 0.025 + (0.07 - 0.025) * s01 + (0.11 - 0.07) * s15 / 4 + (0.18 - 0.11) * s510 / 5 + (0.24 - 0.18) * s1015 / 5 + (0.275 - 0.24) * s1520 / 5
    Vkid <- (1 - SEXF) * Vkidm + SEXF * Vkidf
    # Blood volume (L)
    Vblom <- 0.27 + (0.5 - 0.27) * s01 + (1.4 - 0.5) * s15 / 4 + (2.4 - 1.4) * s510 / 5 + (4.5 - 2.4) * s1015 / 5 + (5.3 - 4.5) * s1520 / 5
    Vblof <- 0.27 + (0.5 - 0.27) * s01 + (1.4 - 0.5) * s15 / 4 + (2.4 - 1.4) * s510 / 5 + (3.3 - 2.4) * s1015 / 5 + (3.9 - 3.3) * s1520 / 5
    Vblo <- (1 - SEXF) * Vblom + SEXF * Vblof
    # Rest-of-body volume (L)
    Vrobm <- 1.6939222 + (5.6662435 - 1.6939222) * s01 + (8.4727118 - 5.6662435) * s15 / 4 + (12.9322313 - 8.4727118) * s510 / 5 + (18.4827267 - 12.9322313) * s1015 / 5 + (26.8197 - 18.4827267) * s1520 / 5
    Vrobf <- 1.6939222 + (5.6662435 - 1.6939222) * s01 + (8.6027118 - 5.6662435) * s15 / 4 + (13.1122313 - 8.6027118) * s510 / 5 + (24.744474 - 13.1122313) * s1015 / 5 + (30.2198198 - 24.744474) * s1520 / 5
    Vrob <- (1 - SEXF) * Vrobm + SEXF * Vrobf
    # Liver blood flow (L/h)
    Qlivm <- 13.4221 + (28.8409 - 13.4221) * s01 + (57.4926 - 28.8409) * s15 / 4 + (85.3123 - 57.4926) * s510 / 5 + (93.2379 - 85.3123) * s1015 / 5 + (99.45 - 93.2379) * s1520 / 5
    Qlivf <- 13.4221 + (28.8409 - 13.4221) * s01 + (57.4926 - 28.8409) * s15 / 4 + (85.3123 - 57.4926) * s510 / 5 + (107.0035 - 85.3123) * s1015 / 5 + (95.58 - 107.0035) * s1520 / 5
    Qliv <- (1 - SEXF) * Qlivm + SEXF * Qlivf
    # Spleen blood flow (L/h)
    Qsplm <- 1.6859 + (4.0169 - 1.6859) * s01 + (6.5826 - 4.0169) * s15 / 4 + (9.6889 - 6.5826) * s510 / 5 + (12.1247 - 9.6889) * s1015 / 5 + (11.7 - 12.1247) * s1520 / 5
    Qsplf <- 1.6859 + (4.0169 - 1.6859) * s01 + (6.5826 - 4.0169) * s15 / 4 + (9.6889 - 6.5826) * s510 / 5 + (13.3226 - 9.6889) * s1015 / 5 + (10.62 - 13.3226) * s1520 / 5
    Qspl <- (1 - SEXF) * Qsplm + SEXF * Qsplf
    # Muscle blood flow (L/h)
    Qmusm <- 2.9368 + (5.9041 - 2.9368) * s01 + (20.0832 - 5.9041) * s15 / 4 + (40.2007 - 20.0832) * s510 / 5 + (71.2268 - 40.2007) * s1015 / 5 + (66.3 - 71.2268) * s1520 / 5
    Qmusf <- 2.9368 + (5.9041 - 2.9368) * s01 + (20.0832 - 5.9041) * s15 / 4 + (40.2007 - 20.0832) * s510 / 5 + (49.7521 - 40.2007) * s1015 / 5 + (42.48 - 49.7521) * s1520 / 5
    Qmus <- (1 - SEXF) * Qmusm + SEXF * Qmusf
    # Bone blood flow (L/h)
    Qbonm <- 1.135 + (3.052 - 1.135) * s01 + (7.35 - 3.052) * s15 / 4 + (13.88 - 7.35) * s510 / 5 + (17.25 - 13.88) * s1015 / 5 + (17.55 - 17.25) * s1520 / 5
    Qbonf <- 1.135 + (3.052 - 1.135) * s01 + (7.35 - 3.052) * s15 / 4 + (13.88 - 7.35) * s510 / 5 + (17.68 - 13.88) * s1015 / 5 + (15.93 - 17.68) * s1520 / 5
    Qbon <- (1 - SEXF) * Qbonm + SEXF * Qbonf
    # Brain blood flow (L/h)
    Qbram <- 11.4 + (33.63 - 11.4) * s01 + (53.037 - 33.63) * s15 / 4 + (53.448 - 53.037) * s510 / 5 + (48.564 - 53.448) * s1015 / 5 + (46.8 - 48.564) * s1520 / 5
    Qbraf <- 11.4 + (33.63 - 11.4) * s01 + (53.037 - 33.63) * s15 / 4 + (53.448 - 53.037) * s510 / 5 + (44.46 - 53.448) * s1015 / 5 + (42.48 - 44.46) * s1520 / 5
    Qbra <- (1 - SEXF) * Qbram + SEXF * Qbraf
    # Kidney blood flow (L/h)
    Qkidm <- 5.4709 + (15.3185 - 5.4709) * s01 + (24.072 - 15.3185) * s15 / 4 + (39.3905 - 24.072) * s510 / 5 + (59.7581 - 39.3905) * s1015 / 5 + (74.1 - 59.7581) * s1520 / 5
    Qkidf <- 5.4709 + (15.3185 - 5.4709) * s01 + (24.072 - 15.3185) * s15 / 4 + (39.3905 - 24.072) * s510 / 5 + (52.5207 - 39.3905) * s1015 / 5 + (60.18 - 52.5207) * s1520 / 5
    Qkid <- (1 - SEXF) * Qkidm + SEXF * Qkidf
    # Rest-of-body blood flow (L/h)
    Qrobm <- 7.9494 + (18.2375 - 7.9494) * s01 + (35.3825 - 18.2375) * s15 / 4 + (58.084 - 35.3825) * s510 / 5 + (63.8385 - 58.084) * s1015 / 5 + (74.1 - 63.8385) * s1520 / 5
    Qrobf <- 7.9494 + (18.2375 - 7.9494) * s01 + (35.3825 - 18.2375) * s15 / 4 + (58.084 - 35.3825) * s510 / 5 + (81.2635 - 58.084) * s1015 / 5 + (86.73 - 81.2635) * s1520 / 5
    Qrob <- (1 - SEXF) * Qrobm + SEXF * Qrobf
    # Bone density (kg/L)
    Dbonm <- 1.35 + (1.38 - 1.35) * s01 + (1.36 - 1.38) * s15 / 4 + (1.34 - 1.36) * s510 / 5 + (1.31 - 1.34) * s1015 / 5 + (1.328 - 1.31) * s1520 / 5
    Dbonf <- 1.35 + (1.38 - 1.35) * s01 + (1.36 - 1.38) * s15 / 4 + (1.34 - 1.36) * s510 / 5 + (1.31 - 1.34) * s1015 / 5 + (1.332 - 1.31) * s1520 / 5
    Dbonh <- (1 - SEXF) * Dbonm + SEXF * Dbonf
    # Bone calcium weight fraction fCa (-)
    fCam <- 0.1166667 + (0.1234568 - 0.1166667) * s01 + (0.1311475 - 0.1234568) * s15 / 4 + (0.1250000 - 0.1311475) * s510 / 5 + (0.1218796 - 0.1250000) * s1015 / 5 + (0.1255319 - 0.1218796) * s1520 / 5
    fCaf <- 0.1166667 + (0.1234568 - 0.1166667) * s01 + (0.1311475 - 0.1234568) * s15 / 4 + (0.1250000 - 0.1311475) * s510 / 5 + (0.1214058 - 0.1250000) * s1015 / 5 + (0.1246377 - 0.1214058) * s1520 / 5
    fCah <- (1 - SEXF) * fCam + SEXF * fCaf

    # ---- Human calcium kinetics (closed form; O'Flaherty 1991/1993 body
    # weight and Ca mass, Hartung 2024 deposition/release). BW is the
    # O'Flaherty sex-specific body weight in kg; rates returned in kg/year and
    # converted to kg/h by /8766. C_CaBlo fixed to 2.5 mmol/L = 1.002e-4 kg/L.
    bwofm <- 3.5 + agey * 23 / (3 + agey) + 50 / (1 + 600 * exp(-0.475 * agey))
    bwoff <- 3.5 + agey * 22 / (3 + agey) + 34 / (1 + 600 * exp(-0.578 * agey))
    bwof <- (1 - SEXF) * bwofm + SEXF * bwoff
    # d(BW_OFlaherty)/d(age) [kg/year]
    dbwofm <- 69 / (3 + agey)^2 + 14250 * exp(-0.475 * agey) / (1 + 600 * exp(-0.475 * agey))^2
    dbwoff <- 66 / (3 + agey)^2 + 11791.2 * exp(-0.578 * agey) / (1 + 600 * exp(-0.578 * agey))^2
    dbwof <- (1 - SEXF) * dbwofm + SEXF * dbwoff
    CaMass <- 4.6e-3 * bwof^1.25   # kg (reduced O'Flaherty coefficient)
    CaNetRet <- 4.6e-3 * 1.25 * bwof^0.25 * dbwof   # kg/year
    fdepo_bl <- 0.1 + 2.6 / (1 + exp(0.35 * (agey - 10)))
    fdepo_diffm <- (agey / 16) * exp(-0.1 * (agey - 12)^2)
    fdepo_difff <- (agey / 25) * exp(-0.1 * (agey - 11)^2)
    fdepo_diff <- (1 - SEXF) * fdepo_diffm + SEXF * fdepo_difff
    CaDep_yr <- (fdepo_bl + fdepo_diff) * CaMass   # kg/year
    CaRel_yr <- max(CaDep_yr - CaNetRet, 0)   # kg/year
    CaDep_h <- CaDep_yr / 8766   # kg/h
    CaRel_h <- CaRel_yr / 8766   # kg/h
    C_CaBlo_h <- 1.002e-4   # kg/L (2.5 mmol/L)

    # ---- Rat static Fischer-344 physiology (Hethey 2021 / Brown 1997;
    # O'Flaherty 1991 bone Ca). WT < 0.3625 kg selects the 250 g reference
    # rat, otherwise the 475 g one (alpbtk physiology_rat_F344).
    rat250 <- (WT < 0.3625)
    BW_r <- rat250 * 0.25 + (1 - rat250) * 0.475
    Vliv_r <- rat250 * 0.0092 + (1 - rat250) * 0.0174
    Vspl_r <- rat250 * 5.0e-4 + (1 - rat250) * 9.5e-4
    Vmus_r <- rat250 * 0.1011 + (1 - rat250) * 0.1920
    Vbon_r <- rat250 * 0.01225 + (1 - rat250) * 0.023275
    Vbra_r <- rat250 * 0.0014 + (1 - rat250) * 0.0027
    Vkid_r <- rat250 * 0.0018 + (1 - rat250) * 0.0035
    Vblo_r <- rat250 * 0.0160 + (1 - rat250) * 0.0304
    Vrob_r <- rat250 * 0.1042 + (1 - rat250) * 0.2003
    Qliv_r <- rat250 * 0.8674 + (1 - rat250) * 1.4037
    Qspl_r <- rat250 * 0.0997 + (1 - rat250) * 0.1614
    Qmus_r <- rat250 * 1.3859 + (1 - rat250) * 2.2428
    Qbon_r <- rat250 * 0.6082 + (1 - rat250) * 0.9842
    Qbra_r <- rat250 * 0.0997 + (1 - rat250) * 0.1614
    Qkid_r <- rat250 * 0.7029 + (1 - rat250) * 1.1375
    Qrob_r <- rat250 * 1.2214 + (1 - rat250) * 1.9765
    Dbon_r <- rat250 * 1.443328 + (1 - rat250) * 1.470863
    C_CaBlo_r <- 9.018e-5   # kg/L (both reference rats)
    fCa_r <- rat250 * 0.1436464 + (1 - rat250) * 0.1761707
    CaDep_r <- rat250 * 2.575269e-6 + (1 - rat250) * 7.749930e-7   # kg/h
    CaRel_r <- rat250 * 9.567478e-7 + (1 - rat250) * 6.181803e-7   # kg/h

    # ---- Select species physiology (SPECIES_RAT: 1 = rat, 0 = human).
    isRat <- SPECIES_RAT
    BW <- isRat * BW_r + (1 - isRat) * BWh
    Hct <- isRat * 0.43 + (1 - isRat) * Hcth
    Vblo <- isRat * Vblo_r + (1 - isRat) * Vblo
    Vliv <- isRat * Vliv_r + (1 - isRat) * Vliv
    Vspl <- isRat * Vspl_r + (1 - isRat) * Vspl
    Vmus <- isRat * Vmus_r + (1 - isRat) * Vmus
    Vbon <- isRat * Vbon_r + (1 - isRat) * Vbon
    Vbra <- isRat * Vbra_r + (1 - isRat) * Vbra
    Vkid <- isRat * Vkid_r + (1 - isRat) * Vkid
    Vrob <- isRat * Vrob_r + (1 - isRat) * Vrob
    Qliv <- isRat * Qliv_r + (1 - isRat) * Qliv
    Qspl <- isRat * Qspl_r + (1 - isRat) * Qspl
    Qmus <- isRat * Qmus_r + (1 - isRat) * Qmus
    Qbon <- isRat * Qbon_r + (1 - isRat) * Qbon
    Qbra <- isRat * Qbra_r + (1 - isRat) * Qbra
    Qkid <- isRat * Qkid_r + (1 - isRat) * Qkid
    Qrob <- isRat * Qrob_r + (1 - isRat) * Qrob
    Dbon <- isRat * Dbon_r + (1 - isRat) * Dbonh
    fCa <- isRat * fCa_r + (1 - isRat) * fCah
    C_CaBlo <- isRat * C_CaBlo_r + (1 - isRat) * C_CaBlo_h
    CaDeposition <- isRat * CaDep_r + (1 - isRat) * CaDep_h
    CaRelease <- isRat * CaRel_r + (1 - isRat) * CaRel_h

    # Local body-weight slope (kg/h) for the per-kg food depot; 0 beyond the
    # ICRP nodes and for rats (static weight).
    bwslope_yr <- (agey < 1) * (10 - 3.5) / 1 +
      (agey >= 1) * (agey < 5) * (19 - 10) / 4 +
      (agey >= 5) * (agey < 10) * (32 - 19) / 5 +
      (agey >= 10) * (agey < 15) * ((1 - SEXF) * (56 - 32) + SEXF * (53 - 32)) / 5 +
      (agey >= 15) * (agey < 20) * ((1 - SEXF) * (73 - 56) + SEXF * (60 - 53)) / 5
    BWSLOPE <- (1 - isRat) * bwslope_yr / 8766

    # ======================================================================
    # Individual structural parameters (back-transformed with IIV).
    # ======================================================================
    gut2blo <- exp(lgut2blo + etalgut2blo)
    Klsk <- exp(lpc_liver_spleen_kidney)
    Kmus <- exp(lpc_muscle)
    Krob <- exp(lpc_other)
    kCit2Mix <- exp(lk_cit2_mix)
    ratio_al_ca_blo2bon <- exp(lratio_al_ca_blo2bon + etalratio_al_ca_blo2bon)
    ratio_al_ca_bon2blo <- exp(lratio_al_ca_bon2blo + etalratio_al_ca_bon2blo)
    GFRH <- exp(lsf_gfr_human + etalsf_gfr_human)
    GFRR <- exp(lsf_gfr_rat + etalsf_gfr_rat)
    Fbio <- expit(logitfdepot + etalogitfdepot)
    Ilsk <- expit(logitf_uptake_liver_spleen_kidney + etalogitf_uptake_liver_spleen_kidney)
    Imus <- expit(logitf_uptake_muscle)
    Ibra <- expit(logitf_uptake_brain)
    Irob <- 1   # run041 Irob_pop = 1 FIXED
    f_reabs <- 0   # run041 f_reabs_pop = 0 FIXED
    dBP <- 0   # run041 dBP_pop = 0 FIXED

    # ======================================================================
    # GFR (L/h): human maturation (Rhodin 2009) or rat allometry (Davies 1993).
    # ======================================================================
    PMA_h <- t + (0.77 + AGE) * 8766   # post-menstrual age in h
    F_PMA <- PMA_h^3.33 / (PMA_h^3.33 + (1.06 * 8766)^3.33)
    F_size <- (LBWh / 56.1)^0.632
    GFR_h <- GFRH * F_PMA * F_size * (112 * 60 / 1000)
    GFR_r <- GFRR * 0.0786 * (BW_r / 0.25)^0.75
    GFR <- isRat * GFR_r + (1 - isRat) * GFR_h

    # ======================================================================
    # Calcium-derived bone rate constants and first-order exchange constants.
    # ======================================================================
    C_CaBon <- fCa * Dbon
    kCa_blo2bon <- CaDeposition / (C_CaBlo * Vblo)
    kCa_bon2blo <- CaRelease / (C_CaBon * Vbon)

    kblo2liv <- Ilsk * Qliv / Vblo
    kblo2spl <- Ilsk * Qspl / Vblo
    kblo2mus <- Imus * Qmus / Vblo
    kblo2bra <- Ibra * Qbra / Vblo
    kblo2kid <- Ilsk * Qkid / Vblo
    kblo2oth <- Irob * Qrob / Vblo
    kblo2bon <- ratio_al_ca_blo2bon * kCa_blo2bon

    kliv2blo <- Qliv / Vliv / Klsk
    kspl2blo <- Qspl / Vspl / Klsk
    kmus2blo <- Qmus / Vmus / Kmus
    kbra2blo <- 0   # brain modelled as a sink (Kbra = Inf)
    kkid2blo <- Qkid / Vkid / Klsk
    koth2blo <- Qrob / Vrob / Krob
    kbon2blo <- ratio_al_ca_bon2blo * kCa_bon2blo
    kgut2blo <- gut2blo

    # ======================================================================
    # Renal clearance of each Al species (well-stirred, GFR x filtered frac).
    # ======================================================================
    fuCit <- 1
    fuMix <- 0.1
    feCit <- fuCit * (1 - f_reabs)
    feMix <- fuMix * (1 - f_reabs)
    CLcit <- Qkid * feCit * GFR / (Qkid + feCit * GFR)
    CLmix <- Qkid * feMix * GFR / (Qkid + feMix * GFR)

    # Blood citrate:mix split for tissue-to-blood redistribution. When blood is
    # empty the split is undefined; MLXTRAN sets fCit = 0, fMix = 1 there.
    denomblo <- blood_cit + blood_mix
    fcit <- blood_cit / (denomblo + (denomblo <= 0))
    fmix <- 1 - fcit

    # Zero-order adjuvant release duration (h), selected by the FORM_AL_*
    # indicators (reference = s.c. Al hydroxide), with shared log-normal IIV.
    Tk0sel <- exp(ltk0_sc_ah) * (1 - FORM_AL_IM_AH - FORM_AL_SC_AHSITU - FORM_AL_IM_AP) +
      exp(ltk0_im_ah) * FORM_AL_IM_AH +
      exp(ltk0_sc_ahsitu) * FORM_AL_SC_AHSITU +
      exp(ltk0_im_ap) * FORM_AL_IM_AP
    dur(blood_cit) <- Tk0sel * exp(lsf_dur_adjuvant + etalsf_dur_adjuvant)

    # ======================================================================
    # ODE system (amounts in ug). MLXTRAN new_al_pk_018_dynamic.txt.
    # ======================================================================
    d/dt(blood_cit) <- kliv2blo * fcit * liver + kspl2blo * fcit * spleen +
      kmus2blo * fcit * muscle + kbon2blo * fcit * bone +
      kbra2blo * fcit * brain + kkid2blo * fcit * kidney +
      koth2blo * fcit * other -
      (kblo2liv + kblo2spl + kblo2mus + kblo2bon + kblo2bra + kblo2kid + kblo2oth) * blood_cit -
      kCit2Mix * blood_cit - CLcit / Vblo * blood_cit
    d/dt(blood_mix) <- kliv2blo * fmix * liver + kspl2blo * fmix * spleen +
      kmus2blo * fmix * muscle + kbon2blo * fmix * bone +
      kbra2blo * fmix * brain + kkid2blo * fmix * kidney +
      koth2blo * fmix * other -
      (kblo2liv + kblo2spl + kblo2mus + kblo2bon + kblo2bra + kblo2kid + kblo2oth) * blood_mix +
      kCit2Mix * blood_cit - CLmix / Vblo * blood_mix +
      kgut2blo * Fbio * depot + kgut2blo * Fbio * depot_food * BW
    d/dt(depot) <- -kgut2blo * depot
    d/dt(depot_food) <- -(kgut2blo + BWSLOPE / BW) * depot_food
    d/dt(liver) <- kblo2liv * (blood_cit + blood_mix) - kliv2blo * liver
    d/dt(spleen) <- kblo2spl * (blood_cit + blood_mix) - kspl2blo * spleen
    d/dt(muscle) <- kblo2mus * (blood_cit + blood_mix) - kmus2blo * muscle
    d/dt(bone) <- kblo2bon * (blood_cit + blood_mix) - kbon2blo * bone
    d/dt(brain) <- kblo2bra * (blood_cit + blood_mix) - kbra2blo * brain
    d/dt(kidney) <- kblo2kid * (blood_cit + blood_mix) - kkid2blo * kidney
    d/dt(other) <- kblo2oth * (blood_cit + blood_mix) - koth2blo * other
    d/dt(urine) <- (CLcit * blood_cit + CLmix * blood_mix) / Vblo

    # ======================================================================
    # Correlated newborn baseline initial conditions (human, NEWBORN_AL_BL = 1).
    # Typical amounts (ug) at the newborn physiology (MLXTRAN lines 152-159);
    # rbl = exp(etalbl) is the shared correlated log-normal factor (SD 0.6).
    # ======================================================================
    rbl <- NEWBORN_AL_BL * (1 - SPECIES_RAT) * exp(lf_baseline_newborn + etalf_baseline_newborn)
    blood_mix(0) <- 0.909 * rbl
    liver(0) <- 64.56 * rbl
    spleen(0) <- 4.487 * rbl
    muscle(0) <- 3.200 * rbl
    bone(0) <- 240 * rbl
    brain(0) <- 69.42 * rbl
    kidney(0) <- 11.23 * rbl
    other(0) <- 5.702 * rbl

    # ======================================================================
    # Derived concentrations and observations.
    #   plasma / whole blood: ug/L; soft tissues: ug/g wet weight
    #   (amount / (V[L]*1000)); bone: ug/g wet weight (amount / (Vbon*Dbon*1000)).
    # ======================================================================
    Blo <- blood_cit + blood_mix
    Cblo <- Blo / Vblo
    Cpla <- Blo / (Vblo * (1 - Hct))
    Cliv <- liver / (Vliv * 1000)
    Cspl <- spleen / (Vspl * 1000)
    Cmus <- muscle / (Vmus * 1000)
    Cbon <- bone / (Vbon * Dbon * 1000)
    Cbra <- brain / (Vbra * 1000)
    Ckid <- kidney / (Vkid * 1000)
    Auri <- urine

    Cpla ~ lnorm(expSd_Cpla)
    Cblo ~ lnorm(expSd_Cblo)
    Cliv ~ lnorm(expSd_Cliv)
    Cspl ~ lnorm(expSd_Cspl)
    Cmus ~ lnorm(expSd_Cmus)
    Cbon ~ lnorm(expSd_Cbon)
    Cbra ~ lnorm(expSd_Cbra)
    Ckid ~ lnorm(expSd_Ckid)
    Auri ~ lnorm(expSd_Auri)
  })
}
