Hahn_2025_ringers <- function() {
  description <- paste(
    "Three-volume kinetic (population volume kinetic) model for infused",
    "Ringer's crystalloid fluid in awake and anaesthetised adults. States",
    "are the volume expansions (mL) of the central/plasma space (Vc) and two",
    "serially connected interstitial fluid spaces (Vt1 fast-exchange, Vt2",
    "remote 'third space'), plus cumulative urinary excretion; the dependent",
    "variables are the Hb-derived plasma dilution and the excreted urine",
    "volume. General anaesthesia roughly doubles capillary filtration (k12),",
    "cuts urinary elimination (k10) and shrinks Vc."
  )
  reference <- paste0(
    "Hahn RG. Capillary Filtration of Plasma Is Accelerated During General ",
    "Anesthesia: A Secondary Population Volume Kinetic Analysis. ",
    "J Clin Pharmacol. 2025;65(7):787-796. doi:10.1002/jcph.6182"
  )
  vignette <- "Hahn_2025_ringers"
  # Rate constants are in 1/min; the dose (infused volume) and the volume
  # states are in mL. "dilution" is the primary (unitless) observable, so the
  # concentration slot is set to the volume-expansion unit of the states.
  units <- list(time = "min", dosing = "mL", concentration = "mL")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect on Vc, reference 73 kg (cohort mean).",
      source_name = "Body_weight"
    ),
    ANESTH_GA = list(
      description = "General-anaesthesia cohort indicator (1 = fluid given under general anaesthesia/surgery, 0 = awake)",
      units = "(binary)",
      type = "binary",
      reference_category = 0L,
      notes = paste(
        "90 of 262 experiments were performed under general anaesthesia.",
        "Exponential (multiplicative) effect on k10, k12 and Vc.",
        "Confounded with age, sex and surgery in this cohort (Table 2)."
      ),
      source_name = "Awake=0"
    ),
    SEXF = list(
      description = "Female sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      reference_category = 0L,
      notes = paste(
        "134 female / 128 male. Exponential effect on k10 (faster",
        "elimination in females). Source column 'Gender_Male_0' carries",
        "1 = female (confirmed against the 134 female / 128 male split)."
      ),
      source_name = "Gender_Male_0"
    ),
    DOSE_CRYSTALLOID_ML = list(
      description = "Infused crystalloid fluid volume for the experiment",
      units = "mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Total infused volume (= the dose amount), mean 1647 mL. Carried as",
        "a covariate column as well as the dose because rxode2 cannot read",
        "the dose amount inside model(); enters as a power effect on k21, k10",
        "and Vc normalised to the 1647 mL reference. Source column 'Vol_in'."
      ),
      source_name = "Vol_in"
    ),
    FORM_CRYSTALLOID_SALINE = list(
      description = "Isotonic (0.9%) saline vs Ringer's crystalloid indicator (1 = saline, 0 = Ringer's acetate/lactate)",
      units = "(binary)",
      type = "binary",
      reference_category = 0L,
      notes = paste(
        "15 awake subjects received 0.9% saline instead of Ringer's.",
        "Exponential effect on k10 (saline lowers urinary elimination).",
        "Source column 'Rac_0_Rlack_1_NaCl_2': value 1 flags the saline",
        "subjects in this dataset (Ringer's acetate and lactate both code 0)."
      ),
      source_name = "Rac_0_Rlack_1_NaCl_2"
    )
  )

  compartmentData <- list(
    central = list(analyte = "infused crystalloid fluid", units = "mL", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "infused crystalloid fluid", units = "mL", specimen = "tissue", verified = TRUE),
    peripheral2 = list(analyte = "infused crystalloid fluid", units = "mL", specimen = "tissue", verified = TRUE),
    urine = list(analyte = "infused crystalloid fluid", units = "mL", specimen = "urine", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 262L,
    n_studies = 12L,
    age_range = "16-85 years",
    age_median = "32 years (mean 35 +/- 14)",
    weight_range = "approx 52-83 kg (study means); cohort mean 73 +/- 13 kg",
    weight_median = "73 kg (mean)",
    sex_female_pct = 51.1,
    disease_state = "euhydrated adults, awake (172) or under general anaesthesia for surgery (90); no restricted kidney function or severe cardiovascular disease",
    dose_range = "approx 25 mL/kg Ringer's acetate/lactate (15 subjects 0.9% saline); mean 1647 +/- 461 mL over 30 +/- 11 min",
    regions = "pooled database of 12 studies, same investigator, over ~25 years",
    notes = paste(
      "262 infusion experiments (Table 1). Dependent variables: 6030",
      "plasma-dilution measurements and 604 urine collections. Fitted in",
      "Phoenix NLME (FOCE ELS). See Table 1 for per-study baseline data and",
      "Table 2 for the awake-vs-anaesthesia comparison."
    )
  )

  ini({
    # Structural parameters (final estimates, Supplementary File 1 program
    # code fixef block, full precision; Table 3 prints rounded values). All
    # estimated. Rate constants in 1/min; Vc scaling factor in mL.
    lvc <- log(3495.69)
    label("Central (plasma) fluid-space scaling factor Vc at reference (mL)") # Suppl. File 1 code tvV = 3495.688; Table 3 tvVc 3.54 L / eq. 3490 mL
    lkel <- log(0.0172749)
    label("Urinary elimination rate constant k10 (1/min)") # Suppl. File 1 code tvKe = 0.0172749; Table 3 tvk10 17.3e-3/min
    lk12 <- log(0.107646)
    label("Capillary filtration rate constant, Vc -> Vt1, k12 (1/min)") # Suppl. File 1 code tvK12 = 0.107646; Table 3 tvk12 108.7e-3/min
    lk21 <- log(0.105074)
    label("Return (lymphatic) rate constant, Vt1 -> Vc, k21 (1/min)") # Suppl. File 1 code tvK21 = 0.105074; Table 3 tvk21 107.5e-3/min
    lk_peripheral1_peripheral2 <- log(0.00980074)
    label("Interstitial exchange rate constant, Vt1 -> Vt2, k23 (1/min)") # Suppl. File 1 code tvk23 = 0.00980074; Table 3 tvk23 9.8e-3/min
    lk_peripheral2_peripheral1 <- log(0.0257894)
    label("Interstitial return rate constant, Vt2 -> Vt1, k32 (1/min)") # Suppl. File 1 code tvk32 = 0.0257894; Table 3 tvk32 25.8e-3/min

    # Covariate effects (Table 3 covariate rows and the equations beneath it;
    # full-precision values from the Suppl. File 1 code fixef block).
    cov_anesth_ga_kel <- -1.52539
    label("Anaesthesia exponential effect on k10 (unitless)") # Table 3 k10/Anesthesia -1.52; code dKedVaken0anest11
    cov_anesth_ga_k12 <- 1.13179
    label("Anaesthesia exponential effect on k12 (unitless)") # Table 3 k12/Anesthesia 1.13; code dK12dVaken0anest11
    cov_anesth_ga_vc <- -1.04852
    label("Anaesthesia exponential effect on Vc (unitless)") # Table 3 Vc/Anesthesia -1.05; code dVdVaken0anest11
    cov_wt_vc <- 1.01420
    label("Body-weight power exponent on Vc (unitless)") # Table 3 Vc/Body weight 1.01; code dVdBodyweight
    cov_sexf_kel <- 0.237484
    label("Female-sex exponential effect on k10 (unitless)") # Table 3 k10/Sex(female=1) 0.24; code dKedGenderMale01
    cov_volin_k21 <- -0.651318
    label("Infused-volume power exponent on k21 (unitless)") # Table 3 k21/Infused volume -0.65; code dK21dVolin
    cov_volin_kel <- -0.190605
    label("Infused-volume power exponent on k10 (unitless)") # Table 3 k10/Infused volume -0.19; code dKedVolin
    cov_saline_kel <- -0.347333
    label("Normal-saline exponential effect on k10 (unitless)") # Table 3 k10/Normal saline -0.35; code dKedRac0Rlack1NaCl21
    cov_volin_vc <- 0.30
    label("Infused-volume power exponent on Vc (unitless)") # Table 3 Vc/Infused volume 0.30 and eq. (Vc); omitted from Suppl. code (see vignette Errata)

    # Inter-individual variability: 6x6 block covariance on the log scale,
    # from the Suppl. File 1 code ranef(block(nV, nKe, nK12, nK21, nk23, nk32)).
    # Order: etalvc, etalkel, etalk12, etalk21, etalk_p1_p2, etalk_p2_p1.
    # NOTE: Table 3 'CV%' column (3.5-20.5%) is the estimate precision (RSE),
    # not the IIV; the IIV is this block (see vignette Errata).
    etalvc + etalkel + etalk12 + etalk21 + etalk_peripheral1_peripheral2 + etalk_peripheral2_peripheral1 ~
      c(
        0.13214249,
        -0.17144151, 0.851849,
        -0.034370953, 0.38593145, 0.19530279,
        0.10998622, 0.34562762, 0.23741353, 0.86840698,
        -0.03059187, -0.18623597, -0.114858, -0.39183223, 3.0553736,
        0.079830012, 0.2715739, 0.18209748, 0.61220497, 0.22567086, 0.80566161
      ) # Suppl. File 1 code ranef block (lower-triangular, log scale)

    # Additive residual error, per dependent variable (Suppl. File 1 code).
    # Cc is the parent central observable (plasma dilution), so its residual is
    # the canonical bare addSd; the urine output carries the suffixed name.
    addSd <- 0.0273522
    label("Additive residual SD on plasma dilution (fraction)") # Suppl. File 1 code error(CEps = 0.02735217)
    addSd_urine_vol <- 84.3851
    label("Additive residual SD on excreted urine volume (mL)") # Suppl. File 1 code error(A0Eps = 84.38512)
  })

  model({
    # Individual parameters. Vc is a scaling factor (mL) between plasma
    # dilution and volume expansion; the rate constants are first-order.
    vc <- exp(lvc + etalvc) *
      (WT / 73)^cov_wt_vc *
      exp(cov_anesth_ga_vc * ANESTH_GA) *
      (DOSE_CRYSTALLOID_ML / 1647)^cov_volin_vc
    k10 <- exp(lkel + etalkel) *
      exp(cov_anesth_ga_kel * ANESTH_GA) *
      exp(cov_sexf_kel * SEXF) *
      (DOSE_CRYSTALLOID_ML / 1647)^cov_volin_kel *
      exp(cov_saline_kel * FORM_CRYSTALLOID_SALINE)
    k12 <- exp(lk12 + etalk12) * exp(cov_anesth_ga_k12 * ANESTH_GA)
    k21 <- exp(lk21 + etalk21) * (DOSE_CRYSTALLOID_ML / 1647)^cov_volin_k21
    k23 <- exp(lk_peripheral1_peripheral2 + etalk_peripheral1_peripheral2)
    k32 <- exp(lk_peripheral2_peripheral1 + etalk_peripheral2_peripheral1)

    # Three-volume kinetic model (Supplementary File 1). States are volume
    # expansions (mL) above baseline: central = Vc expansion, peripheral1 =
    # fast-exchange interstitial Vt1, peripheral2 = remote 'third space' Vt2,
    # which are connected to the plasma in series (Vc <-> Vt1 <-> Vt2). Fluid
    # is infused into the central compartment. The k23/k32 orientation follows
    # the Methods/Table 3 definitions (k23: Vt1 -> Vt2, k32: Vt2 -> Vt1), which
    # reproduce the paper's reported inter-compartmental flow rates and the
    # Vt2 = 40% of Vt1 volume ratio (see vignette Errata).
    d/dt(central) <- -k10 * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1 -
      k23 * peripheral1 + k32 * peripheral2
    d/dt(peripheral2) <- k23 * peripheral1 - k32 * peripheral2
    d/dt(urine) <- k10 * central

    # Observation variables.
    # Cc: the central-compartment observable, here the Hb-derived fractional
    # plasma dilution = (vc - Vc)/Vc, i.e. the central volume expansion divided
    # by the Vc scaling factor (unitless) -- NOT a mass concentration. It is
    # named Cc because it is structurally central/vc (the canonical central
    # observation); the dilution meaning is the one the paper fits.
    # urine_vol: cumulative excreted urine volume (mL).
    Cc <- central / vc
    urine_vol <- urine

    Cc ~ add(addSd)
    urine_vol ~ add(addSd_urine_vol)
  })
}
