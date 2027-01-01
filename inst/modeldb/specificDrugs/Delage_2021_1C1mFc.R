Delage_2021_1C1mFc <- function() {
  description <- paste(
    "Preclinical (mouse). Mechanistic whole-body biodistribution model",
    "(16 linear compartments) for the radiolabelled anti-TEM-1 scFv-Fc fusion",
    "protein antibody [177Lu]Lu-1C1m-Fc in Balb/c nude mice bearing a TEM-1",
    "positive SK-N-AS xenograft. A central blood compartment exchanges with a",
    "lumped rest-of-body carcass and fourteen individually sampled tissues",
    "(tumour, lung, liver, spleen, kidney, heart, muscle, bone, stomach, small",
    "intestine, colon, ovaries, uterus, bladder); each tissue has its own",
    "blood-to-tissue and tissue-to-blood first-order rate constant, with",
    "elimination from blood. Two conjugate properties act as covariates on the",
    "global simultaneous fit: the number of DOTA chelators per antibody scales",
    "liver uptake linearly, and the immunoreactive fraction raises tumour and",
    "uterus uptake and lowers spleen and bone uptake. Observations are percent",
    "injected activity per gram of tissue, each the tissue compartment plus an",
    "adjustable fraction of blood signal, normalised by organ mass.",
    "Deterministic: the publication reports no between-subject variability and",
    "no residual error (a weighted least-squares fit of mean %IA/g data).",
    sep = " "
  )
  reference <- paste(
    "Delage JA, Faivre-Chauvet A, Barbet J, Fierle JK, Schaefer N, Coukos G,",
    "Viertl D, Dunn SM, Gnesin S, Prior JO. Impact of DOTA Conjugation on",
    "Pharmacokinetics and Immunoreactivity of [177Lu]Lu-1C1m-Fc, an Anti TEM-1",
    "Fusion Protein Antibody in a TEM-1 Positive Tumor Mouse Model.",
    "Pharmaceutics. 2021 Jan 13;13(1):96. doi:10.3390/pharmaceutics13010096.",
    "PMCID: PMC7828678. Global simultaneous-fit parameters from Table A1",
    "('Simultaneous Fit' column); model structure, observation equations and",
    "fixed organ masses from Appendix A (Figures A1-A3) and Table 3.",
    sep = " "
  )
  vignette <- "Delage_2021_1C1mFc"
  paper_specific_parameters <- c(
    "k_blood_rest",
    "k_blood_tumor",
    "k_blood_lung",
    "k_blood_liver",
    "k_blood_spleen",
    "k_blood_kidney",
    "k_blood_heart",
    "k_blood_muscle",
    "k_blood_bone",
    "k_blood_stomach",
    "k_blood_small_intestine",
    "k_blood_colon",
    "k_blood_ovaries",
    "k_blood_uterus",
    "k_blood_bladder",
    "k_rest_blood",
    "k_tumor_blood",
    "k_lung_blood",
    "k_liver_blood",
    "k_spleen_blood",
    "k_kidney_blood",
    "k_heart_blood",
    "k_muscle_blood",
    "k_bone_blood",
    "k_stomach_blood",
    "k_small_intestine_blood",
    "k_colon_blood",
    "k_ovaries_blood",
    "k_uterus_blood",
    "k_bladder_blood",
    "k_elim",
    "a_ir_tumor",
    "a_ir_spleen",
    "a_ir_bone",
    "a_ir_uterus",
    "bf_tumor",
    "bf_lung",
    "bf_liver",
    "bf_spleen",
    "bf_kidney",
    "bf_heart",
    "bf_muscle",
    "bf_bone",
    "bf_stomach",
    "bf_si",
    "bf_colon",
    "bf_ovaries",
    "bf_uterus",
    "bf_bladder",
    "w_blood",
    "w_tumor",
    "w_lung",
    "w_liver",
    "w_spleen",
    "w_kidney",
    "w_heart",
    "w_muscle",
    "w_bone",
    "w_stomach",
    "w_small_intestine",
    "w_colon",
    "w_ovaries",
    "w_uterus",
    "w_bladder",
    "DOTA",
    "IR"
  )

  dosing <- "blood"
  units <- list(
    time = "h",
    dosing = "percent injected activity (100 = the full injected dose, administered as an IV bolus into blood)",
    concentration = "%IA/g (percent injected activity per gram of tissue)"
  )

  # Two conjugate properties enter the global simultaneous fit as scenario
  # covariates (Appendix A: fixed parameters changed per preparation via the
  # 'Kinetics' software "Time interrupts"). They are encoded as fixed ini()
  # inputs with 1-DOTA reference defaults and may be overridden per simulation
  # by supplying a data column of the same name to rxSolve(), which is how the
  # six conjugates of Figure 3 are reproduced. They are NOT subject-level
  # demographic covariates, so they are documented here rather than in
  # covariateData.
  covariatesScenario <- list(
    DOTA = list(
      description = "Number of DOTA chelators conjugated per 1C1m-Fc antibody",
      units = "chelators/antibody",
      values = "1, 2.5, 3, 6, 8.5, 11 (mass spectrometry, Table 1)"
    ),
    IR = list(
      description = "Immunoreactive fraction of the radiolabelled conjugate (Lindmo assay)",
      units = "fraction in [0, 1]",
      values = "0.851, 0.862, 0.875, 0.78, 0.24 for 1, 3, 6, 8.5, 11 DOTA (Table 2); 2.5 DOTA not measured"
    )
  )

  # What each ODE state holds. Every state carries percent injected activity
  # (%IA); the injected dose is set to 100. Compartment numbering F1..F16
  # follows Appendix A Figure A2.
  compartmentData <- list(
    blood = list(
      analyte = "[177Lu]Lu-1C1m-Fc (radiolabelled antibody), F1 central blood",
      units = "%IA",
      specimen = "whole blood",
      verified = TRUE
    ),
    rest = list(
      analyte = "[177Lu]Lu-1C1m-Fc, F2 lumped rest-of-body (carcass); organ mass unknown and omitted",
      units = "%IA",
      specimen = "tissue",
      verified = TRUE
    ),
    tumor = list(
      analyte = "[177Lu]Lu-1C1m-Fc, F3 TEM-1 positive SK-N-AS xenograft",
      units = "%IA",
      specimen = "tissue",
      verified = TRUE
    ),
    lung = list(
      analyte = "[177Lu]Lu-1C1m-Fc, F4 lung",
      units = "%IA",
      specimen = "tissue",
      verified = TRUE
    ),
    liver = list(
      analyte = "[177Lu]Lu-1C1m-Fc, F5 liver",
      units = "%IA",
      specimen = "tissue",
      verified = TRUE
    ),
    spleen = list(
      analyte = "[177Lu]Lu-1C1m-Fc, F6 spleen",
      units = "%IA",
      specimen = "tissue",
      verified = TRUE
    ),
    kidney = list(
      analyte = "[177Lu]Lu-1C1m-Fc, F7 kidney",
      units = "%IA",
      specimen = "tissue",
      verified = TRUE
    ),
    heart = list(
      analyte = "[177Lu]Lu-1C1m-Fc, F8 heart",
      units = "%IA",
      specimen = "tissue",
      verified = TRUE
    ),
    muscle = list(
      analyte = "[177Lu]Lu-1C1m-Fc, F9 skeletal muscle",
      units = "%IA",
      specimen = "tissue",
      verified = TRUE
    ),
    bone = list(
      analyte = "[177Lu]Lu-1C1m-Fc, F10 bone (skeleton)",
      units = "%IA",
      specimen = "tissue",
      verified = TRUE
    ),
    stomach = list(
      analyte = "[177Lu]Lu-1C1m-Fc, F11 stomach",
      units = "%IA",
      specimen = "tissue",
      verified = TRUE
    ),
    small_intestine = list(
      analyte = "[177Lu]Lu-1C1m-Fc, F12 small intestine",
      units = "%IA",
      specimen = "tissue",
      verified = TRUE
    ),
    colon = list(
      analyte = "[177Lu]Lu-1C1m-Fc, F13 colon (large intestine)",
      units = "%IA",
      specimen = "tissue",
      verified = TRUE
    ),
    ovaries = list(
      analyte = "[177Lu]Lu-1C1m-Fc, F14 ovaries",
      units = "%IA",
      specimen = "tissue",
      verified = TRUE
    ),
    uterus = list(
      analyte = "[177Lu]Lu-1C1m-Fc, F15 uterus",
      units = "%IA",
      specimen = "tissue",
      verified = TRUE
    ),
    bladder = list(
      analyte = "[177Lu]Lu-1C1m-Fc, F16 urinary bladder",
      units = "%IA",
      specimen = "tissue",
      verified = TRUE
    )
  )

  # Non-canonical, legitimately paper-mechanistic organ states.
  paper_specific_compartments <- c(
    "blood",
    "rest",
    "tumor",
    "lung",
    "spleen",
    "heart",
    "muscle",
    "bone",
    "stomach",
    "small_intestine",
    "colon",
    "ovaries",
    "uterus",
    "bladder"
  )

  population <- list(
    species = "mouse (Balb/c nude, female, TEM-1 positive SK-N-AS xenograft)",
    n_subjects = NA_integer_,
    disease_state = "subcutaneous SK-N-AS neuroblastoma xenograft (TEM-1 positive)",
    weight_range = "mean body weight 18.4 +/- 1.8 g",
    dose_range = paste(
      "2.5 ug (23.5 pmol) [177Lu]Lu-1C1m-Fc co-injected with 47.5 ug native",
      "unlabelled 1C1m-Fc (total antibody 50 ug / 470 pmol), single IV bolus in",
      "the lateral tail vein; conjugates carrying 1, 2.5, 3, 6, 8.5 and 11 DOTA",
      "per antibody",
      sep = " "
    ),
    notes = paste(
      "NOT a population fit -- a deterministic multi-compartment biodistribution",
      "model fit by non-linear weighted least squares (Levenberg-Marquardt) in",
      "the Arronax 'Kinetics' software to mean %IA/g data. Biodistribution was",
      "sampled at 24 h for all six conjugates and additionally at 4, 24, 48, 72",
      "h and 6 days for the 1- and 3-DOTA conjugates (n = 3 per time point). The",
      "shipped parameter set is the global 'Simultaneous Fit' that pools all",
      "conjugates with a single kinetic parameter set and the DOTA / IR",
      "covariate effects (Table A1).",
      sep = " "
    )
  )

  ini({
    # =====================================================================
    # Blood-to-tissue first-order rate constants, Ki:1 (Table A1,
    # Simultaneous Fit). For the lumped rest-of-body the flux is kf_rest *
    # blood (no organ mass); for every sampled tissue the flux is
    # kf_<organ> * w_<organ> * blood (Appendix A, Figure A2).
    # =====================================================================
    k_blood_rest <- fixed(1.08e-1)
    label("Blood-to-rest-of-body rate constant, K2:1 (1/h)") # Table A1, row K2:1, Simultaneous Fit
    k_blood_tumor <- fixed(9.27e-3)
    label("Blood-to-tumour baseline rate constant, K3:1 (1/(g*h))") # Table A1, row K3:1, Simultaneous Fit
    k_blood_lung <- fixed(7.97e-3)
    label("Blood-to-lung rate constant, K4:1 (1/(g*h))") # Table A1, row K4:1, Simultaneous Fit
    k_blood_liver <- fixed(7.62e-3)
    label("Blood-to-liver baseline rate constant, K5:1 (1/(g*h))") # Table A1, row K5:1, Simultaneous Fit
    k_blood_spleen <- fixed(6.36e-2)
    label("Blood-to-spleen baseline rate constant, K6:1 (1/(g*h))") # Table A1, row K6:1, Simultaneous Fit
    k_blood_kidney <- fixed(4.91e-3)
    label("Blood-to-kidney rate constant, K7:1 (1/(g*h))") # Table A1, row K7:1, Simultaneous Fit
    k_blood_heart <- fixed(3.28e-3)
    label("Blood-to-heart rate constant, K8:1 (1/(g*h))") # Table A1, row K8:1, Simultaneous Fit
    k_blood_muscle <- fixed(1.46e-3)
    label("Blood-to-muscle rate constant, K9:1 (1/(g*h))") # Table A1, row K9:1, Simultaneous Fit
    k_blood_bone <- fixed(1.09e-2)
    label("Blood-to-bone baseline rate constant, K10:1 (1/(g*h))") # Table A1, row K10:1, Simultaneous Fit
    k_blood_stomach <- fixed(1.78e-3)
    label("Blood-to-stomach rate constant, K11:1 (1/(g*h))") # Table A1, row K11:1, Simultaneous Fit
    k_blood_small_intestine <- fixed(1.49e-3)
    label("Blood-to-small-intestine rate constant, K12:1 (1/(g*h))") # Table A1, row K12:1, Simultaneous Fit
    k_blood_colon <- fixed(1.72e-3)
    label("Blood-to-colon rate constant, K13:1 (1/(g*h))") # Table A1, row K13:1, Simultaneous Fit
    k_blood_ovaries <- fixed(4.80e-3)
    label("Blood-to-ovaries rate constant, K14:1 (1/(g*h))") # Table A1, row K14:1, Simultaneous Fit
    k_blood_uterus <- fixed(9.90e-3)
    label("Blood-to-uterus baseline rate constant, K15:1 (1/(g*h))") # Table A1, row K15:1, Simultaneous Fit
    k_blood_bladder <- fixed(6.38e-3)
    label("Blood-to-bladder rate constant, K16:1 (1/(g*h))") # Table A1, row K16:1, Simultaneous Fit

    # =====================================================================
    # Tissue-to-blood first-order rate constants, K1:i (Table A1,
    # Simultaneous Fit); flux is kb_<organ> * <organ>, no organ mass.
    # =====================================================================
    k_rest_blood <- fixed(8.11e-2)
    label("Rest-of-body-to-blood rate constant, K1:2 (1/h)") # Table A1, row K1:2, Simultaneous Fit
    k_tumor_blood <- fixed(2.33e-2)
    label("Tumour-to-blood rate constant, K1:3 (1/h)") # Table A1, row K1:3, Simultaneous Fit
    k_lung_blood <- fixed(3.98e-2)
    label("Lung-to-blood rate constant, K1:4 (1/h)") # Table A1, row K1:4, Simultaneous Fit
    k_liver_blood <- fixed(1.76e-2)
    label("Liver-to-blood rate constant, K1:5 (1/h)") # Table A1, row K1:5, Simultaneous Fit
    k_spleen_blood <- fixed(1.77e-2)
    label("Spleen-to-blood rate constant, K1:6 (1/h)") # Table A1, row K1:6, Simultaneous Fit
    k_kidney_blood <- fixed(1.32e-2)
    label("Kidney-to-blood rate constant, K1:7 (1/h)") # Table A1, row K1:7, Simultaneous Fit
    k_heart_blood <- fixed(3.68e-2)
    label("Heart-to-blood rate constant, K1:8 (1/h)") # Table A1, row K1:8, Simultaneous Fit
    k_muscle_blood <- fixed(1.49e-2)
    label("Muscle-to-blood rate constant, K1:9 (1/h)") # Table A1, row K1:9, Simultaneous Fit
    k_bone_blood <- fixed(7.62e-3)
    label("Bone-to-blood rate constant, K1:10 (1/h)") # Table A1, row K1:10, Simultaneous Fit
    k_stomach_blood <- fixed(1.80e-2)
    label("Stomach-to-blood rate constant, K1:11 (1/h)") # Table A1, row K1:11, Simultaneous Fit
    k_small_intestine_blood <- fixed(1.30e-2)
    label("Small-intestine-to-blood rate constant, K1:12 (1/h)") # Table A1, row K1:12, Simultaneous Fit
    k_colon_blood <- fixed(1.52e-2)
    label("Colon-to-blood rate constant, K1:13 (1/h)") # Table A1, row K1:13, Simultaneous Fit
    k_ovaries_blood <- fixed(1.57e-2)
    label("Ovaries-to-blood rate constant, K1:14 (1/h)") # Table A1, row K1:14, Simultaneous Fit
    k_uterus_blood <- fixed(1.01e-2)
    label("Uterus-to-blood rate constant, K1:15 (1/h)") # Table A1, row K1:15, Simultaneous Fit
    k_bladder_blood <- fixed(1.10e-2)
    label("Bladder-to-blood rate constant, K1:16 (1/h)") # Table A1, row K1:16, Simultaneous Fit

    k_elim <- fixed(4.53e-2)
    label("Elimination rate constant from blood, Kel (1/h)") # Table A1, row Kel, Simultaneous Fit

    # =====================================================================
    # Immunoreactivity covariate slopes (Table A1, Simultaneous Fit). IR
    # raises tumour and uterus uptake and lowers spleen and bone uptake.
    # =====================================================================
    a_ir_tumor <- fixed(2.57e-2)
    label("Immunoreactivity slope on tumour uptake, ATIR (1/(g*h))") # Table A1, row ATIR, Simultaneous Fit
    a_ir_spleen <- fixed(6.37e-2)
    label("Immunoreactivity slope on spleen uptake (subtractive), ASIR (1/(g*h))") # Table A1, row ASIR, Simultaneous Fit
    a_ir_bone <- fixed(1.05e-2)
    label("Immunoreactivity slope on bone uptake (subtractive), ABIR (1/(g*h))") # Table A1, row ABIR, Simultaneous Fit
    a_ir_uterus <- fixed(1.68e-3)
    label("Immunoreactivity slope on uterus uptake, AUIR (1/(g*h))") # Table A1, row AUIR, Simultaneous Fit

    # =====================================================================
    # Blood-signal fractions Bi: the measured tissue sample content is the
    # tissue compartment plus bf_<organ> * blood (Appendix A, Figure A3;
    # Table A1, Simultaneous Fit).
    # =====================================================================
    bf_tumor <- fixed(4.74e-3)
    label("Blood-signal fraction in tumour sample, BTu (unitless)") # Table A1, row BTu, Simultaneous Fit
    bf_lung <- fixed(2.38e-2)
    label("Blood-signal fraction in lung sample, BLu (unitless)") # Table A1, row BLu, Simultaneous Fit
    bf_liver <- fixed(1.83e-1)
    label("Blood-signal fraction in liver sample, BLi (unitless)") # Table A1, row BLi, Simultaneous Fit
    bf_spleen <- fixed(1.51e-2)
    label("Blood-signal fraction in spleen sample, BSp (unitless)") # Table A1, row BSp, Simultaneous Fit
    bf_kidney <- fixed(4.93e-2)
    label("Blood-signal fraction in kidney sample, BKi (unitless)") # Table A1, row BKi, Simultaneous Fit
    bf_heart <- fixed(1.36e-2)
    label("Blood-signal fraction in heart sample, BHe (unitless)") # Table A1, row BHe, Simultaneous Fit
    bf_muscle <- fixed(2.23e-3)
    label("Blood-signal fraction in muscle sample, BMu (unitless)") # Table A1, row BMu, Simultaneous Fit
    bf_bone <- fixed(2.49e-3)
    label("Blood-signal fraction in bone sample, BBo (unitless)") # Table A1, row BBo, Simultaneous Fit
    bf_stomach <- fixed(8.84e-3)
    label("Blood-signal fraction in stomach sample, BSt (unitless)") # Table A1, row BSt, Simultaneous Fit
    bf_si <- fixed(6.69e-2)
    label("Blood-signal fraction in small-intestine sample, BSi (unitless)") # Table A1, row BSi, Simultaneous Fit
    bf_colon <- fixed(3.74e-2)
    label("Blood-signal fraction in colon sample, BCo (unitless)") # Table A1, row BCo, Simultaneous Fit
    bf_ovaries <- fixed(3.33e-3)
    label("Blood-signal fraction in ovaries sample, BOv (unitless)") # Table A1, row BOv, Simultaneous Fit
    bf_uterus <- fixed(1.17e-2)
    label("Blood-signal fraction in uterus sample, BUt (unitless)") # Table A1, row BUt, Simultaneous Fit
    bf_bladder <- fixed(6.32e-4)
    label("Blood-signal fraction in bladder sample, BBl (unitless)") # Table A1, row BBl, Simultaneous Fit

    # =====================================================================
    # Fixed organ masses (g), used both in the blood-to-tissue flux and in
    # the %IA/g normalisation. Blood volume is a fixed structural constant.
    # =====================================================================
    w_blood <- fixed(2.2)
    label("Total blood volume, WTB (mL)") # Appendix A: "Total blood volume cannot be identified from data ... It is set to 2.2 mL (WTB)"
    w_tumor <- fixed(0.21)
    label("Tumour mass (g)") # Table 3, Tumor mean organ mass
    w_lung <- fixed(0.15)
    label("Lung mass (g)") # Table 3, Lungs mean organ mass
    w_liver <- fixed(1.13)
    label("Liver mass (g)") # Table 3, Liver mean organ mass
    w_spleen <- fixed(0.10)
    label("Spleen mass (g)") # Table 3, Spleen mean organ mass
    w_kidney <- fixed(0.31)
    label("Kidney mass (g)") # Table 3, Kidneys mean organ mass
    w_heart <- fixed(0.11)
    label("Heart mass (g)") # Table 3, Heart mean organ mass
    # Muscle mass is NOT reported anywhere in Delage 2021, its supplement, or
    # Table 3 (muscle was a sampled biodistribution tissue but was not among
    # the tabulated organ masses). Maintainer estimate: total skeletal muscle
    # of an 18.4 g mouse at ~38% of body weight (standard rodent body
    # composition). Author query filed; see vignette Errata. Muscle is a
    # peripheral tissue, so this value affects only the muscle output and the
    # minor muscle contribution to blood depletion.
    w_muscle <- fixed(7.0)
    label("Skeletal muscle mass; NOT REPORTED, maintainer estimate (g)") # not in Delage 2021; ~0.38 * 18.4 g body weight (standard rodent body composition)
    w_bone <- fixed(2.20)
    label("Bone (skeleton) mass (g)") # Table 3, Skeleton mean organ mass
    w_stomach <- fixed(0.26)
    label("Stomach mass (g)") # Table 3, Stomach mean organ mass
    w_small_intestine <- fixed(1.20)
    label("Small intestine mass (g)") # Table 3, Small intestine mean organ mass
    w_colon <- fixed(0.78)
    label("Colon (large intestine) mass (g)") # Table 3, Large intestine mean organ mass
    w_ovaries <- fixed(0.04)
    label("Ovaries mass (g)") # Table 3, Ovaries mean organ mass
    w_uterus <- fixed(0.11)
    label("Uterus mass (g)") # Table 3, Uterus mean organ mass
    w_bladder <- fixed(0.02)
    label("Urinary bladder mass (g)") # Table 3, Urinary Bladder mean organ mass

    # =====================================================================
    # Conjugate-property scenario covariates (1-DOTA reference defaults).
    # Override per simulation with a data column of the same name.
    # =====================================================================
    DOTA <- fixed(1)
    label("Number of DOTA chelators per antibody; scenario covariate (unitless)") # Table 1 / Section 3.1: conjugates carried 1, 2.5, 3, 6, 8.5, 11 DOTA; default is the 1-DOTA reference
    IR <- fixed(0.851)
    label("Immunoreactive fraction; scenario covariate (fraction)") # Table 2, 1 DOTA immunoreactivity 85.1% = 0.851 (fraction); see vignette for the per-conjugate values
  })

  model({
    # Covariate-adjusted blood-to-tissue rate constants (Appendix A text and
    # Figure A2). DOTA scales liver uptake; IR raises tumour / uterus uptake
    # and lowers spleen / bone uptake.
    kf_liver_e <- k_blood_liver * DOTA
    kf_tumor_e <- k_blood_tumor + a_ir_tumor * IR
    kf_uterus_e <- k_blood_uterus + a_ir_uterus * IR
    kf_spleen_e <- k_blood_spleen - a_ir_spleen * IR
    kf_bone_e <- k_blood_bone - a_ir_bone * IR

    # Total first-order loss coefficient from blood: transfer to every tissue
    # (mass-weighted) plus elimination.
    blood_loss <- k_blood_rest +
      kf_tumor_e * w_tumor +
      k_blood_lung * w_lung +
      kf_liver_e * w_liver +
      kf_spleen_e * w_spleen +
      k_blood_kidney * w_kidney +
      k_blood_heart * w_heart +
      k_blood_muscle * w_muscle +
      kf_bone_e * w_bone +
      k_blood_stomach * w_stomach +
      k_blood_small_intestine * w_small_intestine +
      k_blood_colon * w_colon +
      k_blood_ovaries * w_ovaries +
      kf_uterus_e * w_uterus +
      k_blood_bladder * w_bladder +
      k_elim

    # Central blood (F1): dose enters here as %IA.
    d/dt(blood) <- -blood_loss * blood +
      k_rest_blood * rest +
      k_tumor_blood * tumor +
      k_lung_blood * lung +
      k_liver_blood * liver +
      k_spleen_blood * spleen +
      k_kidney_blood * kidney +
      k_heart_blood * heart +
      k_muscle_blood * muscle +
      k_bone_blood * bone +
      k_stomach_blood * stomach +
      k_small_intestine_blood * small_intestine +
      k_colon_blood * colon +
      k_ovaries_blood * ovaries +
      k_uterus_blood * uterus +
      k_bladder_blood * bladder

    # Tissue compartments (F2..F16): mass-weighted influx minus first-order
    # return to blood.
    d/dt(rest) <- k_blood_rest * blood - k_rest_blood * rest
    d/dt(tumor) <- kf_tumor_e * w_tumor * blood - k_tumor_blood * tumor
    d/dt(lung) <- k_blood_lung * w_lung * blood - k_lung_blood * lung
    d/dt(liver) <- kf_liver_e * w_liver * blood - k_liver_blood * liver
    d/dt(spleen) <- kf_spleen_e * w_spleen * blood - k_spleen_blood * spleen
    d/dt(kidney) <- k_blood_kidney * w_kidney * blood - k_kidney_blood * kidney
    d/dt(heart) <- k_blood_heart * w_heart * blood - k_heart_blood * heart
    d/dt(muscle) <- k_blood_muscle * w_muscle * blood - k_muscle_blood * muscle
    d/dt(bone) <- kf_bone_e * w_bone * blood - k_bone_blood * bone
    d/dt(stomach) <- k_blood_stomach * w_stomach * blood - k_stomach_blood * stomach
    d/dt(small_intestine) <- k_blood_small_intestine * w_small_intestine * blood - k_small_intestine_blood * small_intestine
    d/dt(colon) <- k_blood_colon * w_colon * blood - k_colon_blood * colon
    d/dt(ovaries) <- k_blood_ovaries * w_ovaries * blood - k_ovaries_blood * ovaries
    d/dt(uterus) <- kf_uterus_e * w_uterus * blood - k_uterus_blood * uterus
    d/dt(bladder) <- k_blood_bladder * w_bladder * blood - k_bladder_blood * bladder

    # Observations (%IA/g): tissue content plus a fraction of blood signal,
    # normalised by organ mass (Appendix A, Figure A3). Cc is blood %IA/g.
    Cc <- blood / w_blood
    Ctumor <- (tumor + bf_tumor * blood) / w_tumor
    Clung <- (lung + bf_lung * blood) / w_lung
    Cliver <- (liver + bf_liver * blood) / w_liver
    Cspleen <- (spleen + bf_spleen * blood) / w_spleen
    Ckidney <- (kidney + bf_kidney * blood) / w_kidney
    Cheart <- (heart + bf_heart * blood) / w_heart
    Cmuscle <- (muscle + bf_muscle * blood) / w_muscle
    Cbone <- (bone + bf_bone * blood) / w_bone
    Cstomach <- (stomach + bf_stomach * blood) / w_stomach
    Csmallintestine <- (small_intestine + bf_si * blood) / w_small_intestine
    Ccolon <- (colon + bf_colon * blood) / w_colon
    Covaries <- (ovaries + bf_ovaries * blood) / w_ovaries
    Cuterus <- (uterus + bf_uterus * blood) / w_uterus
    Cbladder <- (bladder + bf_bladder * blood) / w_bladder
    # No residual-error or IIV model: Delage 2021 is a deterministic
    # least-squares biodistribution fit and reports neither.
  })
}
