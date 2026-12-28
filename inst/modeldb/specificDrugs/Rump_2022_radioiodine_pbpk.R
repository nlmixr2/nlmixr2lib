Rump_2022_radioiodine_pbpk <- function() {
  description <- paste(
    "PBPK (whole-body mother-fetus biokinetic and internal dosimetry model,",
    "Berkeley Madonna). Radioiodine (iodine-131) disposition and competitive",
    "thyroid blocking by stable iodine (iodine-127) across human pregnancy",
    "(Rump et al. 2022, Arch Toxicol). Extends the 21-compartment Berkovski",
    "(2002) / ICRP (2001) pregnancy model (14 maternal + 7 fetoplacental",
    "compartments) by duplicating the network for radioiodide and stable",
    "iodide (42 physiological states + 2 thyroid radioactive-decay sinks =",
    "44 ODE states) and replacing first-order uptake at 6 sodium-iodide",
    "symporter (NIS) sites with competitive Michaelis-Menten kinetics",
    "(Km = 9 umol/L; Tmax = Km * k * Vd). Parameterized across 9 pregnancy",
    "stages via gestational age GA (weeks; post-conceptional age pca =",
    "max(0, GA - 2), matching post-conceptional weeks 0, 3, 8, 12, 16, 24,",
    "32, 36, and 38) with Marinelli/Quimby beta+gamma thyroid equivalent",
    "dose outputs (mSv). Deterministic forward simulation (no IIV or",
    "residual error). Implements the verified competitive-uptake and",
    "dosimetry model; the unprinted Wolff-Chaikoff switch-on/switch-off",
    "mechanism (whose fetal baseline iodine content and escape equations",
    "are not published) is omitted (see vignette Errata)."
  )
  reference <- paste(
    "Rump A, Hermann C, Lamkowski A, Abend M, Port M. Simulations of",
    "radioiodine exposure and protective thyroid blocking in a new",
    "biokinetic model of the mother-fetus unit at different pregnancy ages.",
    "Arch Toxicol. 2022;96(11):2947-2965. doi:10.1007/s00204-022-03331-0.",
    "Base first-order compartment structure and rate constants adapted from",
    "Berkovski V (2002) Radiat Prot Dosimetry 99:177-182 and ICRP",
    "Publication 88 (2001)."
  )
  vignette <- "Rump_2022_radioiodine_pbpk"
  dosing <- c("blood", "blood_stable")
  units <- list(time = "day", dosing = "umol", concentration = "umol/L")

  paper_specific_compartments <- c(
    "blood",
    "thyroid_iodide",
    "thyroid_organic",
    "salivary",
    "gastric_mucosa",
    "small_intestine",
    "upper_large_intestine",
    "lower_large_intestine",
    "other_iodide",
    "other_organic",
    "ovaries",
    "urinary_bladder",
    "uteroplacental_iodide",
    "uteroplacental_organic",
    "amniotic_iodide",
    "amniotic_organic",
    "fetal_iodide",
    "fetal_thyroid",
    "fetal_organic",
    "decay_thyroid_m",
    "decay_thyroid_f",
    "blood_stable",
    "thyroid_iodide_stable",
    "thyroid_organic_stable",
    "salivary_stable",
    "gastric_mucosa_stable",
    "stomach_stable",
    "small_intestine_stable",
    "upper_large_intestine_stable",
    "lower_large_intestine_stable",
    "other_iodide_stable",
    "other_organic_stable",
    "ovaries_stable",
    "kidney_stable",
    "urinary_bladder_stable",
    "uteroplacental_iodide_stable",
    "uteroplacental_organic_stable",
    "amniotic_iodide_stable",
    "amniotic_organic_stable",
    "fetal_iodide_stable",
    "fetal_thyroid_stable",
    "fetal_organic_stable"
  )

  compartmentData <- list(
    blood = list(analyte = "iodine-131", units = "umol", specimen = "whole blood", verified = TRUE),
    thyroid_iodide = list(analyte = "iodine-131", units = "umol", specimen = "tissue", verified = TRUE),
    thyroid_organic = list(analyte = "iodine-131", units = "umol", specimen = "tissue", verified = TRUE),
    salivary = list(analyte = "iodine-131", units = "umol", specimen = "tissue", verified = TRUE),
    gastric_mucosa = list(analyte = "iodine-131", units = "umol", specimen = "tissue", verified = TRUE),
    stomach = list(analyte = "iodine-131", units = "umol", specimen = "administration site", verified = TRUE),
    small_intestine = list(analyte = "iodine-131", units = "umol", specimen = "administration site", verified = TRUE),
    upper_large_intestine = list(analyte = "iodine-131", units = "umol", specimen = "faeces", verified = TRUE),
    lower_large_intestine = list(analyte = "iodine-131", units = "umol", specimen = "faeces", verified = TRUE),
    other_iodide = list(analyte = "iodine-131", units = "umol", specimen = "tissue", verified = TRUE),
    other_organic = list(analyte = "iodine-131", units = "umol", specimen = "tissue", verified = TRUE),
    ovaries = list(analyte = "iodine-131", units = "umol", specimen = "tissue", verified = TRUE),
    kidney = list(analyte = "iodine-131", units = "umol", specimen = "tissue", verified = TRUE),
    urinary_bladder = list(analyte = "iodine-131", units = "umol", specimen = "urine", verified = TRUE),
    uteroplacental_iodide = list(analyte = "iodine-131", units = "umol", specimen = "tissue", verified = TRUE),
    uteroplacental_organic = list(analyte = "iodine-131", units = "umol", specimen = "tissue", verified = TRUE),
    amniotic_iodide = list(analyte = "iodine-131", units = "umol", specimen = "not applicable", verified = TRUE),
    amniotic_organic = list(analyte = "iodine-131", units = "umol", specimen = "not applicable", verified = TRUE),
    fetal_iodide = list(analyte = "iodine-131", units = "umol", specimen = "tissue", verified = TRUE),
    fetal_thyroid = list(analyte = "iodine-131", units = "umol", specimen = "tissue", verified = TRUE),
    fetal_organic = list(analyte = "iodine-131", units = "umol", specimen = "tissue", verified = TRUE),
    decay_thyroid_m = list(analyte = "iodine-131", units = "umol", specimen = "not applicable", verified = TRUE),
    decay_thyroid_f = list(analyte = "iodine-131", units = "umol", specimen = "not applicable", verified = TRUE),
    blood_stable = list(analyte = "iodide", units = "umol", specimen = "whole blood", verified = TRUE),
    thyroid_iodide_stable = list(analyte = "iodide", units = "umol", specimen = "tissue", verified = TRUE),
    thyroid_organic_stable = list(analyte = "iodide", units = "umol", specimen = "tissue", verified = TRUE),
    salivary_stable = list(analyte = "iodide", units = "umol", specimen = "tissue", verified = TRUE),
    gastric_mucosa_stable = list(analyte = "iodide", units = "umol", specimen = "tissue", verified = TRUE),
    stomach_stable = list(analyte = "iodide", units = "umol", specimen = "administration site", verified = TRUE),
    small_intestine_stable = list(
      analyte = "iodide",
      units = "umol",
      specimen = "administration site",
      verified = TRUE
    ),
    upper_large_intestine_stable = list(analyte = "iodide", units = "umol", specimen = "faeces", verified = TRUE),
    lower_large_intestine_stable = list(analyte = "iodide", units = "umol", specimen = "faeces", verified = TRUE),
    other_iodide_stable = list(analyte = "iodide", units = "umol", specimen = "tissue", verified = TRUE),
    other_organic_stable = list(analyte = "iodide", units = "umol", specimen = "tissue", verified = TRUE),
    ovaries_stable = list(analyte = "iodide", units = "umol", specimen = "tissue", verified = TRUE),
    kidney_stable = list(analyte = "iodide", units = "umol", specimen = "tissue", verified = TRUE),
    urinary_bladder_stable = list(analyte = "iodide", units = "umol", specimen = "urine", verified = TRUE),
    uteroplacental_iodide_stable = list(analyte = "iodide", units = "umol", specimen = "tissue", verified = TRUE),
    uteroplacental_organic_stable = list(analyte = "iodide", units = "umol", specimen = "tissue", verified = TRUE),
    amniotic_iodide_stable = list(analyte = "iodide", units = "umol", specimen = "not applicable", verified = TRUE),
    amniotic_organic_stable = list(analyte = "iodide", units = "umol", specimen = "not applicable", verified = TRUE),
    fetal_iodide_stable = list(analyte = "iodide", units = "umol", specimen = "tissue", verified = TRUE),
    fetal_thyroid_stable = list(analyte = "iodide", units = "umol", specimen = "tissue", verified = TRUE),
    fetal_organic_stable = list(analyte = "iodide", units = "umol", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list(
    GA = list(
      description = "Gestational age (menstrual weeks)",
      units = "weeks",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Converted internally to post-conceptional pregnancy age via",
        "pca = max(0, GA - 2) per Rump 2022 Methods ('This paper gives",
        "pregnancy age as post-conceptional age (i.e., gestational age",
        "minus 2 weeks)'). GA = 0 or 2 weeks maps to pca = 0 (non-pregnant",
        "baseline); GA = 5, 10, 14, 18, 26, 34, 38, and 40 weeks map to",
        "Tables 1-3 post-conceptional weeks 3, 8, 12, 16, 24, 32, 36, and",
        "38. Held constant during each acute exposure simulation; values",
        "between tabulated weeks are piecewise-linearly interpolated."
      ),
      source_name = "Pregnancy week (post-conceptional age = GA - 2)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    n_studies = NA_integer_,
    age_range = "adult pregnant women (post-conceptional weeks 0 to 38; gestational age 2 to 40 weeks) and fetus (weeks 12 to 38)",
    weight_range = "maternal blood Vd 7 L; fetal body weight 90 g (week 12) to 3,617 g (week 38) (Table 1)",
    sex_female_pct = 100,
    disease_state = paste(
      "Healthy reference non-pregnant and pregnant women and fetuses",
      "exposed to acute radioiodine (I-131) with or without stable iodine",
      "thyroid blocking; validated against IMBA/ICRP, Berkovski (2002),",
      "Rump (2019), and historical human maternal/fetal uptake datasets",
      "(Chapman 1948, Hodges 1955, Evans 1967)."
    ),
    dose_range = paste(
      "Acute IV bolus to maternal blood: I-131 100 to 5e15 Bq (standard",
      "scenario 700,000 Bq = 1.1616e-6 umol using 4.6e15 Bq/g and MW 131);",
      "stable iodine 0.1 to 1,000 mg (recommended 100 mg = 788.02 umol",
      "using MW 126.90 g/mol)."
    ),
    regions = "Germany (Bundeswehr Institute of Radiobiology); reference human physiological data",
    notes = paste(
      "Deterministic biokinetic-dosimetric model parameterized from",
      "published reference physiological and kinetic tables (Tables 1-4).",
      "No individual-level clinical fitting or IIV is estimated."
    )
  )

  ini({
    # ---------------------------------------------------------------------
    # Sodium-iodide symporter (NIS) Michaelis-Menten & volume constants
    # (Methods; Table 1; Table 2)
    # ---------------------------------------------------------------------
    km_nis <- fixed(9.0); label("Human sodium-iodide symporter Michaelis-Menten constant Km (umol/L)") # Methods: 'For the human NI symporter, a Km of 9 umol.l-1 has been reported (Darouzet et al. 2014)'
    vd_blood <- fixed(7.0); label("Maternal blood compartment iodide volume of distribution (L)") # Table 1 'Vd blood (l)' = 7 across all pregnancy weeks (Berkovski 2002)

    # Constant NIS carrier-mediated first-order equivalent rate constants
    # (Table 2; Tmax = km_nis * vd_blood * k = 63 * k in umol/day)
    ktr_blood_thyroid_iodide <- fixed(2.3); label("Maternal blood to thyroid iodide NIS base rate constant (1/day)") # Table 2 'Blood to thyroid iodide k' = 2.3 (Km = 63 umol, Tmax = 144.9 umol/d)
    ktr_blood_salivary <- fixed(3.0); label("Maternal blood to salivary glands NIS base rate constant (1/day)") # Table 2 'Blood to salivary gland k' = 3.0 (Km = 63 umol, Tmax = 189 umol/d)
    ktr_blood_gastric_mucosa <- fixed(8.6); label("Maternal blood to gastric secretory cells NIS base rate constant (1/day)") # Table 2 'Blood to gastric secretory cells k' = 8.6 (Km = 63 umol, Tmax = 541.8 umol/d)
    ktr_blood_placenta <- fixed(33.0); label("Maternal blood to placenta iodide NIS base rate constant from week 8 (1/day)") # Table 2 'Blood to placenta iodide k' = 33 from week 8 (Km = 63 umol, Tmax = 2079 umol/d)

    # ---------------------------------------------------------------------
    # Pregnancy-invariant first-order rate constants (Table 4, 1/day)
    # Note: Table 4 also lists 'Blood to thyroid iodide = 2.3', which is
    # replaced by the saturable NIS flux in Table 2 (not duplicated).
    # ---------------------------------------------------------------------
    ktr_stomach_blood <- fixed(40.0); label("Stomach to maternal blood transfer rate constant (1/day)") # Table 4 'Stomach to blood' = 40
    lkst <- fixed(log(24.0)); label("Stomach to small intestine gastric emptying rate constant (1/day)") # Table 4 'Stomach to small intestine' = 24
    ktr_small_intestine_blood <- fixed(300.0); label("Small intestine to maternal blood transfer rate constant (1/day)") # Table 4 'Small intestine to blood' = 300
    ktr_small_intestine_colon <- fixed(6.0); label("Small intestine to upper large intestine transfer rate constant (1/day)") # Table 4 'Small intestine to upper low intestine' [sic] = 6
    ktr_blood_other_iodide <- fixed(48.0); label("Maternal blood to iodide in other tissues rate constant (1/day)") # Table 4 'Blood to iodide in other' = 48
    ktr_blood_ovaries <- fixed(17.0); label("Maternal blood to ovaries transfer rate constant (1/day)") # Table 4 'Blood to ovaries' = 17
    ktr_other_iodide_blood <- fixed(19.0); label("Iodide in other tissues to maternal blood transfer rate constant (1/day)") # Table 4 'Iodide in other to blood' = 19
    ktr_thyroid_iodide_blood <- fixed(1.6); label("Maternal thyroid iodide to blood efflux rate constant (1/day)") # Table 4 'Thyroid iodide to blood' = 1.6
    ktr_ovaries_blood <- fixed(590.0); label("Ovaries to maternal blood transfer rate constant (1/day)") # Table 4 'Ovaries to blood' = 590
    ktr_salivary_stomach <- fixed(10.0); label("Salivary glands to stomach transfer rate constant (1/day)") # Table 4 'Salivary glands to stomach' = 10
    ktr_gastric_mucosa_stomach <- fixed(20.0); label("Gastric secretory cells to stomach transfer rate constant (1/day)") # Table 4 'Gastric secretory cells to stomach' = 20
    ktr_kidney_bladder <- fixed(10.0); label("Kidneys to urinary bladder transfer rate constant (1/day)") # Table 4 'Kidneys to urinary bladder' = 10
    ktr_fetal_thyroid_organic <- fixed(0.035); label("Fetal thyroid to fetal organic iodine secretion rate constant (1/day)") # Table 4 'Fetal thyroid to fetal organic iodine' = 0.035
    ktr_fetal_organic_iodide <- fixed(0.13); label("Fetal organic iodine to fetal iodide deiodination rate constant (1/day)") # Table 4 'Fetal organic iodine to fetal iodide' = 0.13
    ktr_upper_lower_colon <- fixed(1.8); label("Upper large intestine to lower large intestine transfer rate constant (1/day)") # Table 4 'Upper large intestine to lower large intestine' = 1.8
    ktr_lower_colon_feces <- fixed(1.0); label("Lower large intestine to feces excretion rate constant (1/day)") # Table 4 'Lower large intestine to feces' = 1
    ktr_bladder_urine <- fixed(12.0); label("Urinary bladder to urine excretion rate constant (1/day)") # Table 4 'Urinary bladder to urine' = 12

    # ---------------------------------------------------------------------
    # Physical radioactive half-life of I-131 (Methods)
    # ---------------------------------------------------------------------
    thalf_i131 <- fixed(8.02); label("Iodine-131 physical radioactive half-life (day)") # Methods 'Calculation of the thyroid equivalent dose': 'physical T1/2 = 8.02 d'
  })

  model({
    kst <- exp(lkst)

    # =====================================================================
    # 1. Post-conceptional pregnancy age (pca, weeks) from canonical GA
    #    Methods: 'post-conceptional age (i.e., gestational age minus 2 weeks)'
    # =====================================================================
    pca <- GA - 2
    if (pca < 0) {
      pca <- 0
    }
    if (pca > 38) {
      pca <- 38
    }

    # =====================================================================
    # 2. Pregnancy-stage physiological and kinetic parameters (Tables 1-3)
    #    Exact values at the 9 tabulated knots (pca = 0, 3, 8, 12, 16, 24,
    #    32, 36, 38 weeks) with piecewise-linear interpolation between knots.
    #    Table 1 fetal Vd typo at weeks 32/36/38 ('1,156', '1,593', '1,808.5')
    #    corrected to 1.156, 1.593, 1.8085 L (50% of fetal weight, matching
    #    Table 2 Km = 9 * Vd to 6 significant figures).
    # =====================================================================
    if (pca <= 3) {
      w <- pca / 3
      wt_thyroid_m <- 16.0
      rad_thyroid_m <- 1.270
      k_b_thyo <- 2.3 + w * (5.1 - 2.3)
      k_b_kid <- 6.4 + w * (7.0 - 6.4)
      k_b_ami <- w * 0.75
      k_oo_io <- 0.03 + w * (0.038 - 0.03)
      k_oo_uli <- 0.0074 + w * (0.0094 - 0.0074)
      k_oo_upo <- 0.0
      k_oo_amo <- w * 5.5
      k_upi_b <- 11000.0
      k_upi_fi <- 0.0
      k_upo_oo <- 18000.0
      k_fi_upi <- 0.0
      k_thyo_oo <- 0.0063 + w * (0.013 - 0.0063)
      k_ami_b <- 130.0
      k_ami_fi <- 0.0
      k_amo_oo <- 6400.0
      k_amo_fi <- 0.0
      k_b_pla_eff <- 0.0
      vd_fetus <- 1.0
      wt_thyroid_f <- 1.0
      rad_thyroid_f <- 0.0
      k_fi_fth <- 0.0
      fetus_active <- 0.0
    } else if (pca <= 8) {
      w <- (pca - 3) / 5
      wt_thyroid_m <- 16.0
      rad_thyroid_m <- 1.270
      k_b_thyo <- 5.1 + w * (6.5 - 5.1)
      k_b_kid <- 7.0 + w * (8.9 - 7.0)
      k_b_ami <- 0.75
      k_oo_io <- 0.038
      k_oo_uli <- 0.0094
      k_oo_upo <- w * 18.0
      k_oo_amo <- 5.5
      k_upi_b <- 11000.0
      k_upi_fi <- 0.0
      k_upo_oo <- 18000.0
      k_fi_upi <- 0.0
      k_thyo_oo <- 0.013
      k_ami_b <- 130.0
      k_ami_fi <- 0.0
      k_amo_oo <- 6400.0
      k_amo_fi <- 0.0
      k_b_pla_eff <- w * ktr_blood_placenta
      vd_fetus <- 1.0
      wt_thyroid_f <- 1.0
      rad_thyroid_f <- 0.0
      k_fi_fth <- 0.0
      fetus_active <- 0.0
    } else if (pca < 12) {
      w <- (pca - 8) / 4
      wt_thyroid_m <- 16.0 + w * (16.93 - 16.0)
      rad_thyroid_m <- 1.270 + w * (1.294 - 1.270)
      k_b_thyo <- 6.5 + w * (7.5 - 6.5)
      k_b_kid <- 8.9 + w * (10.0 - 8.9)
      k_b_ami <- 0.75
      k_oo_io <- 0.038
      k_oo_uli <- 0.0094
      k_oo_upo <- 18.0 + w * (20.0 - 18.0)
      k_oo_amo <- 5.5
      k_upi_b <- 11000.0 + w * (3600.0 - 11000.0)
      k_upi_fi <- 0.0
      k_upo_oo <- 18000.0 + w * (7600.0 - 18000.0)
      k_fi_upi <- 0.0
      k_thyo_oo <- 0.013
      k_ami_b <- 130.0 + w * (43.0 - 130.0)
      k_ami_fi <- 0.0
      k_amo_oo <- 6400.0 + w * (2300.0 - 6400.0)
      k_amo_fi <- 0.0
      k_b_pla_eff <- ktr_blood_placenta
      vd_fetus <- 1.0
      wt_thyroid_f <- 1.0
      rad_thyroid_f <- 0.0
      k_fi_fth <- 0.0
      fetus_active <- 0.0
    } else if (pca <= 16) {
      w <- (pca - 12) / 4
      wt_thyroid_m <- 16.93
      rad_thyroid_m <- 1.294
      k_b_thyo <- 7.5 + w * (8.4 - 7.5)
      k_b_kid <- 10.0 + w * (12.0 - 10.0)
      k_b_ami <- 0.75
      k_oo_io <- 0.038
      k_oo_uli <- 0.0094
      k_oo_upo <- 20.0 + w * (24.0 - 20.0)
      k_oo_amo <- 5.5
      k_upi_b <- 3600.0 + w * (1400.0 - 3600.0)
      k_upi_fi <- 33.0
      k_upo_oo <- 7600.0 + w * (3900.0 - 7600.0)
      k_fi_upi <- 100.0 + w * (60.0 - 100.0)
      k_thyo_oo <- 0.013
      k_ami_b <- 43.0 + w * (17.0 - 43.0)
      k_ami_fi <- 0.25
      k_amo_oo <- 2300.0 + w * (990.0 - 2300.0)
      k_amo_fi <- 0.25
      k_b_pla_eff <- ktr_blood_placenta
      vd_fetus <- 0.045 + w * (0.111 - 0.045)
      wt_thyroid_f <- 0.101 + w * (0.166 - 0.101)
      rad_thyroid_f <- 0.197 + w * (0.252 - 0.197)
      k_fi_fth <- 1.8 + w * (3.5 - 1.8)
      fetus_active <- 1.0
    } else if (pca <= 24) {
      w <- (pca - 16) / 8
      wt_thyroid_m <- 16.93
      rad_thyroid_m <- 1.294
      k_b_thyo <- 8.4 + w * (9.3 - 8.4)
      k_b_kid <- 12.0 + w * (13.0 - 12.0)
      k_b_ami <- 0.75
      k_oo_io <- 0.038
      k_oo_uli <- 0.0094
      k_oo_upo <- 24.0 + w * (31.0 - 24.0)
      k_oo_amo <- 5.5
      k_upi_b <- 1400.0 + w * (510.0 - 1400.0)
      k_upi_fi <- 33.0
      k_upo_oo <- 3900.0 + w * (1900.0 - 3900.0)
      k_fi_upi <- 60.0 + w * (35.0 - 60.0)
      k_thyo_oo <- 0.013
      k_ami_b <- 17.0 + w * (6.0 - 17.0)
      k_ami_fi <- 0.25
      k_amo_oo <- 990.0 + w * (380.0 - 990.0)
      k_amo_fi <- 0.25
      k_b_pla_eff <- ktr_blood_placenta
      vd_fetus <- 0.111 + w * (0.451 - 0.111)
      wt_thyroid_f <- 0.166 + w * (0.475 - 0.166)
      rad_thyroid_f <- 0.252 + w * (0.392 - 0.252)
      k_fi_fth <- 3.5 + w * (5.0 - 3.5)
      fetus_active <- 1.0
    } else if (pca <= 32) {
      w <- (pca - 24) / 8
      wt_thyroid_m <- 16.93 + w * (18.38 - 16.93)
      rad_thyroid_m <- 1.294 + w * (1.330 - 1.294)
      k_b_thyo <- 9.3 + w * (9.1 - 9.3)
      k_b_kid <- 13.0 + w * (12.0 - 13.0)
      k_b_ami <- 0.75
      k_oo_io <- 0.038
      k_oo_uli <- 0.0094
      k_oo_upo <- 31.0 + w * (40.0 - 31.0)
      k_oo_amo <- 5.5
      k_upi_b <- 510.0 + w * (270.0 - 510.0)
      k_upi_fi <- 33.0
      k_upo_oo <- 1900.0 + w * (1500.0 - 1900.0)
      k_fi_upi <- 35.0 + w * (20.0 - 35.0)
      k_thyo_oo <- 0.013
      k_ami_b <- 6.0 + w * (3.2 - 6.0)
      k_ami_fi <- 0.25
      k_amo_oo <- 380.0 + w * (230.0 - 380.0)
      k_amo_fi <- 0.25
      k_b_pla_eff <- ktr_blood_placenta
      vd_fetus <- 0.451 + w * (1.156 - 0.451)
      wt_thyroid_f <- 0.475 + w * (1.05 - 0.475)
      rad_thyroid_f <- 0.392 + w * (0.471 - 0.392)
      k_fi_fth <- 5.0 + w * (6.0 - 5.0)
      fetus_active <- 1.0
    } else if (pca <= 36) {
      w <- (pca - 32) / 4
      wt_thyroid_m <- 18.38
      rad_thyroid_m <- 1.330
      k_b_thyo <- 9.1 + w * (8.8 - 9.1)
      k_b_kid <- 12.0
      k_b_ami <- 0.75
      k_oo_io <- 0.038
      k_oo_uli <- 0.0094
      k_oo_upo <- 40.0 + w * (46.0 - 40.0)
      k_oo_amo <- 5.5
      k_upi_b <- 270.0 + w * (190.0 - 270.0)
      k_upi_fi <- 33.0
      k_upo_oo <- 1500.0
      k_fi_upi <- 20.0 + w * (15.0 - 20.0)
      k_thyo_oo <- 0.013
      k_ami_b <- 3.2 + w * (2.2 - 3.2)
      k_ami_fi <- 0.25
      k_amo_oo <- 230.0 + w * (200.0 - 230.0)
      k_amo_fi <- 0.25
      k_b_pla_eff <- ktr_blood_placenta
      vd_fetus <- 1.156 + w * (1.593 - 1.156)
      wt_thyroid_f <- 1.05 + w * (1.25 - 1.05)
      rad_thyroid_f <- 0.471 + w * (0.502 - 0.471)
      k_fi_fth <- 6.0
      fetus_active <- 1.0
    } else {
      w <- (pca - 36) / 2
      wt_thyroid_m <- 18.38 + w * (19.83 - 18.38)
      rad_thyroid_m <- 1.330 + w * (1.364 - 1.330)
      k_b_thyo <- 8.8 + w * (8.7 - 8.8)
      k_b_kid <- 12.0
      k_b_ami <- 0.75
      k_oo_io <- 0.038
      k_oo_uli <- 0.0094
      k_oo_upo <- 46.0 + w * (51.0 - 46.0)
      k_oo_amo <- 5.5
      k_upi_b <- 190.0 + w * (160.0 - 190.0)
      k_upi_fi <- 33.0
      k_upo_oo <- 1500.0 + w * (1600.0 - 1500.0)
      k_fi_upi <- 15.0 + w * (12.0 - 15.0)
      k_thyo_oo <- 0.013
      k_ami_b <- 2.2 + w * (1.9 - 2.2)
      k_ami_fi <- 0.25
      k_amo_oo <- 200.0 + w * (190.0 - 200.0)
      k_amo_fi <- 0.25
      k_b_pla_eff <- ktr_blood_placenta
      vd_fetus <- 1.593 + w * (1.8085 - 1.593)
      wt_thyroid_f <- 1.25 + w * (1.30 - 1.25)
      rad_thyroid_f <- 0.502 + w * (0.516 - 0.502)
      k_fi_fth <- 6.0
      fetus_active <- 1.0
    }

    # =====================================================================
    # 3. Derived Michaelis-Menten parameters in molar amount units (Table 2)
    #    Km# = Km * Vd (umol); Tmax = Km# * k (umol/day)
    # =====================================================================
    km_m <- km_nis * vd_blood
    km_f <- km_nis * vd_fetus
    tmax_b_thyi <- km_m * ktr_blood_thyroid_iodide
    tmax_b_thyo <- km_m * k_b_thyo
    tmax_b_sal <- km_m * ktr_blood_salivary
    tmax_b_gsc <- km_m * ktr_blood_gastric_mucosa
    tmax_b_pla <- km_m * k_b_pla_eff
    tmax_fi_fth <- km_f * k_fi_fth

    lam_decay <- log(2) / thalf_i131

    # Competitive NIS denominators (umol)
    denom_m <- km_m + blood + blood_stable
    denom_f <- km_f + fetal_iodide + fetal_iodide_stable

    # =====================================================================
    # 4. Radioiodine (I-131) competitive NIS fluxes and 21+2 ODEs (umol/day)
    # =====================================================================
    f_r_b_thyi <- tmax_b_thyi * blood / denom_m
    f_r_b_thyo <- tmax_b_thyo * blood / denom_m
    f_r_b_sal <- tmax_b_sal * blood / denom_m
    f_r_b_gsc <- tmax_b_gsc * blood / denom_m
    f_r_b_pla <- tmax_b_pla * blood / denom_m
    f_r_fi_fth <- tmax_fi_fth * fetal_iodide / denom_f

    d/dt(blood) <- ktr_stomach_blood * stomach +
      ktr_small_intestine_blood * small_intestine +
      ktr_other_iodide_blood * other_iodide +
      ktr_thyroid_iodide_blood * thyroid_iodide +
      ktr_ovaries_blood * ovaries +
      k_upi_b * uteroplacental_iodide +
      k_ami_b * amniotic_iodide -
      f_r_b_thyi - f_r_b_thyo - f_r_b_sal - f_r_b_gsc - f_r_b_pla -
      (ktr_blood_other_iodide + ktr_blood_ovaries + k_b_kid + k_b_ami) * blood
    d/dt(thyroid_iodide) <- f_r_b_thyi - (ktr_thyroid_iodide_blood + lam_decay) * thyroid_iodide
    d/dt(thyroid_organic) <- f_r_b_thyo - (k_thyo_oo + lam_decay) * thyroid_organic
    d/dt(salivary) <- f_r_b_sal - ktr_salivary_stomach * salivary
    d/dt(gastric_mucosa) <- f_r_b_gsc - ktr_gastric_mucosa_stomach * gastric_mucosa
    d/dt(stomach) <- ktr_salivary_stomach * salivary +
      ktr_gastric_mucosa_stomach * gastric_mucosa -
      (ktr_stomach_blood + kst) * stomach
    d/dt(small_intestine) <- kst * stomach -
      (ktr_small_intestine_blood + ktr_small_intestine_colon) * small_intestine
    d/dt(upper_large_intestine) <- ktr_small_intestine_colon * small_intestine +
      k_oo_uli * other_organic - ktr_upper_lower_colon * upper_large_intestine
    d/dt(lower_large_intestine) <- ktr_upper_lower_colon * upper_large_intestine -
      ktr_lower_colon_feces * lower_large_intestine
    d/dt(other_iodide) <- ktr_blood_other_iodide * blood + k_oo_io * other_organic -
      ktr_other_iodide_blood * other_iodide
    d/dt(other_organic) <- k_thyo_oo * thyroid_organic +
      k_upo_oo * uteroplacental_organic + k_amo_oo * amniotic_organic -
      (k_oo_io + k_oo_uli + k_oo_upo + k_oo_amo) * other_organic
    d/dt(ovaries) <- ktr_blood_ovaries * blood - ktr_ovaries_blood * ovaries
    d/dt(kidney) <- k_b_kid * blood - ktr_kidney_bladder * kidney
    d/dt(urinary_bladder) <- ktr_kidney_bladder * kidney - ktr_bladder_urine * urinary_bladder
    d/dt(uteroplacental_iodide) <- f_r_b_pla + k_fi_upi * fetal_iodide -
      (k_upi_b + k_upi_fi) * uteroplacental_iodide
    d/dt(uteroplacental_organic) <- k_oo_upo * other_organic -
      k_upo_oo * uteroplacental_organic
    d/dt(amniotic_iodide) <- k_b_ami * blood -
      (k_ami_b + k_ami_fi) * amniotic_iodide
    d/dt(amniotic_organic) <- k_oo_amo * other_organic -
      (k_amo_oo + k_amo_fi) * amniotic_organic
    d/dt(fetal_iodide) <- k_upi_fi * uteroplacental_iodide +
      k_ami_fi * amniotic_iodide + k_amo_fi * amniotic_organic +
      ktr_fetal_organic_iodide * fetal_organic - f_r_fi_fth - k_fi_upi * fetal_iodide
    d/dt(fetal_thyroid) <- f_r_fi_fth - (ktr_fetal_thyroid_organic + lam_decay) * fetal_thyroid
    d/dt(fetal_organic) <- ktr_fetal_thyroid_organic * fetal_thyroid -
      ktr_fetal_organic_iodide * fetal_organic

    # Cumulative thyroid radioactive-decay sinks (umol; Methods)
    d/dt(decay_thyroid_m) <- lam_decay * (thyroid_iodide + thyroid_organic)
    d/dt(decay_thyroid_f) <- lam_decay * fetal_thyroid

    # =====================================================================
    # 5. Stable iodine (I-127) competitive NIS fluxes and 21 ODEs (umol/day)
    # =====================================================================
    f_s_b_thyi <- tmax_b_thyi * blood_stable / denom_m
    f_s_b_thyo <- tmax_b_thyo * blood_stable / denom_m
    f_s_b_sal <- tmax_b_sal * blood_stable / denom_m
    f_s_b_gsc <- tmax_b_gsc * blood_stable / denom_m
    f_s_b_pla <- tmax_b_pla * blood_stable / denom_m
    f_s_fi_fth <- tmax_fi_fth * fetal_iodide_stable / denom_f

    d/dt(blood_stable) <- ktr_stomach_blood * stomach_stable +
      ktr_small_intestine_blood * small_intestine_stable +
      ktr_other_iodide_blood * other_iodide_stable +
      ktr_thyroid_iodide_blood * thyroid_iodide_stable +
      ktr_ovaries_blood * ovaries_stable +
      k_upi_b * uteroplacental_iodide_stable +
      k_ami_b * amniotic_iodide_stable -
      f_s_b_thyi - f_s_b_thyo - f_s_b_sal - f_s_b_gsc - f_s_b_pla -
      (ktr_blood_other_iodide + ktr_blood_ovaries + k_b_kid + k_b_ami) * blood_stable
    d/dt(thyroid_iodide_stable) <- f_s_b_thyi - ktr_thyroid_iodide_blood * thyroid_iodide_stable
    d/dt(thyroid_organic_stable) <- f_s_b_thyo - k_thyo_oo * thyroid_organic_stable
    d/dt(salivary_stable) <- f_s_b_sal - ktr_salivary_stomach * salivary_stable
    d/dt(gastric_mucosa_stable) <- f_s_b_gsc - ktr_gastric_mucosa_stomach * gastric_mucosa_stable
    d/dt(stomach_stable) <- ktr_salivary_stomach * salivary_stable +
      ktr_gastric_mucosa_stomach * gastric_mucosa_stable -
      (ktr_stomach_blood + kst) * stomach_stable
    d/dt(small_intestine_stable) <- kst * stomach_stable -
      (ktr_small_intestine_blood + ktr_small_intestine_colon) * small_intestine_stable
    d/dt(upper_large_intestine_stable) <- ktr_small_intestine_colon * small_intestine_stable +
      k_oo_uli * other_organic_stable - ktr_upper_lower_colon * upper_large_intestine_stable
    d/dt(lower_large_intestine_stable) <- ktr_upper_lower_colon * upper_large_intestine_stable -
      ktr_lower_colon_feces * lower_large_intestine_stable
    d/dt(other_iodide_stable) <- ktr_blood_other_iodide * blood_stable +
      k_oo_io * other_organic_stable - ktr_other_iodide_blood * other_iodide_stable
    d/dt(other_organic_stable) <- k_thyo_oo * thyroid_organic_stable +
      k_upo_oo * uteroplacental_organic_stable + k_amo_oo * amniotic_organic_stable -
      (k_oo_io + k_oo_uli + k_oo_upo + k_oo_amo) * other_organic_stable
    d/dt(ovaries_stable) <- ktr_blood_ovaries * blood_stable - ktr_ovaries_blood * ovaries_stable
    d/dt(kidney_stable) <- k_b_kid * blood_stable - ktr_kidney_bladder * kidney_stable
    d/dt(urinary_bladder_stable) <- ktr_kidney_bladder * kidney_stable -
      ktr_bladder_urine * urinary_bladder_stable
    d/dt(uteroplacental_iodide_stable) <- f_s_b_pla +
      k_fi_upi * fetal_iodide_stable - (k_upi_b + k_upi_fi) * uteroplacental_iodide_stable
    d/dt(uteroplacental_organic_stable) <- k_oo_upo * other_organic_stable -
      k_upo_oo * uteroplacental_organic_stable
    d/dt(amniotic_iodide_stable) <- k_b_ami * blood_stable -
      (k_ami_b + k_ami_fi) * amniotic_iodide_stable
    d/dt(amniotic_organic_stable) <- k_oo_amo * other_organic_stable -
      (k_amo_oo + k_amo_fi) * amniotic_organic_stable
    d/dt(fetal_iodide_stable) <- k_upi_fi * uteroplacental_iodide_stable +
      k_ami_fi * amniotic_iodide_stable + k_amo_fi * amniotic_organic_stable +
      ktr_fetal_organic_iodide * fetal_organic_stable - f_s_fi_fth - k_fi_upi * fetal_iodide_stable
    d/dt(fetal_thyroid_stable) <- f_s_fi_fth - ktr_fetal_thyroid_organic * fetal_thyroid_stable
    d/dt(fetal_organic_stable) <- ktr_fetal_thyroid_organic * fetal_thyroid_stable -
      ktr_fetal_organic_iodide * fetal_organic_stable

    # =====================================================================
    # 6. Derived concentrations and Marinelli/Quimby thyroid equivalent dose
    #    I-131 physics constants (Methods): mean beta energy = 0.18 MeV/decay,
    #    specific gamma-ray constant = 2.2 R/(mCi*h) at 1 cm, Avogadro =
    #    6.022e23 /mol, 1 MeV = 1.602176634e-13 J.
    #    1 umol * 6.022e17 * 0.18 * 1.602176634e-13 J / (wt_g * 1e-3 kg) * 1e3 mGy/Gy
    # =====================================================================
    Cc <- blood / vd_blood
    Cc_stable <- blood_stable / vd_blood
    Cfetal <- fetus_active * fetal_iodide / vd_fetus
    Cfetal_stable <- fetus_active * fetal_iodide_stable / vd_fetus
    thyroid_m_amt <- thyroid_iodide + thyroid_organic
    thyroid_m_stable_amt <- thyroid_iodide_stable + thyroid_organic_stable

    e_beta_i131 <- 0.18
    gamma_const_i131 <- 2.2
    beta_factor <- 6.022e17 * e_beta_i131 * 1.602176634e-13 * 1e6
    g_bar_m <- 3 * 3.141592653589793 * rad_thyroid_m
    frac_gamma_m <- (0.0346 * gamma_const_i131 * g_bar_m) /
      (73.8 * e_beta_i131 + 0.0346 * gamma_const_i131 * g_bar_m)
    dose_thyroid_m_beta <- decay_thyroid_m * beta_factor / wt_thyroid_m
    dose_thyroid_m <- dose_thyroid_m_beta / (1 - frac_gamma_m)

    g_bar_f <- 3 * 3.141592653589793 * rad_thyroid_f
    frac_gamma_f <- (0.0346 * gamma_const_i131 * g_bar_f) /
      (73.8 * e_beta_i131 + 0.0346 * gamma_const_i131 * g_bar_f)
    dose_thyroid_f_beta <- fetus_active * decay_thyroid_f * beta_factor / wt_thyroid_f
    dose_thyroid_f <- dose_thyroid_f_beta / (1 - frac_gamma_f)
  })
}
