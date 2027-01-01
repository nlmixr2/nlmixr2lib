Yang_2014_methylphenidate_monkey_adult_pbpk <- function() {
  description <- paste(
    "Preclinical (rhesus monkey, adult). PBPK (whole-body, flow-limited,",
    "acslX) for intravenous and oral immediate-release methylphenidate",
    "(d- and l-MPH) and its primary metabolite ritalinic acid (d- and l-RA)",
    "in adult rhesus monkeys (Macaca mulatta). Uses the symmetrical",
    "8-compartment plus 2-compartment GI PBPK structure of Text S2 with",
    "rhesus monkey physiological parameters (Table 2) and monkey body-water",
    "RA distribution volume (VbodyC = 0.693 L/kg). Hepatic hydrolysis,",
    "hepatic oxidation, oral uptake and RA urinary clearance constants are",
    "allometrically scaled from adult humans; gastric emptying is set to",
    "the monkey value (2.34 1/h/kg^-0.25) and gut metabolism constants are",
    "increased 25-fold over adult humans (K5dC = 1.05, K5lC = 35.65",
    "1/h/kg^0.75) to capture oral first-pass metabolism in adult monkeys.",
    "Doses in the acslX program are free-base MPH in ug (MPH hydrochloride",
    "doses multiply by 233.3062/269.77 = 0.8648 and split 50:50 between",
    "enantiomers). Deterministic typical-value model (no IIV or residual",
    "error reported)."
  )
  reference <- paste(
    "Yang X, Morris SM, Gearhart JM, Ruark CD, Paule MG, Slikker W,",
    "Mattison DR, Vitiello B, Twaddle NC, Doerge DR, Young JF, Fisher JW",
    "(2014). Development of a Physiologically Based Model to Describe the",
    "Pharmacokinetics of Methylphenidate in Juvenile and Adult Humans and",
    "Nonhuman Primates. PLoS One 9(9):e106101.",
    "doi:10.1371/journal.pone.0106101. PMID:25184666; PMCID:PMC4153582.",
    "Structure and equations from Text S2 (acslX PBPK model code);",
    "partition coefficients from Table 1; physiological parameters from",
    "Table 2 (Monkeys); chemical-specific parameters from Table 3",
    "(Adult Monkeys)."
  )
  vignette <- "Yang_2014_methylphenidate_pbpk"
  paper_specific_parameters <- c("ge_dc", "ge_lc", "k3_dc", "k3_lc")
  units <- list(time = "h", dosing = "ug", concentration = "ng/mL")

  # Oral doses enter stomach_d and stomach_l; IV doses enter central_d and
  # central_l (free-base ug, half of a racemic dose per enantiomer).
  dosing <- c("stomach_d", "stomach_l", "central_d", "central_l")

  paper_specific_compartments <- c(
    "central_ra_d",
    "urine_ra_d",
    "central_ra_l",
    "urine_ra_l"
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Scales cardiac output, gut metabolism, hepatic Vmax, hepatic",
        "oxidation clearance and RA urinary clearance as WT^0.75; scales",
        "gastric emptying and oral uptake rate constants as WT^-0.25;",
        "scales tissue, plasma and RA volumes linearly with WT. Calibration",
        "cohort: 4 adult female rhesus monkeys weighing 6.5-9.8 kg."
      ),
      source_name = "BW"
    ),
    SEXF = list(
      description = "Biological sex indicator, 1 = female, 0 = male",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male; Text S2 acslX defaults are the male values)",
      notes = paste(
        "Selects female vs male fractional adipose volume (0.199 vs 0.179)",
        "and gonad fractional flow and volume (Table 2 footnotes a and b).",
        "The NCTR adult monkey calibration cohort consisted of 4 females",
        "(SEXF = 1)."
      ),
      source_name = "male/female"
    )
  )

  compartmentData <- list(
    stomach_d = list(analyte = "d-methylphenidate", units = "ug", specimen = "administration site", verified = TRUE),
    gut_lumen_d = list(analyte = "d-methylphenidate", units = "ug", specimen = "administration site", verified = TRUE),
    central_d = list(analyte = "d-methylphenidate", units = "ug", specimen = "plasma", verified = TRUE),
    adipose_d = list(analyte = "d-methylphenidate", units = "ug", specimen = "tissue", verified = TRUE),
    gonads_d = list(analyte = "d-methylphenidate", units = "ug", specimen = "tissue", verified = TRUE),
    liver_d = list(analyte = "d-methylphenidate", units = "ug", specimen = "tissue", verified = TRUE),
    brain_d = list(analyte = "d-methylphenidate", units = "ug", specimen = "tissue", verified = TRUE),
    a_rapidly_perfused_d = list(analyte = "d-methylphenidate", units = "ug", specimen = "tissue", verified = TRUE),
    a_slowly_perfused_d = list(analyte = "d-methylphenidate", units = "ug", specimen = "tissue", verified = TRUE),
    heart_d = list(analyte = "d-methylphenidate", units = "ug", specimen = "tissue", verified = TRUE),
    central_ra_d = list(analyte = "d-ritalinic acid", units = "ug", specimen = "plasma", verified = TRUE),
    urine_ra_d = list(analyte = "d-ritalinic acid", units = "ug", specimen = "urine", verified = TRUE),
    stomach_l = list(analyte = "l-methylphenidate", units = "ug", specimen = "administration site", verified = TRUE),
    gut_lumen_l = list(analyte = "l-methylphenidate", units = "ug", specimen = "administration site", verified = TRUE),
    central_l = list(analyte = "l-methylphenidate", units = "ug", specimen = "plasma", verified = TRUE),
    adipose_l = list(analyte = "l-methylphenidate", units = "ug", specimen = "tissue", verified = TRUE),
    gonads_l = list(analyte = "l-methylphenidate", units = "ug", specimen = "tissue", verified = TRUE),
    liver_l = list(analyte = "l-methylphenidate", units = "ug", specimen = "tissue", verified = TRUE),
    brain_l = list(analyte = "l-methylphenidate", units = "ug", specimen = "tissue", verified = TRUE),
    a_rapidly_perfused_l = list(analyte = "l-methylphenidate", units = "ug", specimen = "tissue", verified = TRUE),
    a_slowly_perfused_l = list(analyte = "l-methylphenidate", units = "ug", specimen = "tissue", verified = TRUE),
    heart_l = list(analyte = "l-methylphenidate", units = "ug", specimen = "tissue", verified = TRUE),
    central_ra_l = list(analyte = "l-ritalinic acid", units = "ug", specimen = "plasma", verified = TRUE),
    urine_ra_l = list(analyte = "l-ritalinic acid", units = "ug", specimen = "urine", verified = TRUE)
  )

  population <- list(
    species = "rhesus monkey (Macaca mulatta)",
    n_subjects = 4L,
    n_studies = 1L,
    age_range = "adult",
    weight_range = "6.5-9.8 kg",
    sex_female_pct = 100,
    disease_state = "healthy adult rhesus monkeys",
    dose_range = "0.3 mg/kg IV and 0.3 mg/kg oral bolus gavage (Prang vehicle), single doses",
    regions = "United States (NCTR)",
    notes = paste(
      "Calibrated against NCTR preliminary vehicle study in 4 adult female",
      "rhesus monkeys given 0.3 mg/kg MPH intravenously and orally with",
      "plasma total MPH and total RA measured over 24 h (Methods, 'Key",
      "pharmacokinetic studies in nonhuman primates'; Figure 7)."
    )
  )

  ini({
    # All values are fixed: Yang 2014 is a deterministic PBPK model.

    # ---- Blood flows (Table 2, Monkeys; Text S2) ----
    qcc <- fixed(18.96); label("Cardiac output (L/h/kg^0.75)") # Table 2 QCC = 18.96 (Monkeys)
    fq_fat <- fixed(0.02); label("Fat blood flow; fraction of QC (fraction)") # Table 2 QFC = 0.02 (Monkeys)
    fq_brain <- fixed(0.07); label("Brain blood flow; fraction of QC (fraction)") # Table 2 QBC = 0.07 (Monkeys)
    fq_gonad <- fixed(0.00054); label("Gonad blood flow, male; fraction of QC (fraction)") # Table 2 QGC = 0.00054/0.00022 (footnote b: adult human)
    fq_gonad_f <- fixed(0.00022); label("Gonad blood flow, female; fraction of QC (fraction)") # Table 2 QGC = 0.00054/0.00022 (footnote b: adult human)
    fq_heart <- fixed(0.055); label("Heart blood flow; fraction of QC (fraction)") # Table 2 QHC = 0.055 (Monkeys)
    fq_liver <- fixed(0.194); label("Liver blood flow; fraction of QC (fraction)") # Table 2 QLC = 0.194 (Monkeys)
    fq_slow_total <- fixed(0.24); label("Slowly perfused + fat + heart blood flow; fraction of QC (fraction)") # Table 2 QSC = 0.24-QFC-QHC; Text S2
    fq_rich_total <- fixed(0.76); label("Richly perfused + liver + gonad + brain blood flow; fraction of QC (fraction)") # Table 2 QRC = 0.76-QLC-QGC-QBC; Text S2

    # ---- Tissue volumes (Table 2, Monkeys; Text S2) ----
    fvol_plasma <- fixed(0.0627); label("Plasma volume; fraction of BW (fraction)") # Table 2 VPC = 0.0627 (Monkeys)
    fvol_fat <- fixed(0.179); label("Fat volume, male; fraction of BW (fraction)") # Table 2 VFC = 0.179/0.199 (Monkeys, male/female)
    fvol_fat_f <- fixed(0.199); label("Fat volume, female; fraction of BW (fraction)") # Table 2 VFC = 0.179/0.199 (Monkeys, male/female)
    fvol_brain <- fixed(0.018); label("Brain volume; fraction of BW (fraction)") # Table 2 VBC = 0.018 (Monkeys)
    fvol_gonad <- fixed(0.0007); label("Gonad volume, male; fraction of BW (fraction)") # Table 2 VGC = 0.0007/0.0027 (footnote b: adult human)
    fvol_gonad_f <- fixed(0.0027); label("Gonad volume, female; fraction of BW (fraction)") # Table 2 VGC = 0.0007/0.0027 (footnote b: adult human)
    fvol_heart <- fixed(0.0037); label("Heart volume; fraction of BW (fraction)") # Table 2 VHC = 0.0037 (Monkeys)
    fvol_liver <- fixed(0.03); label("Liver volume; fraction of BW (fraction)") # Table 2 VLC = 0.03 (Monkeys)
    fvol_slow_total <- fixed(0.60); label("Slowly perfused + fat + heart volume; fraction of BW (fraction)") # Table 2 VSC = 0.60-VFC-VHC; Text S2
    fvol_rich_total <- fixed(0.33); label("Richly perfused + liver + plasma + gonad + brain volume; fraction of BW (fraction)") # Table 2 VRC = 0.33-VLC-VPC-VGC-VBC; Text S2
    fvol_body <- fixed(0.693); label("Ritalinic acid volume of distribution; monkey body water (L/kg)") # Table 3 VbodyC = 0.693 L/kg (Monkeys)

    # ---- Partition coefficients (Table 1; Text S2) ----
    kp_fat <- fixed(1.79); label("Fat:plasma partition coefficient (unitless)") # Table 1 Pfat = 1.79; Text S2 PFat = 1.79
    kp_brain <- fixed(6.07); label("Brain:plasma partition coefficient (unitless)") # Table 1 Pbrain = 6.07; Text S2 Pbrain = 6.07
    kp_rapidly_perfused <- fixed(5.66); label("Richly perfused:plasma partition coefficient (unitless)") # Table 1 Prich = 5.66; Text S2 PRich = 5.66
    kp_slowly_perfused <- fixed(2.47); label("Slowly perfused:plasma partition coefficient (unitless)") # Table 1 Pslow = 2.47; Text S2 PSlow = 2.47
    kp_gonads <- fixed(3.12); label("Gonads:plasma partition coefficient (unitless)") # Table 1 Pgonads = 3.12; Text S2 PGonad = 3.12
    kp_heart <- fixed(2.19); label("Heart:plasma partition coefficient (unitless)") # Table 1 Pheart = 2.19; Text S2 Pheart = 2.19
    kp_liver <- fixed(5.66); label("Liver:plasma partition coefficient (unitless)") # Table 1 Pliver = 5.66; Text S2 PLiver = 5.66

    # ---- Molecular weights for MPH -> RA conversion (Text S2) ----
    mw <- fixed(233.3062); label("Methylphenidate free-base molecular weight (g/mol)") # Text S2 '220/233.3062'
    mw_ra <- fixed(220); label("Ritalinic acid molecular weight used in mass conversion (g/mol)") # Text S2 '220/233.3062'

    # ---- Oral uptake, gut metabolism, hepatic metabolism, RA clearance (Table 3, Adult Monkeys) ----
    ge_dc <- fixed(2.34); label("Gastric emptying rate constant, d-MPH (1/h/kg^-0.25)") # Table 3 GEdC = 2.34 (Adult Monkeys Oral)
    ge_lc <- fixed(2.34); label("Gastric emptying rate constant, l-MPH (1/h/kg^-0.25)") # Table 3 GElC = 2.34 (Adult Monkeys Oral)
    k3_dc <- fixed(1.293); label("Oral uptake from small intestine to liver, d-MPH (1/h/kg^-0.25)") # Table 3 K3dC = 1.293 (Adult Monkeys Oral)
    k3_lc <- fixed(1.293); label("Oral uptake from small intestine to liver, l-MPH (1/h/kg^-0.25)") # Table 3 K3lC = 1.293 (Adult Monkeys Oral)
    kdeg_gut_dexmethylphenidate <- fixed(1.05); label("Gut metabolism rate constant, d-MPH (1/h/kg^0.75)") # Table 3 K5dC = 1.05 (Adult Monkeys Oral; 25x adult human)
    kdeg_gut_levomethylphenidate <- fixed(35.65); label("Gut metabolism rate constant, l-MPH (1/h/kg^0.75)") # Table 3 K5lC = 35.65 (Adult Monkeys Oral; 25x adult human; Figure 7 caption)
    f_hydrolysis_gut <- fixed(0.8); label("Fraction of gut metabolism undergoing hydrolysis to RA (fraction)") # Table 3 F = 0.8 (Adult Monkeys Oral)
    km_liver_d <- fixed(27600); label("Hepatic hydrolysis Km, d-MPH (ug/L)") # Table 3 Kmliverd = 27,600
    km_liver_l <- fixed(10172); label("Hepatic hydrolysis Km, l-MPH (ug/L)") # Table 3 Kmliverl = 10,172
    vmax_liver_dc <- fixed(38000); label("Hepatic hydrolysis Vmax, d-MPH (ug/h/kg^0.75)") # Table 3 VmaxliverdC = 38,000 (Adult Monkeys)
    vmax_liver_lc <- fixed(90000); label("Hepatic hydrolysis Vmax, l-MPH (ug/h/kg^0.75)") # Table 3 VmaxliverlC = 90,000 (Adult Monkeys)
    kmet_dc <- fixed(0.7); label("Hepatic oxidation clearance, d-MPH (L/h/kg^0.75)") # Table 3 KmetdC = 0.7 (Adult Monkeys)
    kmet_lc <- fixed(0.7); label("Hepatic oxidation clearance, l-MPH (L/h/kg^0.75)") # Table 3 KmetlC = 0.7 (Adult Monkeys)
    cl_renal_ra_dc <- fixed(0.305); label("Urinary excretion clearance, d-RA (L/h/kg^0.75)") # Table 3 Ku_RAdC = 0.305 (Adult Monkeys)
    cl_renal_ra_lc <- fixed(0.168); label("Urinary excretion clearance, l-RA (L/h/kg^0.75)") # Table 3 Ku_RAlC = 0.168 (Adult Monkeys)

    # ---- Residual error (not reported; deterministic PBPK model) ----
    propSd_d <- fixed(0); label("Proportional residual error, d-MPH plasma; not reported (fraction)") # not reported
    propSd_l <- fixed(0); label("Proportional residual error, l-MPH plasma; not reported (fraction)") # not reported
    propSd_rac <- fixed(0); label("Proportional residual error, total MPH plasma; not reported (fraction)") # not reported
  })

  model({
    # ---- Allometric and sex scaling (Text S2 DERIVATIVE block; Table 2) ----
    bw075 <- WT^0.75
    bw025 <- WT^0.25

    qc <- qcc * bw075
    qfat <- fq_fat * qc
    qbrain <- fq_brain * qc
    qgonad <- (fq_gonad * (1 - SEXF) + fq_gonad_f * SEXF) * qc
    qliver <- fq_liver * qc
    qheart <- fq_heart * qc
    qslow <- fq_slow_total * qc - qfat - qheart
    qrich <- fq_rich_total * qc - qliver - qgonad - qbrain

    vliver <- fvol_liver * WT
    vfat <- (fvol_fat * (1 - SEXF) + fvol_fat_f * SEXF) * WT
    vgonad <- (fvol_gonad * (1 - SEXF) + fvol_gonad_f * SEXF) * WT
    vplasma <- fvol_plasma * WT
    vbrain <- fvol_brain * WT
    vheart <- fvol_heart * WT
    vslow <- fvol_slow_total * WT - vfat - vheart
    vrich <- fvol_rich_total * WT - vliver - vplasma - vgonad - vbrain
    vbody <- fvol_body * WT

    # ---- Scaled kinetic parameters (Text S2 DERIVATIVE block) ----
    ge_d <- ge_dc / bw025
    ge_l <- ge_lc / bw025
    k3_d <- k3_dc / bw025
    k3_l <- k3_lc / bw025
    k5_d <- kdeg_gut_dexmethylphenidate * bw075
    k5_l <- kdeg_gut_levomethylphenidate * bw075
    vmax_liver_d <- vmax_liver_dc * bw075
    vmax_liver_l <- vmax_liver_lc * bw075
    ku_ra_d <- cl_renal_ra_dc * bw075
    ku_ra_l <- cl_renal_ra_lc * bw075
    kmet_d <- kmet_dc * bw075
    kmet_l <- kmet_lc * bw075

    # ---- Arterial plasma and tissue venous concentrations (ug/L = ng/mL) ----
    ca_d <- central_d / vplasma
    cv_liver_d <- liver_d / (vliver * kp_liver)
    cv_fat_d <- adipose_d / (vfat * kp_fat)
    cv_gonad_d <- gonads_d / (vgonad * kp_gonads)
    cv_brain_d <- brain_d / (vbrain * kp_brain)
    cv_rich_d <- a_rapidly_perfused_d / (vrich * kp_rapidly_perfused)
    cv_slow_d <- a_slowly_perfused_d / (vslow * kp_slowly_perfused)
    cv_heart_d <- heart_d / (vheart * kp_heart)
    cv_d <- (cv_liver_d * qliver + cv_fat_d * qfat + cv_rich_d * qrich +
      cv_slow_d * qslow + cv_gonad_d * qgonad + cv_brain_d * qbrain +
      cv_heart_d * qheart) / qc

    ca_l <- central_l / vplasma
    cv_liver_l <- liver_l / (vliver * kp_liver)
    cv_fat_l <- adipose_l / (vfat * kp_fat)
    cv_gonad_l <- gonads_l / (vgonad * kp_gonads)
    cv_brain_l <- brain_l / (vbrain * kp_brain)
    cv_rich_l <- a_rapidly_perfused_l / (vrich * kp_rapidly_perfused)
    cv_slow_l <- a_slowly_perfused_l / (vslow * kp_slowly_perfused)
    cv_heart_l <- heart_l / (vheart * kp_heart)
    cv_l <- (cv_liver_l * qliver + cv_fat_l * qfat + cv_rich_l * qrich +
      cv_slow_l * qslow + cv_gonad_l * qgonad + cv_brain_l * qbrain +
      cv_heart_l * qheart) / qc

    # ---- d-MPH ODEs (Text S2) ----
    rge_d <- ge_d * stomach_d
    r3_d <- k3_d * gut_lumen_d
    rx_d <- k5_d * gut_lumen_d
    rmet_ox_d <- kmet_d * cv_liver_d
    rmet_hyd_d <- vmax_liver_d * cv_liver_d / (km_liver_d * (1 + cv_liver_l / km_liver_l) + cv_liver_d)

    d/dt(stomach_d) <- -rge_d
    d/dt(gut_lumen_d) <- rge_d - r3_d - rx_d
    d/dt(central_d) <- qc * (cv_d - ca_d)
    d/dt(adipose_d) <- qfat * (ca_d - cv_fat_d)
    d/dt(gonads_d) <- qgonad * (ca_d - cv_gonad_d)
    d/dt(liver_d) <- qliver * (ca_d - cv_liver_d) + r3_d - rmet_hyd_d - rmet_ox_d
    d/dt(brain_d) <- qbrain * (ca_d - cv_brain_d)
    d/dt(a_rapidly_perfused_d) <- qrich * (ca_d - cv_rich_d)
    d/dt(a_slowly_perfused_d) <- qslow * (ca_d - cv_slow_d)
    d/dt(heart_d) <- qheart * (ca_d - cv_heart_d)

    # ---- d-RA ODEs (Text S2) ----
    c_ra_d <- central_ra_d / vbody
    rur_ra_d <- ku_ra_d * c_ra_d
    d/dt(central_ra_d) <- (rmet_hyd_d + rx_d * f_hydrolysis_gut) * (mw_ra / mw) - rur_ra_d
    d/dt(urine_ra_d) <- rur_ra_d

    # ---- l-MPH ODEs (Text S2) ----
    rge_l <- ge_l * stomach_l
    r3_l <- k3_l * gut_lumen_l
    rx_l <- k5_l * gut_lumen_l
    rmet_ox_l <- kmet_l * cv_liver_l
    rmet_hyd_l <- vmax_liver_l * cv_liver_l / (km_liver_l * (1 + cv_liver_d / km_liver_d) + cv_liver_l)

    d/dt(stomach_l) <- -rge_l
    d/dt(gut_lumen_l) <- rge_l - r3_l - rx_l
    d/dt(central_l) <- qc * (cv_l - ca_l)
    d/dt(adipose_l) <- qfat * (ca_l - cv_fat_l)
    d/dt(gonads_l) <- qgonad * (ca_l - cv_gonad_l)
    d/dt(liver_l) <- qliver * (ca_l - cv_liver_l) + r3_l - rmet_hyd_l - rmet_ox_l
    d/dt(brain_l) <- qbrain * (ca_l - cv_brain_l)
    d/dt(a_rapidly_perfused_l) <- qrich * (ca_l - cv_rich_l)
    d/dt(a_slowly_perfused_l) <- qslow * (ca_l - cv_slow_l)
    d/dt(heart_l) <- qheart * (ca_l - cv_heart_l)

    # ---- l-RA ODEs (Text S2) ----
    c_ra_l <- central_ra_l / vbody
    rur_ra_l <- ku_ra_l * c_ra_l
    d/dt(central_ra_l) <- (rmet_hyd_l + rx_l * f_hydrolysis_gut) * (mw_ra / mw) - rur_ra_l
    d/dt(urine_ra_l) <- rur_ra_l

    # ---- Outputs: mixed venous MPH plasma and systemic RA concentrations (ng/mL) ----
    Cc_d <- cv_d
    Cc_l <- cv_l
    Cc_rac <- Cc_d + Cc_l
    C_ra_d <- c_ra_d
    C_ra_l <- c_ra_l
    C_ra_rac <- C_ra_d + C_ra_l

    Cc_d ~ prop(propSd_d)
    Cc_l ~ prop(propSd_l)
    Cc_rac ~ prop(propSd_rac)
  })
}
