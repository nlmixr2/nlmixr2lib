Neira_2021_i131iopofosine <- function() {
  description <- paste(
    "Deterministic 17-compartment biokinetic (compartmental",
    "pharmacokinetic) model of the radioiodinated phospholipid ether",
    "analogue 131I-CLR1404 (iopofosine I-131, CLR 131) in an adult",
    "triple-negative breast cancer patient, built for molecular",
    "radiotherapy dosimetry. Every state is the activity in that",
    "compartment as a percentage of the injected activity. Blood",
    "(central) exchanges first-order with a fast compartment of the",
    "heart wall, kidneys, lungs, liver, bone marrow, remaining tissues",
    "and tumor; each of those fast compartments feeds a slow (deep)",
    "compartment that is a pure sink except in the tumor, where it",
    "returns to the fast compartment. The spleen is a single sink",
    "compartment fed from blood, and excretion runs from the kidney",
    "fast compartment into a cumulative urinary-bladder compartment.",
    "Every compartment loses activity by 131I physical decay, so the",
    "outputs are NOT decay-corrected. A measured organ activity is the",
    "sum of its tissue compartments plus a fitted fraction of the blood",
    "activity (the organ's blood content). The 24 rate constants and",
    "6 blood fractions were fitted by weighted least squares to",
    "PET/SPECT organ and tumor time-activity curves of one patient plus",
    "cohort-mean blood and urine activity from a phase 1 study; no",
    "between-subject variability was estimated.",
    sep = " "
  )
  reference <- paste(
    "Neira S, Gago-Arias A, Gonzalez-Crespo I, Guiu-Souto J,",
    "Pardo-Montero J. Development of a Compartmental Pharmacokinetic",
    "Model for Molecular Radiotherapy with 131I-CLR1404.",
    "Pharmaceutics. 2021;13(9):1497. doi:10.3390/pharmaceutics13091497",
    "(PMC8465706).",
    sep = " "
  )
  vignette <- "Neira_2021_i131iopofosine"

  # Activities are percentages of the injected activity (%IA), so a single
  # intravenous bolus is dosed as amt = 100 into central (blood). Each organ
  # output is an activity (amount), not a concentration: the paper converted
  # the published activity concentrations into whole-organ activities with
  # ICRP reference female organ masses (Table 1) before fitting.
  units <- list(
    time = "h",
    dosing = "% of injected activity (bolus of 100 into central)",
    concentration = "% of injected activity (whole-organ / whole-compartment activity, not decay-corrected)"
  )

  covariateData <- list()

  # Every state is a whole-compartment 131I activity in % of injected activity.
  compartmentData <- list(
    central = list(
      analyte = "131I-CLR1404",
      units = "% of injected activity",
      specimen = "whole blood",
      verified = TRUE
    ),
    heart = list(analyte = "131I-CLR1404", units = "% of injected activity", specimen = "tissue", verified = TRUE),
    heart_deep = list(analyte = "131I-CLR1404", units = "% of injected activity", specimen = "tissue", verified = TRUE),
    lung = list(analyte = "131I-CLR1404", units = "% of injected activity", specimen = "tissue", verified = TRUE),
    lung_deep = list(analyte = "131I-CLR1404", units = "% of injected activity", specimen = "tissue", verified = TRUE),
    liver = list(analyte = "131I-CLR1404", units = "% of injected activity", specimen = "tissue", verified = TRUE),
    liver_deep = list(analyte = "131I-CLR1404", units = "% of injected activity", specimen = "tissue", verified = TRUE),
    bonemarrow = list(analyte = "131I-CLR1404", units = "% of injected activity", specimen = "tissue", verified = TRUE),
    bonemarrow_deep = list(
      analyte = "131I-CLR1404",
      units = "% of injected activity",
      specimen = "tissue",
      verified = TRUE
    ),
    other = list(analyte = "131I-CLR1404", units = "% of injected activity", specimen = "tissue", verified = TRUE),
    other_deep = list(analyte = "131I-CLR1404", units = "% of injected activity", specimen = "tissue", verified = TRUE),
    spleen = list(analyte = "131I-CLR1404", units = "% of injected activity", specimen = "tissue", verified = TRUE),
    tumor = list(analyte = "131I-CLR1404", units = "% of injected activity", specimen = "tumor", verified = TRUE),
    tumor_deep = list(analyte = "131I-CLR1404", units = "% of injected activity", specimen = "tumor", verified = TRUE),
    kidney = list(analyte = "131I-CLR1404", units = "% of injected activity", specimen = "tissue", verified = TRUE),
    kidney_deep = list(
      analyte = "131I-CLR1404",
      units = "% of injected activity",
      specimen = "tissue",
      verified = TRUE
    ),
    urine = list(analyte = "131I-CLR1404", units = "% of injected activity", specimen = "urine", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 1,
    n_studies = 2,
    sex_female_pct = 100,
    disease_state = paste(
      "Triple-negative breast cancer (the single patient whose PET/SPECT",
      "organ and tumor time-activity curves were fitted, Besemer 2019); the",
      "blood and urine activity curves are cohort means from a phase 1",
      "study in relapsed or refractory advanced solid tumors (Grudzinski",
      "2017)."
    ),
    dose_range = paste(
      "Single intravenous injection; the model is expressed per 100% of",
      "the injected activity. The organ data were acquired after a",
      "pre-treatment 124I-CLR1404 PET injection (to 120 h) and a",
      "therapeutic 131I-CLR1404 SPECT injection (120-505 h)."
    ),
    regions = "United States (both source studies).",
    notes = paste(
      "Data digitised by Neira 2021 from Besemer 2019 (Cancer Biother",
      "Radiopharm 34:13-23; liver, lungs, bone marrow, heart wall, spleen,",
      "kidneys and tumor activity concentrations) and Grudzinski 2017",
      "(PLoS ONE; blood and urine). Organ activity concentrations were",
      "converted into whole-organ activities with ICRP 89 / ICRP 133",
      "reference adult female organ masses (Table 1) because the patient's",
      "own organ masses were not published; the tumor mass (38 g) was the",
      "one reported by Besemer 2019. The tumor SPECT points were rescaled",
      "to meet the last PET point at 120 h. No demographic data (age,",
      "weight) are given for either source cohort. The paper also refits",
      "the same structure to 124I-CLR1404 xenograft-mouse data (Baiu 2018)",
      "but does not tabulate those parameters."
    )
  )

  ini({
    # ------------------------------------------------------------------
    # Physical decay of iodine-131. The paper's Eq. 5 subtracts lambda*y_i
    # from every compartment but never prints lambda's value; the
    # maintainers used the 131I half-life 8.0252 d (ICRP Publication 107
    # nuclear decay data), lambda = ln(2) / (8.0252 * 24 h).
    # ------------------------------------------------------------------
    kdecay_physical <- fixed(log(2) / (8.0252 * 24)); label("Physical decay rate constant of iodine-131 (1/h)") # Eq. 5 and Eqs. SM1-SM9 term lambda; value not printed in the paper, 131I half-life 8.0252 d from ICRP 107

    # ------------------------------------------------------------------
    # Rate constants (1/h), Table 3 'Best-fitting parameter values'.
    # The paper fitted them on the natural scale; they are carried on the
    # log scale here and back-transformed in model().
    # ------------------------------------------------------------------
    # Heart wall
    lk_central_heart <- log(2.3e-1); label("Blood to heart-wall fast compartment rate constant (1/h)") # Table 3 'Blood to heart fast' (2.3 +/- 0.6)x10^-1
    lk_heart_central <- log(6.8); label("Heart-wall fast compartment to blood rate constant (1/h)") # Table 3 'Heart fast to blood' (6.8 +/- 1.7)
    lk_heart_heart_deep <- log(9.3e-4); label("Heart-wall fast to slow compartment rate constant (1/h)") # Table 3 'Heart fast to slow' (9.3 +/- 2.7)x10^-4

    # Kidneys
    lk_central_kidney <- log(1.2e-2); label("Blood to kidney fast compartment rate constant (1/h)") # Table 3 'Blood to kidney fast' (1.2 +/- 0.7)x10^-2
    lk_kidney_central <- log(4.1e-1); label("Kidney fast compartment to blood rate constant (1/h)") # Table 3 'Kidney fast to blood' (4.1 +/- 1.8)x10^-1
    lk_kidney_kidney_deep <- log(2.1e-3); label("Kidney fast to slow compartment rate constant (1/h)") # Table 3 'Kidney fast to slow' (2.1 +/- 0.7)x10^-3
    lk_kidney_urine <- log(1.9e-2); label("Kidney fast compartment to urinary bladder rate constant (1/h)") # Table 3 'Kidney fast to urine' (1.9 +/- 0.4)x10^-2

    # Tumor (the only organ whose slow compartment returns activity)
    lk_central_tumor <- log(1.7e-2); label("Blood to tumor fast compartment rate constant (1/h)") # Table 3 'Blood to tumor fast' (1.7 +/- 0.6)x10^-2
    lk_tumor_central <- log(2.0e1); label("Tumor fast compartment to blood rate constant (1/h)") # Table 3 'Tumor fast to blood' (2.0 +/- 0.8)x10^1
    lk_tumor_tumor_deep <- log(1.0e-1); label("Tumor fast to slow compartment rate constant (1/h)") # Table 3 'Tumor fast to slow' (1.0 +/- 0.2)x10^-1
    lk_tumor_deep_tumor <- log(2.6e-2); label("Tumor slow to fast compartment rate constant (1/h)") # Table 3 'Tumor slow to fast' (2.6 +/- 0.5)x10^-2

    # Lungs
    lk_central_lung <- log(3.4e-3); label("Blood to lung fast compartment rate constant (1/h)") # Table 3 'Blood to lung fast' (3.4 +/- 2.0)x10^-3
    lk_lung_central <- log(5.0e-2); label("Lung fast compartment to blood rate constant (1/h)") # Table 3 'Lung fast to blood' (5.0 +/- 3.1)x10^-2
    lk_lung_lung_deep <- log(3.6e-3); label("Lung fast to slow compartment rate constant (1/h)") # Table 3 'Lung fast to slow' (3.6 +/- 1.0)x10^-3

    # Liver
    lk_central_liver <- log(6.1e-2); label("Blood to liver fast compartment rate constant (1/h)") # Table 3 'Blood to liver fast' (6.1 +/- 3.1)x10^-2
    lk_liver_central <- log(9.2e-1); label("Liver fast compartment to blood rate constant (1/h)") # Table 3 'Liver fast to blood' (9.2 +/- 3.7)x10^-1
    lk_liver_liver_deep <- log(2.5e-3); label("Liver fast to slow compartment rate constant (1/h)") # Table 3 'Liver fast to slow' (2.5 +/- 1.0)x10^-3

    # Bone marrow
    lk_central_bonemarrow <- log(1.0e-3); label("Blood to bone-marrow fast compartment rate constant (1/h)") # Table 3 'Blood to BM fast' (1.0 +/- 0.3)x10^-3
    lk_bonemarrow_central <- log(2.9e-2); label("Bone-marrow fast compartment to blood rate constant (1/h)") # Table 3 'BM fast to blood' (2.9 +/- 1.3)x10^-2
    lk_bonemarrow_bonemarrow_deep <- log(2.0e-3); label("Bone-marrow fast to slow compartment rate constant (1/h)") # Table 3 'BM fast to slow' (2.0 +/- 0.9)x10^-3

    # Remaining tissues (every tissue not resolved individually)
    lk_central_other <- log(3.6e-2); label("Blood to remaining-tissues fast compartment rate constant (1/h)") # Table 3 'Blood to RT fast' (3.6 +/- 0.4)x10^-2
    lk_other_central <- log(2.8e-2); label("Remaining-tissues fast compartment to blood rate constant (1/h)") # Table 3 'RT fast to blood' (2.8 +/- 0.4)x10^-2
    lk_other_other_deep <- log(1.1e-3); label("Remaining-tissues fast to slow compartment rate constant (1/h)") # Table 3 'RT fast to RT slow' (1.1 +/- 0.2)x10^-3

    # Spleen (single sink compartment; spleen-to-blood removed by the Sobol analysis)
    lk_central_spleen <- log(1.6e-5); label("Blood to spleen rate constant (1/h)") # Table 3 'Blood to spleen' (1.6 +/- 0.3)x10^-5

    # ------------------------------------------------------------------
    # Organ blood fractions (Eq. 2): the fraction of the whole-body blood
    # activity held inside each organ's region of interest. Table 3
    # 'Blood Fraction [%]', converted from percent. Tumor and urinary
    # bladder blood fractions were set to zero (Methods 2.3) and are
    # therefore not parameters.
    # ------------------------------------------------------------------
    fblood_heart <- 0.008; label("Fraction of the blood activity counted in the heart wall (fraction)") # Table 3 'Heart wall' 0.8 +/- 0.1 %
    fblood_kidney <- 0.027; label("Fraction of the blood activity counted in the kidneys (fraction)") # Table 3 'Kidneys' 2.7 +/- 0.5 %
    fblood_lung <- 0.077; label("Fraction of the blood activity counted in the lungs (fraction)") # Table 3 'Lungs' 7.7 +/- 0.4 %
    fblood_liver <- 0.082; label("Fraction of the blood activity counted in the liver (fraction)") # Table 3 'Liver' 8.2 +/- 1.5 %
    fblood_bonemarrow <- 0.039; label("Fraction of the blood activity counted in the bone marrow (fraction)") # Table 3 'Bone marrow' 3.9 +/- 0.2 %
    fblood_spleen <- 0.013; label("Fraction of the blood activity counted in the spleen (fraction)") # Table 3 'Spleen' 1.3 +/- 0.1 %

    # ------------------------------------------------------------------
    # Measurement error. The fit minimised a weighted residual sum of
    # squares (Eq. 1) with an assumed 5% relative uncertainty on every
    # organ and PET tumor point (Methods 2.1), i.e. a fixed proportional
    # error. The SPECT tumor points (after 120 h) were weighted at 10%;
    # blood and urine were weighted by the cohort SDs of each time point,
    # which is not a model parameter, so those outputs carry no error model.
    # ------------------------------------------------------------------
    propSd_Aheart <- fixed(0.05); label("Proportional measurement error, heart-wall activity (fraction)") # Methods 2.1 '5% relative uncertainties were considered for each experimental point'
    propSd_Akidney <- fixed(0.05); label("Proportional measurement error, kidney activity (fraction)") # Methods 2.1, 5% relative uncertainty
    propSd_Alung <- fixed(0.05); label("Proportional measurement error, lung activity (fraction)") # Methods 2.1, 5% relative uncertainty
    propSd_Aliver <- fixed(0.05); label("Proportional measurement error, liver activity (fraction)") # Methods 2.1, 5% relative uncertainty
    propSd_Abonemarrow <- fixed(0.05); label("Proportional measurement error, bone-marrow activity (fraction)") # Methods 2.1, 5% relative uncertainty
    propSd_Aspleen <- fixed(0.05); label("Proportional measurement error, spleen activity (fraction)") # Methods 2.1, 5% relative uncertainty
    propSd_Atumor <- fixed(0.05); label("Proportional measurement error, tumor activity, PET points (fraction)") # Methods 2.1 and Figure 5 caption: 5% for PET tumor points, 10% for the three SPECT points
  })

  model({
    k_central_heart <- exp(lk_central_heart)
    k_heart_central <- exp(lk_heart_central)
    k_heart_heart_deep <- exp(lk_heart_heart_deep)

    k_central_kidney <- exp(lk_central_kidney)
    k_kidney_central <- exp(lk_kidney_central)
    k_kidney_kidney_deep <- exp(lk_kidney_kidney_deep)
    k_kidney_urine <- exp(lk_kidney_urine)

    k_central_tumor <- exp(lk_central_tumor)
    k_tumor_central <- exp(lk_tumor_central)
    k_tumor_tumor_deep <- exp(lk_tumor_tumor_deep)
    k_tumor_deep_tumor <- exp(lk_tumor_deep_tumor)

    k_central_lung <- exp(lk_central_lung)
    k_lung_central <- exp(lk_lung_central)
    k_lung_lung_deep <- exp(lk_lung_lung_deep)

    k_central_liver <- exp(lk_central_liver)
    k_liver_central <- exp(lk_liver_central)
    k_liver_liver_deep <- exp(lk_liver_liver_deep)

    k_central_bonemarrow <- exp(lk_central_bonemarrow)
    k_bonemarrow_central <- exp(lk_bonemarrow_central)
    k_bonemarrow_bonemarrow_deep <- exp(lk_bonemarrow_bonemarrow_deep)

    k_central_other <- exp(lk_central_other)
    k_other_central <- exp(lk_other_central)
    k_other_other_deep <- exp(lk_other_other_deep)

    k_central_spleen <- exp(lk_central_spleen)

    # Blood (Eq. SM1)
    d/dt(central) <- k_other_central * other + k_lung_central * lung +
      k_heart_central * heart + k_kidney_central * kidney +
      k_bonemarrow_central * bonemarrow + k_liver_central * liver +
      k_tumor_central * tumor -
      (kdecay_physical + k_central_other + k_central_lung + k_central_heart +
        k_central_kidney + k_central_spleen + k_central_bonemarrow +
        k_central_liver + k_central_tumor) * central

    # Heart wall, lungs, liver, bone marrow, remaining tissues: fast
    # compartment exchanging with blood, slow compartment a sink (Eqs. SM2-SM3)
    d/dt(heart) <- k_central_heart * central -
      (kdecay_physical + k_heart_heart_deep + k_heart_central) * heart
    d/dt(heart_deep) <- k_heart_heart_deep * heart - kdecay_physical * heart_deep
    d/dt(lung) <- k_central_lung * central -
      (kdecay_physical + k_lung_lung_deep + k_lung_central) * lung
    d/dt(lung_deep) <- k_lung_lung_deep * lung - kdecay_physical * lung_deep
    d/dt(liver) <- k_central_liver * central -
      (kdecay_physical + k_liver_liver_deep + k_liver_central) * liver
    d/dt(liver_deep) <- k_liver_liver_deep * liver - kdecay_physical * liver_deep
    d/dt(bonemarrow) <- k_central_bonemarrow * central -
      (kdecay_physical + k_bonemarrow_bonemarrow_deep + k_bonemarrow_central) * bonemarrow
    d/dt(bonemarrow_deep) <- k_bonemarrow_bonemarrow_deep * bonemarrow -
      kdecay_physical * bonemarrow_deep
    d/dt(other) <- k_central_other * central -
      (kdecay_physical + k_other_other_deep + k_other_central) * other
    d/dt(other_deep) <- k_other_other_deep * other - kdecay_physical * other_deep

    # Spleen: single sink compartment (Eq. SM4)
    d/dt(spleen) <- k_central_spleen * central - kdecay_physical * spleen

    # Tumor: the slow compartment returns to the fast one (Eqs. SM5-SM6)
    d/dt(tumor) <- k_central_tumor * central + k_tumor_deep_tumor * tumor_deep -
      (kdecay_physical + k_tumor_tumor_deep + k_tumor_central) * tumor
    d/dt(tumor_deep) <- k_tumor_tumor_deep * tumor -
      (kdecay_physical + k_tumor_deep_tumor) * tumor_deep

    # Kidneys and cumulative urinary-bladder contents (Eqs. SM7-SM9); the
    # bladder never voids, so it holds the decayed cumulative excreted activity
    d/dt(kidney) <- k_central_kidney * central -
      (kdecay_physical + k_kidney_kidney_deep + k_kidney_central + k_kidney_urine) * kidney
    d/dt(kidney_deep) <- k_kidney_kidney_deep * kidney - kdecay_physical * kidney_deep
    d/dt(urine) <- k_kidney_urine * kidney - kdecay_physical * urine

    # Measured organ activities (Eq. 2): tissue compartments plus the organ's
    # share of the blood activity; tumor and bladder blood fractions are zero
    Ablood <- central
    Aheart <- heart + heart_deep + fblood_heart * central
    Akidney <- kidney + kidney_deep + fblood_kidney * central
    Alung <- lung + lung_deep + fblood_lung * central
    Aliver <- liver + liver_deep + fblood_liver * central
    Abonemarrow <- bonemarrow + bonemarrow_deep + fblood_bonemarrow * central
    Aspleen <- spleen + fblood_spleen * central
    Atumor <- tumor + tumor_deep
    Aurine <- urine

    Aheart ~ prop(propSd_Aheart)
    Akidney ~ prop(propSd_Akidney)
    Alung ~ prop(propSd_Alung)
    Aliver ~ prop(propSd_Aliver)
    Abonemarrow ~ prop(propSd_Abonemarrow)
    Aspleen ~ prop(propSd_Aspleen)
    Atumor ~ prop(propSd_Atumor)
  })
}
