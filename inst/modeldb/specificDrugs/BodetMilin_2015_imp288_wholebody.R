BodetMilin_2015_imp288_wholebody <- function() {
  description <- paste(
    "Two-compartment population model for the whole-body activity of the radiolabelled HSG",
    "hapten peptide IMP288 quantified by SPECT/CT after TF2 pretargeting in CEA-expressing",
    "metastatic lung cancer (Bodet-Milin 2015). Whole-body activity is the sum of a central and",
    "a peripheral compartment; the central elimination rate constant is a power function of the",
    "molar ratio of injected IMP288 to the TF2 still circulating at the time of IMP288 injection.",
    "Fitted to whole-body image counts (111In decay-corrected to the 177Lu scale), distinct from",
    "the serum-activity model. Activity in MBq (or percent of injected activity when 100 is",
    "dosed). Typical-value model: the between-subject and residual variances were not reported.",
    sep = " "
  )
  reference <- paste(
    "Bodet-Milin C, Ferrer L, Rauscher A, Masson D, Rbah-Vidal L, Faivre-Chauvet A, Cerato E,",
    "Rousseau C, Hureaux J, Couturier O, Salaun PY, Goldenberg DM, Sharkey RM, Kraeber-Bodere F,",
    "Barbet J. Pharmacokinetics and Dosimetry Studies for Optimization of Pretargeted",
    "Radioimmunotherapy in CEA-Expressing Advanced Lung Cancer Patients. Front Med (Lausanne).",
    "2015;2:84. doi:10.3389/fmed.2015.00084",
    sep = " "
  )
  vignette <- "BodetMilin_2015_pretargeted_radioimmunotherapy"
  units <- list(time = "h", dosing = "MBq", concentration = "MBq")

  covariateData <- list(
    PRETARGET_MOLAR_RATIO = list(
      description = paste(
        "Molar ratio of injected IMP288 to the TF2 present in the circulation at the time of",
        "IMP288 injection",
        sep = " "
      ),
      units = "(ratio)",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "MR = injected IMP288 (nmol) / (TF2 serum concentration extrapolated to the IMP288",
        "injection time (nmol/L) * TF2 central volume (L)), both from the patient's TF2 PK fit",
        "(Bodet-Milin 2015 Methods 'Pharmacokinetics'). Constant within a session. Observed",
        "2.3-125.5 (Table 6). Use BodetMilin_2015_tf2 to compute it for a new regimen.",
        sep = " "
      ),
      source_name = "MR"
    )
  )

  compartmentData <- list(
    central = list(analyte = "IMP288 (radiolabelled)", units = "MBq", specimen = "not applicable", verified = TRUE),
    peripheral1 = list(analyte = "IMP288 (radiolabelled)", units = "MBq", specimen = "not applicable", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 8,
    n_studies = 1,
    age_range = "53-80 years (9 treated patients)",
    age_median = "65 years (9 treated patients)",
    sex_female_pct = 22.2,
    disease_state = paste(
      "CEA-expressing metastatic lung cancer (6 small-cell, 3 non-small-cell of 9 treated),",
      "after at least one (NSCLC) or two (SCLC) prior lines of therapy",
      sep = " "
    ),
    dose_range = paste(
      "IMP288 by 30-min i.v. infusion 24 or 48 h after TF2: 185 MBq 111In (4.4 nmol/m^2;",
      "imaging session S1) and 1.1 GBq/m^2 177Lu (24 nmol/m^2; therapy session S2)",
      sep = " "
    ),
    regions = "France (six centres; NCT01221675, EudraCT 200800603096)",
    notes = paste(
      "Bodet-Milin 2015 Table 3 (demographics of the 9 treated patients). Three to five SPECT/CT",
      "acquisitions from 1 h to 7 days after each IMP288 injection; 16 whole-body kinetics",
      "(8 patients x 2 sessions). 111In counts were decay-corrected for comparison with the",
      "177Lu data. This model is the input function for the paper's organ-distribution analysis",
      "(Table 7), whose compartment structure is not packaged (see the vignette).",
      sep = " "
    )
  )

  ini({
    # Bodet-Milin 2015 Table 6, 'Population values / Estimation' row; the 'SD' row beneath it
    # is the estimation uncertainty (Table 5 footnote a wording), not a between-subject SD.
    # Table 6 labels k2,1 = 0.0163 and k1,2 = 0.0096. Only k(central->peripheral) = 0.0163 with
    # k(peripheral->central) = 0.0096 reproduces the reported whole-body half-lives (alpha 4.3 h,
    # beta 80 h) and the Supplementary Figure 1 curves; the printed-subscript orientation gives a
    # beta half-life of about 46 h. So for the whole-body table k2,1 is the central-to-peripheral
    # constant -- the opposite orientation to the serum tables 4 and 5, where the reported
    # half-lives instead pin k2,1 as the peripheral-to-central constant.
    lkel <- log(0.105)
    label("Whole-body central elimination rate constant at a molar ratio of 1, AWB (1/h)") # Table 6 'AWB' Estimation = 0.105 (SD 0.004); kel = AWB * MR^BWB
    e_pretarget_molar_ratio_kel <- 0.14
    label("Power exponent of the molar ratio on the whole-body elimination rate constant, BWB (unitless)") # Table 6 'BWB' Estimation = 0.14 (SD 0.01)
    lk12 <- log(0.0163)
    label("Whole-body central-to-peripheral rate constant (1/h)") # Table 6 'k2,1' Estimation = 0.0163 (SD 0.0014); orientation see block comment
    lk21 <- log(0.0096)
    label("Whole-body peripheral-to-central rate constant (1/h)") # Table 6 'k1,2' Estimation = 0.0096 (SD 0.0009); orientation see block comment

    # Residual error not reported; fixed at zero so the model is a typical-value predictor.
    propSd <- fixed(0)
    label("Proportional residual SD; not reported (fraction)") # not reported in Bodet-Milin 2015
  })

  model({
    # Whole-body central elimination: kel = AWB * MR^BWB (Methods 'Pharmacokinetics';
    # Table 6 footnote a). No explicit volume is fitted, so the states carry activity directly.
    kel <- exp(lkel) * PRETARGET_MOLAR_RATIO^e_pretarget_molar_ratio_kel
    k12 <- exp(lk12)
    k21 <- exp(lk21)

    d/dt(central) <- -(kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Whole-body activity = central + distribution compartment (Methods 'Pharmacokinetics').
    Awb <- central + peripheral1
    Awb ~ prop(propSd)
  })
}
