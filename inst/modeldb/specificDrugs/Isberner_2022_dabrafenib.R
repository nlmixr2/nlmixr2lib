Isberner_2022_dabrafenib <- function() {
  description <- paste(
    "Population PK model-informed VAMS-to-serum conversion model for oral",
    "dabrafenib in adults with BRAF V600-mutant melanoma (Isberner 2022). The",
    "serum PK is the covariate-free base dabrafenib / hydroxy-dabrafenib model",
    "of Balakirouchenane 2020: dabrafenib two-compartment with first-order",
    "absorption (rate constant fixed) and an absorption lag time, eliminated",
    "only by conversion to hydroxy-dabrafenib, itself two-compartment with",
    "first-order elimination; apparent oral parameters, IIV on dabrafenib CL/F",
    "and V2/F and on hydroxy-dabrafenib CLm/F and V3/F, IOV on dabrafenib",
    "CL/F, proportional residual errors. Isberner 2022 adds a whole-blood",
    "output for self-sampled capillary blood (volumetric absorptive",
    "micro-sampling, VAMS) in which red cells only dilute the sample:",
    "Cblood = Cserum * (1 - Hct). No conversion parameter is estimated.",
    sep = " "
  )
  reference <- paste(
    "Isberner N, Gesierich A, Balakirouchenane D, Schilling B,",
    "Aghai-Trommeschlaeger F, Zimmermann S, Kurlbaum M, Puszkiel A,",
    "Blanchet B, Klinker H, Scherf-Clavel O.",
    "Monitoring of Dabrafenib and Trametinib in Serum and Self-Sampled",
    "Capillary Blood in Patients with BRAFV600-Mutant Melanoma.",
    "Cancers. 2022;14(19):4566. doi:10.3390/cancers14194566.",
    "Conversion formula and dabrafenib parameters from Figure 1A; these equal",
    "the 'Base DAB/OHD Model' column of Balakirouchenane D et al. Cancers.",
    "2020;12(4):931 (doi:10.3390/cancers12040931), Table 2, from which the",
    "hydroxy-dabrafenib parameters and residual errors (not reprinted in",
    "Isberner 2022) are taken.",
    sep = " "
  )
  vignette <- "Isberner_2022_dabrafenib_trametinib"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  compartmentData <- list(
    depot = list(
      analyte = "dabrafenib",
      units = "mg (apparent, i.e. amount/F)",
      specimen = "administration site",
      verified = FALSE
    ),
    central = list(
      analyte = "dabrafenib",
      units = "mg (apparent, i.e. amount/F)",
      specimen = "serum",
      verified = FALSE
    ),
    peripheral1 = list(
      analyte = "dabrafenib",
      units = "mg (apparent, i.e. amount/F)",
      specimen = "serum",
      verified = FALSE
    ),
    central_ohdab = list(
      analyte = "hydroxy-dabrafenib",
      units = "mg dabrafenib-equivalents (apparent, i.e. amount/F)",
      specimen = "serum",
      verified = FALSE
    ),
    peripheral1_ohdab = list(
      analyte = "hydroxy-dabrafenib",
      units = "mg dabrafenib-equivalents (apparent, i.e. amount/F)",
      specimen = "serum",
      verified = FALSE
    )
  )

  covariateData <- list(
    HCT = list(
      description = "Haematocrit",
      units = "%",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters only the whole-blood (VAMS) output, as the volume fraction",
        "HCT / 100 in Cblood = Cc * (1 - Hct) (Figure 1A, written there as",
        "Cserum = Cblood / (1 - Hct)). Dabrafenib is >99.5% protein bound, so",
        "partitioning into red cells is neglected (Methods 2.8). The paper does",
        "not say whether an individual measured haematocrit or a fixed value",
        "was used, and reports no haematocrit summary; supply the subject's",
        "haematocrit in percent. Has no effect on the serum outputs.",
        sep = " "
      ),
      source_name = "Hct"
    ),
    OCC = list(
      description = "Occasion index for the inter-occasion variability on dabrafenib CL/F",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = paste(
        "Isberner 2022 Table 2 reports one CL/F estimate per at-home VAMS",
        "sampling occasion (up to four per patient), each drawing on the IOV of",
        "17.2% (Figure 1A). Six occasion slots are provided; an OCC value",
        "outside 1-6 receives no IOV. Set OCC = 1 throughout to simulate a",
        "single occasion.",
        sep = " "
      ),
      source_name = "OCC"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Retained on dabrafenib CL/F and hydroxy-dabrafenib CLm/F in the Balakirouchenane 2020 FINAL model, but the conversion model uses the covariate-free BASE model (Figure 1A values). Isberner 2022 found no post hoc association of the individual PK parameters with age (Results 3.3). Cohort median 66 (40-76) years (Table 1)."
    ),
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      notes = "Retained on dabrafenib CL/F in the Balakirouchenane 2020 FINAL model; absent from the BASE model used here. No post hoc association with sex in Isberner 2022. 8 of 27 patients (29.6%) female (Table 1)."
    ),
    BMI = list(
      description = "Body mass index",
      units = "kg/m^2",
      type = "continuous",
      notes = "Not a model covariate; post hoc correlation with the individual PK parameters showed no association. Median 26.7 (18.3-39.3) kg/m^2 (Table 1)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 27L,
    n_studies = 1L,
    n_observations = paste(
      "278 (hydroxy-)dabrafenib serum samples and 169 dabrafenib VAMS samples",
      "(from 18 patients contributing micro-samples, collected in the clinic and",
      "at home); hydroxy-dabrafenib was not measured in VAMS",
      sep = " "
    ),
    age_range = "40-76 years (median 66)",
    weight_range = "54.4-115 kg (mean 81.2)",
    sex_female_pct = 29.6,
    race_ethnicity = c(Caucasian = 100),
    disease_state = paste(
      "Adults with advanced or metastatic BRAF V600-mutant melanoma (AJCC stage",
      "III 12, stage IV 15) treated in routine care with dabrafenib plus",
      "trametinib (Table 1).",
      sep = " "
    ),
    dose_range = paste(
      "Dabrafenib 150 mg orally twice daily (270 of 278 serum samples), with",
      "reduced doses (for example 100 or 75 mg twice daily) in some patients.",
      sep = " "
    ),
    regions = "Germany (University Hospital Wuerzburg)",
    notes = paste(
      "Prospective observational study, July 2019 to May 2021; steady state",
      "assumed after 14 days of continuous dosing. Serum dabrafenib by LC-MS/MS",
      "(LLOQ 6 ng/mL), hydroxy-dabrafenib by a second LC-MS/MS method (LLOQ",
      "10 ng/mL); capillary blood by 20 uL Mitra VAMS devices (dabrafenib LLOQ",
      "6 ng/mL). Serum and VAMS data consolidated and fit with Bayesian",
      "estimates in Monolix 2021R1. Visual predictive check on 90 at-home VAMS",
      "samples from eight patients (Figure 4A).",
      sep = " "
    )
  )

  ini({
    # ---- Dabrafenib absorption (Figure 1A = Balakirouchenane 2020 Table 2, Base DAB/OHD Model) ----
    lka <- fixed(log(1.8)); label("Dabrafenib first-order absorption rate constant (1/h)") # Figure 1A 'ka = 1.8 1/h'; Balakirouchenane 2020 Table 2 '1.8 fixed'
    ltlag <- log(0.50); label("Dabrafenib absorption lag time (h)") # Figure 1A 'Tlag = 0.5 h'; Balakirouchenane 2020 Table 2 base '0.50' (RSE 0.20%)

    # ---- Dabrafenib disposition (apparent values) ----
    # Dabrafenib is eliminated only by conversion to hydroxy-dabrafenib, so
    # CL/F is also the formation clearance of the metabolite.
    lcl <- log(17.7); label("Dabrafenib apparent clearance CL/F (L/h)") # Figure 1A 'CL/F = 17.7 L/h'; Balakirouchenane 2020 Table 2 base (RSE 6.4%)
    lvc <- log(39.5); label("Dabrafenib apparent central volume V2/F (L)") # Figure 1A 'CENT 39.5 L'; Balakirouchenane 2020 Table 2 base (RSE 13.1%)
    lq <- log(3.85); label("Dabrafenib apparent intercompartmental clearance Q/F (L/h)") # Figure 1A 'Q/F = 3.85 L/h'; Balakirouchenane 2020 Table 2 base (RSE 23.0%)
    lvp <- log(19.6); label("Dabrafenib apparent peripheral volume V4/F (L)") # Figure 1A 'PER 19.6 L'; Balakirouchenane 2020 Table 2 base (RSE 19.6%)

    # ---- Hydroxy-dabrafenib disposition (Balakirouchenane 2020 Table 2, Base DAB/OHD Model) ----
    lcl_ohdab <- log(22.8); label("Hydroxy-dabrafenib apparent clearance CLm/F (L/h)") # Balakirouchenane 2020 Table 2 base 'CLm/F (L/h) 22.8' (RSE 5.8%)
    lvc_ohdab <- log(5.23); label("Hydroxy-dabrafenib apparent central volume V3/F (L)") # Balakirouchenane 2020 Table 2 base 'V3/F (L) 5.23' (RSE 26.2%)
    lq_ohdab <- log(7.39); label("Hydroxy-dabrafenib apparent intercompartmental clearance Qm/F (L/h)") # Balakirouchenane 2020 Table 2 base 'Qm/F (L/h) 7.39' (RSE 23.7%)
    lvp_ohdab <- log(25.7); label("Hydroxy-dabrafenib apparent peripheral volume V5/F (L)") # Balakirouchenane 2020 Table 2 base 'V5/F (L) 25.7' (RSE 20.4%)

    # ---- Inter-individual variability ----
    # Reported as CV%; on the exponential-eta scale omega^2 = log(1 + CV^2),
    # as in Balakirouchenane_2020_dabrafenib.
    etalcl ~ 0.046846 # log(1 + 0.219^2); Figure 1A 'IIV = 21.9%'; Balakirouchenane 2020 Table 2 base
    etalvc ~ 0.169658 # log(1 + 0.430^2); Figure 1A 'IIV = 43.0%'; Balakirouchenane 2020 Table 2 base
    etalcl_ohdab ~ 0.069362 # log(1 + 0.268^2); Balakirouchenane 2020 Table 2 base 'IIV CLm/F (%) 26.8'
    etalvc_ohdab ~ 0.533917 # log(1 + 0.840^2); Balakirouchenane 2020 Table 2 base 'IIV V3/F (%) 84.0'

    # ---- Inter-occasion variability on dabrafenib CL/F ----
    # Occasion-indicator expansion; the first slot carries the estimate and the
    # others repeat it as fixed.
    etaiov_cl_1 ~ 0.029155 # log(1 + 0.172^2); Figure 1A 'IOV = 17.2%'; Balakirouchenane 2020 Table 2 base
    etaiov_cl_2 ~ fixed(0.029155)
    etaiov_cl_3 ~ fixed(0.029155)
    etaiov_cl_4 ~ fixed(0.029155)
    etaiov_cl_5 ~ fixed(0.029155)
    etaiov_cl_6 ~ fixed(0.029155)

    # ---- Residual error (serum; Balakirouchenane 2020 Table 2, base) ----
    # The two proportional errors were estimated with a correlation of 87.3%;
    # correlated residual errors cannot be expressed in nlmixr2, so they are
    # independent here.
    propSd <- 0.492; label("Dabrafenib proportional residual error (fraction)") # Balakirouchenane 2020 Table 2 base 'RUV of DAB (%) 49.2' (RSE 6.4%)
    propSd_ohdab <- 0.531; label("Hydroxy-dabrafenib proportional residual error (fraction)") # Balakirouchenane 2020 Table 2 base 'RUV of OHD (%) 53.1' (RSE 6.4%)
  })

  model({
    # Balakirouchenane 2020 fit the parent-metabolite model in molar units
    # with complete conversion; doses are in mg of dabrafenib, the metabolite
    # states hold dabrafenib-equivalent mg, and the hydroxy-dabrafenib
    # concentration is converted to mass units with the molecular-weight
    # ratio (computed from C23H20F3N5O2S2 and C23H20F3N5O3S2).
    mwDab <- 519.56 # g/mol
    mwOhd <- 535.56 # g/mol
    mgPerLToNgPerMl <- 1000
    hct_frac <- HCT / 100

    iov_cl <- (OCC == 1) * etaiov_cl_1 + (OCC == 2) * etaiov_cl_2 +
      (OCC == 3) * etaiov_cl_3 + (OCC == 4) * etaiov_cl_4 +
      (OCC == 5) * etaiov_cl_5 + (OCC == 6) * etaiov_cl_6

    ka <- exp(lka)
    tlag <- exp(ltlag)
    cl <- exp(lcl + etalcl + iov_cl)
    vc <- exp(lvc + etalvc)
    q <- exp(lq)
    vp <- exp(lvp)
    cl_ohdab <- exp(lcl_ohdab + etalcl_ohdab)
    vc_ohdab <- exp(lvc_ohdab + etalvc_ohdab)
    q_ohdab <- exp(lq_ohdab)
    vp_ohdab <- exp(lvp_ohdab)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    kel_ohdab <- cl_ohdab / vc_ohdab
    k12_ohdab <- q_ohdab / vc_ohdab
    k21_ohdab <- q_ohdab / vp_ohdab

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(central_ohdab) <- kel * central - kel_ohdab * central_ohdab -
      k12_ohdab * central_ohdab + k21_ohdab * peripheral1_ohdab
    d/dt(peripheral1_ohdab) <- k12_ohdab * central_ohdab - k21_ohdab * peripheral1_ohdab

    lag(depot) <- tlag

    # Serum concentrations
    Cc <- central / vc * mgPerLToNgPerMl
    Cc_ohdab <- central_ohdab / vc_ohdab * (mwOhd / mwDab) * mgPerLToNgPerMl
    # Whole-blood (VAMS) dabrafenib concentration, Figure 1A rearranged
    Cblood <- Cc * (1 - hct_frac)

    Cc ~ prop(propSd)
    Cc_ohdab ~ prop(propSd_ohdab)
  })
}
