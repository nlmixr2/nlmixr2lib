Isberner_2022_trametinib <- function() {
  description <- paste(
    "Population PK model-informed VAMS-to-serum conversion model for oral",
    "trametinib in adults with BRAF V600-mutant melanoma (Isberner 2022). The",
    "serum PK is the Balakirouchenane 2020 two-compartment model with",
    "first-order absorption, an absorption lag time and linear elimination",
    "(apparent oral parameters, IIV on CL/F and Q/F, additive residual error),",
    "carried over unchanged; Isberner 2022 adds a whole-blood output for",
    "self-sampled capillary blood (volumetric absorptive micro-sampling, VAMS)",
    "through a haematocrit-dependent conversion with an estimated blood-cell",
    "to plasma partition coefficient Kbp (4.62, log-normal IIV):",
    "Cblood = Cserum * ((1 - Hct) + Hct * Kbp).",
    sep = " "
  )
  reference <- paste(
    "Isberner N, Gesierich A, Balakirouchenane D, Schilling B,",
    "Aghai-Trommeschlaeger F, Zimmermann S, Kurlbaum M, Puszkiel A,",
    "Blanchet B, Klinker H, Scherf-Clavel O.",
    "Monitoring of Dabrafenib and Trametinib in Serum and Self-Sampled",
    "Capillary Blood in Patients with BRAFV600-Mutant Melanoma.",
    "Cancers. 2022;14(19):4566. doi:10.3390/cancers14194566.",
    "Conversion model from Figure 1B and Results 3.4; serum PK parameters",
    "(printed in Figure 1B) from Balakirouchenane D et al. Cancers.",
    "2020;12(4):931 (doi:10.3390/cancers12040931), Table 3.",
    sep = " "
  )
  vignette <- "Isberner_2022_dabrafenib_trametinib"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  compartmentData <- list(
    depot = list(
      analyte = "trametinib",
      units = "mg (apparent, i.e. amount/F)",
      specimen = "administration site",
      verified = FALSE
    ),
    central = list(
      analyte = "trametinib",
      units = "mg (apparent, i.e. amount/F)",
      specimen = "serum",
      verified = FALSE
    ),
    peripheral1 = list(
      analyte = "trametinib",
      units = "mg (apparent, i.e. amount/F)",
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
        "HCT / 100 in Cblood = Cc * ((1 - Hct) + Hct * Kbp) (Figure 1B, written",
        "there as Cserum = Cblood / ((1 - Hct) + Hct * Kbp)). The paper does not",
        "say whether an individual measured haematocrit or a fixed value was",
        "used, and reports no haematocrit summary for the cohort; supply the",
        "subject's haematocrit in percent. Has no effect on the serum Cc.",
        sep = " "
      ),
      source_name = "Hct"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Not a model covariate. Isberner 2022 correlated the Bayesian individual PK parameters with age post hoc and found no association (Results 3.3, Supplementary Table S6). Cohort median 66 (40-76) years (Table 1)."
    ),
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      notes = "Not a model covariate; post hoc correlation with the individual PK parameters showed no association. 8 of 27 patients (29.6%) female (Table 1)."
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
      "266 trametinib serum samples and 158 trametinib VAMS samples (from 18",
      "patients contributing micro-samples, collected in the clinic and at home)",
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
      "Trametinib 2 mg orally once daily (214 of 266 serum samples), reduced",
      "doses of 1 and 1.5 mg once daily in some patients; with dabrafenib 150 mg",
      "twice daily.",
      sep = " "
    ),
    regions = "Germany (University Hospital Wuerzburg)",
    notes = paste(
      "Prospective observational study, July 2019 to May 2021; steady state",
      "assumed after 14 days of continuous dosing. Serum by LC-MS/MS (LLOQ",
      "2 ng/mL); capillary blood by 20 uL Mitra VAMS devices, LC-MS/MS (LLOQ",
      "2 ng/mL). Serum and VAMS data consolidated and fit in Monolix 2021R1 to",
      "the Balakirouchenane 2020 model extended with the conversion layer; Kbp",
      "and its IIV were estimated. Visual predictive check on 84 at-home VAMS",
      "samples from seven patients (Figure 4B).",
      sep = " "
    )
  )

  ini({
    # ---- Serum PK (Figure 1B = Balakirouchenane 2020 Table 3, final TRA model; apparent values) ----
    lka <- log(0.913); label("First-order absorption rate constant (1/h)") # Figure 1B 'ka = 0.913 1/h'; Balakirouchenane 2020 Table 3 (RSE 38.2%)
    ltlag <- log(0.709); label("Absorption lag time (h)") # Figure 1B 'Tlag = 0.709 h'; Balakirouchenane 2020 Table 3 (RSE 17.1%)
    lcl <- log(5.83); label("Apparent clearance CL/F (L/h)") # Figure 1B 'CL/F = 5.83 L/h'; Balakirouchenane 2020 Table 3 (RSE 4.6%)
    lvc <- log(61.9); label("Apparent central volume V2/F (L)") # Figure 1B 'CENT 61.9 L'; Balakirouchenane 2020 Table 3 (RSE 26.8%)
    lq <- log(64.9); label("Apparent intercompartmental clearance Q/F (L/h)") # Figure 1B 'Q/F = 64.9 L/h'; Balakirouchenane 2020 Table 3 (RSE 23.4%)
    lvp <- log(417); label("Apparent peripheral volume V3/F (L)") # Figure 1B 'PER 417 L'; Balakirouchenane 2020 Table 3 (RSE 42.2%)

    # ---- VAMS-to-serum conversion (Isberner 2022) ----
    lkp_rbc <- log(4.62); label("Blood-cell to plasma (serum) concentration ratio Kbp (unitless)") # Results 3.4 'population value for Kbp of 4.62 (RSE: 8.19%)'; Figure 1B 'Kbp = 4.62'

    # ---- Inter-individual variability ----
    # CL/F and Q/F: Balakirouchenane 2020 reports CV%, converted with
    # omega^2 = log(1 + CV^2) as in Balakirouchenane_2020_trametinib.
    etalcl ~ 0.083988 # log(1 + 0.296^2); Figure 1B 'IIV = 29.6%'; Balakirouchenane 2020 Table 3
    etalq ~ 0.496648 # log(1 + 0.802^2); Figure 1B 'IIV = 80.2%'; Balakirouchenane 2020 Table 3
    # Kbp: Monolix log-normal standard deviation omega_Kbp = 0.31, variance
    # 0.31^2 = 0.0961. Figure 1B's 'IIV = 9.61%' and the Discussion's
    # 'CV 9.6%' are this variance times 100, not a CV.
    etalkp_rbc ~ 0.0961 # Results 3.4 'IIV of omega_Kbp of 0.31 (RSE: 19.8%)'

    # ---- Residual error (serum) ----
    addSd <- 4.14; label("Additive residual error on serum trametinib (ng/mL)") # Balakirouchenane 2020 Table 3 'RUV (ng/mL) 4.14' (RSE 6.2%); not reprinted in Isberner 2022
  })

  model({
    mgPerLToNgPerMl <- 1000
    hct_frac <- HCT / 100

    ka <- exp(lka)
    tlag <- exp(ltlag)
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc)
    q <- exp(lq + etalq)
    vp <- exp(lvp)
    kp_rbc <- exp(lkp_rbc + etalkp_rbc)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    lag(depot) <- tlag

    # Serum concentration
    Cc <- central / vc * mgPerLToNgPerMl
    # Whole-blood (VAMS) concentration, Figure 1B rearranged
    Cblood <- Cc * ((1 - hct_frac) + hct_frac * kp_rbc)

    Cc ~ add(addSd)
  })
}
