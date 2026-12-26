Wang_2021_rifaximin_mouse <- function() {
  description <- paste(
    "Preclinical (mouse, lactating female CD-1; Staphylococcus aureus",
    "mastitis). Rifaximin PK/PD model of Wang 2021 driven by AUC0-24/MIC.",
    "A two-compartment model describes rifaximin in mammary gland tissue",
    "after an intramammary dose into a single gland (Wang 2021 Table 4,",
    "Phoenix NLME fit of four single-dose groups of 50-400 ug per gland);",
    "the gland-tissue AUC accumulated over the first 24 h of treatment",
    "(auc_0_24) divided by the MIC90 of 0.063 ug/mL gives the PK/PD index,",
    "and the inhibitory sigmoid Emax model of Wang 2021 (Methods 'PK/PD",
    "Analysis'; Table 5) gives the change in gland S. aureus count over",
    "the 24 h of treatment (dlog10cfu, log10 CFU per gland, positive = net",
    "growth). log_cfu adds that change to the approximate pre-treatment",
    "burden of 7 log10 CFU per gland. Both PD outputs are the paper's 24 h",
    "endpoint and are meant to be read at t = 24 h after the first dose;",
    "before 24 h they reflect only the exposure accumulated so far. The",
    "paper's parameter names are inverted relative to the usual convention",
    "(its 'Emax' is the drug-free growth, its 'E0' the maximal kill); this",
    "file maps them onto the canonical e0 (effect at zero exposure) =",
    "+4.33 and emax (maximal drug effect) = 4.33 - 7.32 = -2.99 log10 CFU",
    "per gland. Doses are ug per gland and volumes are grams of gland",
    "tissue, so Cc is total tissue rifaximin in ug/g. Between-animal",
    "variability and residual error of the PK fit were not reported, and",
    "the PD fit reports only R^2, so the model is typical-value only and",
    "addSd is held at 0."
  )
  reference <- paste(
    "Wang H, Chen C, Chen X, Zhang J, Liu Y, Li X. (2021).",
    "PK/PD modeling to assess rifaximin clinical dosage in",
    "a mouse model of Staphylococcus aureus-induced mastitis. Frontiers in",
    "Veterinary Science 8:651369. doi:10.3389/fvets.2021.651369.",
    sep = " "
  )
  vignette <- "Wang_2021_rifaximin"
  units <- list(
    time = "h",
    dosing = "ug (rifaximin per mammary gland)",
    concentration = "ug/g (gland-tissue rifaximin, Cc); log10 CFU per gland (log_cfu, dlog10cfu)"
  )

  paper_specific_compartments <- c("auc_0_24")

  compartmentData <- list(
    central = list(analyte = "rifaximin", units = "ug", specimen = "tissue", verified = TRUE),
    peripheral1 = list(analyte = "rifaximin", units = "ug", specimen = "tissue", verified = TRUE),
    auc_0_24 = list(analyte = "rifaximin", units = "ug*h/g", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "mouse (CD-1, lactating female)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    weight_range = "30-45 g",
    sex_female_pct = 100,
    organism = paste(
      "Staphylococcus aureus Newbould 305 (ATCC 29740), a bovine mastitis",
      "isolate; rifaximin MIC 0.0625 ug/mL by CLSI broth microdilution.",
      "41 clinical S. aureus isolates from dairy cows with mastitis in the",
      "Beijing suburbs (2017-2019) had MICs of 0.031-0.125 ug/mL, MIC50",
      "0.031 ug/mL and MIC90 0.063 ug/mL (Table 1)"
    ),
    disease_state = paste(
      "Mouse model of S. aureus mastitis: lactating CD-1 mice, offspring",
      "removed before inoculation of 400 CFU of S. aureus Newbould 305 into",
      "each L4 and R4 mammary gland; treatment started 9 h later, when the",
      "burden is about 7 log10 CFU per gland. PK was measured in uninfected",
      "lactating mice."
    ),
    dose_range = paste(
      "PK: single intramammary doses of 50, 100, 200 and 400 ug per gland",
      "into both the L4 and R4 glands, each gland dosed individually (4",
      "mice, 8 glands, per sampling time per dose). PD: 18 regimens of 25,",
      "50, 100, 200, 400 and 800 ug per gland every 8, 12 or 24 h for 24 h",
      "(3 mice per regimen)."
    ),
    regions = "China (Feed Research Institute, Chinese Academy of Agricultural Sciences, Beijing)",
    notes = paste(
      "PK fitted in Phoenix 8.1 by non-compartmental analysis (Table 3)",
      "and a non-linear mixed-effect two-compartment model selected by AIC",
      "(Table 4). A dose into one gland left the untreated contralateral",
      "gland at or below the LOQ of 400 ng/g, so each gland is an",
      "independent PK system. Multiple-dose PK/PD indices were extrapolated",
      "from the single-dose PK. The sigmoid Emax fit of AUC24/MIC had R^2 =",
      "0.97 (Figure 4A); the %T>MIC fit (R^2 = 0.57) was rejected and its",
      "parameters were not reported. Published AUC24/MIC targets: 8,173.48",
      "h for a 1.5 and 14,281.63 h for a 2 log10 CFU per gland reduction."
    )
  )

  ini({
    # -----------------------------------------------------------------
    # Gland-tissue PK: two compartments, dose straight into the gland
    # -----------------------------------------------------------------
    # Table 4 'SD' and 'CV%' are the standard errors and relative standard
    # errors of the fixed effects (CV% = SD / estimate), not between-animal
    # variability; no omega or residual error is printed.
    lcl <- log(0.29)
    label("Clearance from the central gland compartment CL (g/h)") # Table 4, row 'Cl1' = 0.29 g/h (SD 0.00, CV 1.57%)
    lvc <- log(2.15)
    label("Central gland compartment volume of distribution Vc (g)") # Table 4, row 'V1' = 2.15 g (SD 0.07, CV 3.22%)
    lq <- log(0.89)
    label("Intercompartmental clearance Q (g/h)") # Table 4, row 'Cl2' = 0.89 g/h (SD 0.34, CV 37.77%)
    lvp <- log(0.46)
    label("Peripheral gland compartment volume of distribution Vp (g)") # Table 4, row 'V2' = 0.46 g (SD 0.09, CV 18.84%)

    # MIC90 of the clinical isolates, the denominator of the index.
    mic <- fixed(0.063)
    label("Rifaximin MIC90 of 41 bovine mastitis S. aureus isolates (ug/mL)") # Results 'Distribution of MICs': MIC90 = 0.063 ug/mL; Discussion: 'the MIC90 of 0.063 ug/ml was used in the PK/PD model'

    # -----------------------------------------------------------------
    # Inhibitory sigmoid Emax on AUC24/MIC (Methods 'PK/PD Analysis', Table 5)
    # -----------------------------------------------------------------
    # Printed form: E = Emax - (Emax - E0) * Ce^N / (EC50^N + Ce^N), with
    # the paper's Emax the 24 h change in drug-free glands and its E0 the
    # change at maximal drug effect. Canonical roles:
    #   e0   <- paper 'Log Emax'                 = 4.33
    #   emax <- paper 'Log Emax' - ('Log Emax - Log E0') = 4.33 - 7.32
    # Both are signed log10 changes and stay on the natural scale.
    e0 <- 4.33
    label("Change in gland S. aureus count over 24 h without drug; per gland (log10 CFU)") # Table 5, 'Log Emax (log10CFU/gland)' = 4.33 +/- 2.00
    emax <- -2.99
    label("Change in gland S. aureus count over 24 h at maximal drug effect; per gland (log10 CFU)") # Table 5, 'Log Emax-Log E0 (log10CFU/gland)' = 7.32 +/- 2.14, so E0 = 4.33 - 7.32 = -2.99
    lec50 <- log(1734.33)
    label("AUC24/MIC producing half the maximal effect EC50 (h)") # Table 5, 'EC50 (h)' = 1,734.33 +/- 1,004.34
    lhill <- log(0.88)
    label("Hill coefficient N of the AUC24/MIC effect curve (unitless)") # Table 5, 'Slope (N)' = 0.88 +/- 0.18

    # Pre-treatment burden, a design input.
    log10_cfu0 <- fixed(7)
    label("Gland S. aureus burden at the start of treatment; per gland (log10 CFU)") # Methods 'Pharmacodynamics Trial': 'should have reached about 7log10CFU/gland after 9 h of growth in vivo'

    addSd <- fixed(0)
    label("Additive residual SD on log_cfu; per gland (log10 CFU)") # not reported (R^2 = 0.97 only, Figure 4A)
  })

  model({
    cl <- exp(lcl)
    vc <- exp(lvc)
    q <- exp(lq)
    vp <- exp(lvp)
    ec50 <- exp(lec50)
    hill <- exp(lhill)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    # Total gland-tissue rifaximin (ug/g).
    Cc <- central / vc

    # Gland-tissue AUC over the first 24 h after the first dose; constant
    # after 24 h, so the index holds its 24 h value from then on. Tissue
    # ug/g over an MIC in ug/mL treats 1 g of gland as 1 mL, as the paper does.
    d/dt(auc_0_24) <- Cc * (t < 24)
    aucmic <- auc_0_24 / mic

    # Signed change in log10 CFU per gland over the 24 h of treatment:
    # e0 at zero exposure, approaching emax at high exposure.
    dlog10cfu <- e0 - (e0 - emax) * aucmic^hill / (aucmic^hill + ec50^hill)
    log_cfu <- log10_cfu0 + dlog10cfu
    log_cfu ~ add(addSd)
  })
}
