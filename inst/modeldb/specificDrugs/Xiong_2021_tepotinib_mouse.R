Xiong_2021_tepotinib_mouse <- function() {
  description <- paste(
    "Preclinical (mouse, KP-4 pancreatic carcinoma xenograft in BALB/c nu/nu",
    "mice). Two-compartment oral PK model for tepotinib (first-order",
    "absorption) driving a Simeoni tumour growth inhibition model with",
    "exponential-to-linear growth, a saturable (Kmax / KC50) kill of",
    "proliferating cells and three damaged-cell transit compartments.",
    "Naive-pooled fit to mean tumour volumes; no IIV."
  )
  reference <- paste(
    "Xiong W, Friese-Hamim M, Johne A, Stroh C, Klevesath M, Falchook GS,",
    "Hong DS, Girard P, El Bawab S. Translational pharmacokinetic-",
    "pharmacodynamic modeling of preclinical and clinical data of the oral MET",
    "inhibitor tepotinib to determine the recommended phase II dose.",
    "CPT Pharmacometrics Syst Pharmacol. 2021;10(5):428-440.",
    "doi:10.1002/psp4.12602. PMCID PMC8129711.",
    "TGI values from Supplementary Table S2; PK values and model structure from",
    "the Supplementary Phoenix (PML) code of the PK/tumour growth inhibition",
    "preclinical model."
  )
  vignette <- "Xiong_2021_tepotinib"
  units <- list(time = "h", dosing = "mg/kg", concentration = "ng/mL")

  compartmentData <- list(
    depot = list(analyte = "tepotinib", units = "mg/kg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "tepotinib", units = "mg/kg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "tepotinib", units = "mg/kg", specimen = "tissue", verified = TRUE),
    cycling_cells = list(analyte = "proliferating tumour cells", units = "mm^3", specimen = "tumor", verified = TRUE),
    damaged_cells1 = list(
      analyte = "damaged tumour cells, stage 1",
      units = "mm^3",
      specimen = "tumor",
      verified = TRUE
    ),
    damaged_cells2 = list(
      analyte = "damaged tumour cells, stage 2",
      units = "mm^3",
      specimen = "tumor",
      verified = TRUE
    ),
    damaged_cells3 = list(
      analyte = "damaged tumour cells, stage 3",
      units = "mm^3",
      specimen = "tumor",
      verified = TRUE
    )
  )

  population <- list(
    species = "mouse (BALB/c nu/nu, KP-4 human pancreatic carcinoma subcutaneous xenograft)",
    n_studies = 2L,
    age_range = "6-12 weeks at cell implantation",
    disease_state = "KP-4 (HGF/MET autocrine) cell-line xenograft, tumours 80-300 mm^3 at the start of treatment.",
    dose_range = "Tepotinib 5-200 mg/kg once daily by oral gavage for 10 or 15 days, or vehicle.",
    notes = paste(
      "Tumour volume (l * w^2 / 2) from two KP-4 efficacy studies (10 mice per",
      "group) was pooled across animals and fitted to the mean profiles",
      "(Figure 2a), with the plasma PK parameters held at their earlier",
      "estimates ('freeze' in the Phoenix code)."
    )
  )

  ini({
    # ---- Tepotinib plasma PK (Phoenix PML code; frozen in the TGI fit).
    #      The code is unit-free; doses in mg/kg with volumes read as mL/kg
    #      give plasma concentrations in ng/mL (see vignette). ----
    lka <- fixed(log(0.567)); label("Absorption rate constant ka (1/h)") # Phoenix code 'fixef(tvKa (freeze) = c(, 0.567 , ))'
    lvc <- fixed(log(10749)); label("Apparent central volume V/F (mL/kg)") # Phoenix code 'fixef(tvV (freeze) = c(, 10749 , ))'
    lvp <- fixed(log(4520)); label("Apparent peripheral volume V2/F (mL/kg)") # Phoenix code 'fixef(tvV2 (freeze) = c(, 4520 , ))'
    lcl <- fixed(log(7868)); label("Apparent clearance CL/F (mL/h/kg)") # Phoenix code 'fixef(tvCl (freeze) = c(, 7868 , ))'
    lq <- fixed(log(241)); label("Apparent inter-compartmental clearance Cl2/F (mL/h/kg)") # Phoenix code 'fixef(tvCl2 (freeze) = c(, 241 , ))'

    # ---- Simeoni TGI (Supplementary Table S2) ----
    ltumor_exp_growth <- log(0.00678); label("Exponential tumour growth rate L0 (1/h)") # Table S2 'L0' = 0.00678 1/h (CV 11.5%)
    ltumor_lin_growth <- log(3.99); label("Linear tumour growth rate L1 (mm^3/h)") # Table S2 'L1' = 3.99 (CV 6.9%); units printed as 1/h, zero-order rate so mm^3/h
    lkkill <- log(0.0088); label("Maximum drug-induced kill rate Kmax (1/h)") # Table S2 'Kmax' = 0.0088 1/h (CV 12.5%)
    lkc50 <- log(23.9); label("Plasma tepotinib concentration at half-maximal kill rate KC50 (ng/mL)") # Table S2 'KC50' = 23.9 ng/mL (CV 44.4%)
    ldamage_transit <- log(0.136); label("Damaged-cell transit rate constant K1 (1/h)") # Table S2 'K1' = 0.136 1/h (CV 85.9%)
    lrbase_tumor <- log(239); label("Tumour volume at the start of treatment TV0 (mm^3)") # Table S2 'TV0' = 239 mm^3 (CV 7.4%)
    pow_growth_switch <- fixed(20); label("Switch sharpness between exponential and linear growth psi (unitless)") # Phoenix code 'fixef(psi (freeze) = c(, 20, ))'

    # The Phoenix code declares an additive error on tumour volume
    # ('error(EEps = 1)', the initial value); its estimate is not reported.
    addSd_tumor_vol <- fixed(0); label("Additive residual error on tumour volume; ZERO -- not reported in the source (mm^3)")
  })

  model({
    ka <- exp(lka)
    vc <- exp(lvc)
    vp <- exp(lvp)
    cl <- exp(lcl)
    q <- exp(lq)
    tumorExpGrowth <- exp(ltumor_exp_growth)
    tumorLinGrowth <- exp(ltumor_lin_growth)
    kmax <- exp(lkkill)
    kc50 <- exp(lkc50)
    damageTransit <- exp(ldamage_transit)
    rbase_tumor <- exp(lrbase_tumor)

    # Plasma PK. Dose in mg/kg into depot; mg/kg / (mL/kg) x 1e6 = ng/mL.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - (cl / vc) * central - (q / vc) * central + (q / vp) * peripheral1
    d/dt(peripheral1) <- (q / vc) * central - (q / vp) * peripheral1
    Cc <- 1e6 * central / vc

    # Simeoni TGI (Phoenix code): growth of proliferating cells switches from
    # exponential to linear through psi, with the total tumour volume in the
    # switch term; the saturable kill moves cells into three transit stages.
    kill <- kmax * Cc / (kc50 + Cc)
    tumor_vol <- cycling_cells + damaged_cells1 + damaged_cells2 + damaged_cells3
    cycling_cells(0) <- rbase_tumor
    d/dt(cycling_cells) <- tumorExpGrowth * cycling_cells /
      ((1 + (tumorExpGrowth / tumorLinGrowth * tumor_vol)^pow_growth_switch)^(1 / pow_growth_switch)) -
      kill * cycling_cells
    d/dt(damaged_cells1) <- kill * cycling_cells - damageTransit * damaged_cells1
    d/dt(damaged_cells2) <- damageTransit * (damaged_cells1 - damaged_cells2)
    d/dt(damaged_cells3) <- damageTransit * (damaged_cells2 - damaged_cells3)

    tumor_vol ~ add(addSd_tumor_vol)
  })
}
