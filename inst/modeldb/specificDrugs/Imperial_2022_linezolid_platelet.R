Imperial_2022_linezolid_platelet <- function() {
  description <- paste(
    "Sequential PK-toxicodynamic Friberg myelosuppression model of platelet",
    "count during and after linezolid treatment of extensively drug-resistant",
    "tuberculosis in the Nix-TB trial (Imperial 2022). Linezolid inhibits the",
    "proliferation of progenitor cells through a sigmoidal Emax function of",
    "the embedded Imperial 2022 linezolid plasma concentration; a proliferating",
    "pool, three transit compartments and a circulating-platelet pool with a",
    "homeostatic feedback exponent gamma reproduce the delayed, self-correcting",
    "decline. Correlated inter-individual variability on the baseline count,",
    "mean transit time and IC50, plus independent variability on Emax. The PK",
    "layer (modellib('Imperial_2022_linezolid')) is embedded with its",
    "parameters fixed, as in the paper's sequential fit.",
    sep = " "
  )
  reference <- paste(
    "Imperial MZ, Nedelman JR, Conradie F, Savic RM.",
    "Proposed Linezolid Dosing Strategies to Minimize Adverse Events for",
    "Treatment of Extensively Drug-Resistant Tuberculosis.",
    "Clin Infect Dis. 2022;74(10):1736-1747.",
    "doi:10.1093/cid/ciab699. PMID:34604901. PMCID:PMC9155613.",
    sep = " "
  )
  vignette <- "Imperial_2022_linezolid"
  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "10^9/L (platelet count in the circ compartment; Cc is linezolid plasma concentration in mg/L)"
  )

  compartmentData <- list(
    depot = list(analyte = "linezolid", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "linezolid", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "linezolid", units = "mg", specimen = "tissue", verified = TRUE),
    prol = list(
      analyte = "proliferating platelet progenitor cells",
      units = "10^9/L",
      specimen = "not applicable",
      verified = TRUE
    ),
    transit1 = list(
      analyte = "maturing platelet precursors",
      units = "10^9/L",
      specimen = "not applicable",
      verified = TRUE
    ),
    transit2 = list(
      analyte = "maturing platelet precursors",
      units = "10^9/L",
      specimen = "not applicable",
      verified = TRUE
    ),
    transit3 = list(
      analyte = "maturing platelet precursors",
      units = "10^9/L",
      specimen = "not applicable",
      verified = TRUE
    ),
    circ = list(analyte = "platelets", units = "10^9/L", specimen = "whole blood", verified = TRUE)
  )

  covariatesDataExcluded <- list(
    AGE = list(description = "Age", units = "years", type = "continuous", notes = "Screened, not retained (Table 2)."),
    WT = list(description = "Body weight", units = "kg", type = "continuous", notes = "Screened, not retained."),
    BMI = list(
      description = "Body mass index",
      units = "kg/m^2",
      type = "continuous",
      notes = "Screened, not retained."
    ),
    SEXF = list(
      description = "Female sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Screened, not retained."
    ),
    STUDY_GSUS2004072 = list(
      description = "HIV-positive status indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (HIV negative)",
      notes = "Screened, not retained."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 88L,
    n_studies = 1L,
    age_range = "18-60 years (Table 1)",
    weight_range = "29-112 kg (Table 1)",
    sex_female_pct = 48,
    disease_state = "Pulmonary XDR-TB or TI/NR MDR-TB; 42-54% living with HIV (Table 1).",
    dose_range = "Oral linezolid 1200 mg daily (600 mg twice daily or 1200 mg once daily) within the 6-month BPaL regimen, with recorded dose reductions/interruptions.",
    regions = "South Africa (Nix-TB trial, NCT02333799)",
    notes = paste(
      "1577 platelet samples in the 88 model-development participants (1892",
      "across all 104). Pretreatment platelet count median 354 x 10^9/L fell",
      "to 262 x 10^9/L by end of treatment; severe thrombocytopenia was rare",
      "(< 1% simulated). Sequential PK-toxicodynamic fit in NONMEM 7.4.1."
    )
  )

  ini({
    # ---- Embedded Imperial 2022 linezolid PK layer (fixed, sequential fit) ----
    lvmax <- fixed(log(126.4))
    label("Maximum rate of saturable linezolid elimination, Vmax = CLint * Km (mg/h)")
    # Supp Table 2 CLint 7.9 L/h * Km 16 mg/L = 126.4 mg/h (fixed from the PK model)
    lkm <- fixed(log(16))
    label("Michaelis-Menten constant Km (mg/L)")
    # Supp Table 2 Km = 16 mg/L
    lvc <- fixed(log(49))
    label("Apparent central volume of distribution Vc/F (L)")
    # Supp Table 2 Vc = 49 L
    lka <- fixed(log(1.1))
    label("First-order absorption rate constant ka (1/h)")
    # Supp Table 2 ka = 1.1 1/h
    lq <- fixed(log(0.8))
    label("Apparent intercompartmental clearance Q/F (L/h)")
    # Supp Table 2 Q = 0.8 L/h
    lvp <- fixed(log(14))
    label("Apparent peripheral volume of distribution Vp/F (L)")
    # Supp Table 2 Vp = 14 L
    etalvmax ~ fixed(0.031886)
    # Supp Table 2 IIV CLint 18% CV -> 0.031886 (fixed)
    etalvc ~ fixed(0.09749)
    # Supp Table 2 IIV Vc 32% CV -> 0.09749 (fixed)
    etalka ~ fixed(0.543777)
    # Supp Table 2 IIV ka 85% CV -> 0.543777 (fixed)

    # ---- Platelet Friberg layer (Supp Tables 6-7) ----
    lrbase <- log(352)
    label("Pretreatment platelet count, Circ0 (10^9/L)")
    # Supp Table 7 'Pretreatment platelet count, Circ0' = 352 x10^9/L (RSE 3)
    lmtt <- log(150)
    label("Mean transit time, MTT = 4/ktr (h)")
    # Supp Table 7 'Mean transit time, MTT' = 150 h (RSE 5)
    lpow_feedback <- log(0.29)
    label("Homeostatic feedback exponent, gamma (unitless)")
    # Supp Table 7 'Homeostatic feedback parameter, gamma' = 0.29 (RSE 7)
    lic50 <- log(2.8)
    label("Linezolid concentration for half-maximal inhibition of proliferation, IC50_Platelet (mg/L)")
    # Supp Table 7 'IC50_Platelet' = 2.8 mg/L (RSE 43)
    limax <- log(0.075)
    label("Maximum fractional inhibition of platelet proliferation, Emax_Platelet = 7.5% (unitless)")
    # Supp Table 7 'Emax_Platelet' = 7.5% (RSE 13) -> fraction 0.075
    hill <- 3.7
    label("Hill coefficient of the platelet exposure response, HILL_Platelet (unitless)")
    # Supp Table 7 'HILL_Platelet' = 3.7 (RSE 56)

    # Correlated random effects on Circ0, MTT and IC50 (Supp Table 7
    # 'Correlations'). The printed correlation formula is nonstandard and
    # yields |r|>1 as written, so the values are read as standard Pearson
    # correlations (vignette Assumptions).
    etalrbase + etalmtt + etalic50 ~ c(
      0.086178,
      0.005537, 0.008067,
      -0.087975, -0.052296, 0.733137
    )
    # diagonals: Supp Table 7 IIV Circ0 30% CV -> 0.086178; MTT 9% -> 0.008067;
    #   IC50 104% -> 0.733137.
    # off-diagonals (standard-correlation x SDs): Circ0&MTT +0.21 -> 0.005537;
    #   Circ0&IC50 -0.35 -> -0.087975; MTT&IC50 -0.68 -> -0.052296.
    etalimax ~ 0.199588
    # Supp Table 7 IIV Emax_Platelet 47% CV -> log(1 + 0.47^2) = 0.199588 (uncorrelated)

    propSd <- 0.17
    label("Proportional residual SD on platelet count (fraction)")
    # Supp Table 7 'Standard deviation of proportional residual error, sigma' = 0.17 (RSE 4)
  })

  model({
    # ---- Embedded PK layer (Supp Table 1) ----
    vmax <- exp(lvmax + etalvmax)
    km <- exp(lkm)
    vc <- exp(lvc + etalvc)
    ka <- exp(lka + etalka)
    q <- exp(lq)
    vp <- exp(lvp)

    cp <- central / vc
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - vmax * cp / (km + cp) + q / vp * peripheral1 - q / vc * central
    d/dt(peripheral1) <- q / vc * central - q / vp * peripheral1
    Cc <- cp

    # ---- Friberg platelet layer (Supp Table 6) ----
    rbase <- exp(lrbase + etalrbase)
    mtt <- exp(lmtt + etalmtt)
    pow_feedback <- exp(lpow_feedback)
    ic50 <- exp(lic50 + etalic50)
    emax <- exp(limax + etalimax)

    # MTT = 4 / ktr; kprol = kcirc = ktr (Supp Table 6).
    ktr <- 4 / mtt
    # Sigmoidal inhibition of proliferation by plasma linezolid.
    edrug <- emax * cp^hill / (ic50^hill + cp^hill)

    d/dt(prol) <- ktr * prol * (1 - edrug) * (rbase / circ)^pow_feedback - ktr * prol
    d/dt(transit1) <- ktr * prol - ktr * transit1
    d/dt(transit2) <- ktr * transit1 - ktr * transit2
    d/dt(transit3) <- ktr * transit2 - ktr * transit3
    d/dt(circ) <- ktr * transit3 - ktr * circ

    prol(0) <- rbase
    transit1(0) <- rbase
    transit2(0) <- rbase
    transit3(0) <- rbase
    circ(0) <- rbase

    circ ~ prop(propSd)
  })
}
