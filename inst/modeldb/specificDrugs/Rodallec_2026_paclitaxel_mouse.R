Rodallec_2026_paclitaxel_mouse <- function() {
  description <- paste(
    "Preclinical (mouse; BALB/c PK and BALB/c nude MCF-7 breast xenograft PD).",
    "Joint two-compartment linear population PK and reduced-Gompertz / Simeoni",
    "tumor growth inhibition (TGI) model for intravenous paclitaxel (Ptx) and",
    "subcutaneous paclitaxel-polyacrylamide polymer prodrug (Ptx-PAAm) in mice",
    "(Rodallec 2026, Table S2 full-dataset retrained parameters). SC Ptx-PAAm is",
    "absorbed from depot with first-order rate kb and apparent bioavailability",
    "Ft = 36% into central free paclitaxel; IV Ptx doses directly into central.",
    "Free paclitaxel plasma concentration drives sigmoid Emax killing of",
    "proliferating tumor cells with acquired resistance after the first",
    "administration (Emax1 when CYCLE == 1, Emax2 when CYCLE >= 2) through three",
    "damaged-cell transit compartments (Simeoni model) coupled to reduced-Gompertz",
    "tumor growth from initial volume TV0 = 10 mm^3.",
    sep = " "
  )
  reference <- paste(
    "Rodallec A, Lee R, Cao J, Marolleau S, Nicolas J, Benzekry S.",
    "Model-Driven Optimization of Subcutaneous Polymer Prodrugs Achieves Cancer",
    "Remission in Mice. Adv Healthc Mater. 2026;15(19):e05872.",
    "doi:10.1002/adhm.202505872.",
    "Equations from Supporting Information Equation S1; final full-dataset",
    "parameters from Table S2; bioavailability, initial tumor volume, and PK",
    "residual error from Materials and Methods.",
    sep = " "
  )
  vignette <- "Rodallec_2026_paclitaxel_mouse"
  units <- list(time = "h", dosing = "ug", concentration = "ug/mL")
  dosing <- c("depot", "central")

  covariateData <- list(
    CYCLE = list(
      description = "Treatment administration (cure) counter: 1 = first administration, >= 2 = subsequent administrations",
      units = "(count)",
      type = "count",
      notes = paste(
        "Time-varying per dosing interval. Equation S1 switches drug potency from Emax1 ('If treatment cure = 1') to Emax2 ('Else') to capture reduced antitumor sensitivity after the initial administration. Set CYCLE = 1 before and during the first administration interval and CYCLE >= 2 from the second administration onward.",
        "Reference as the source reports it: n/a -- piecewise indicator CYCLE == 1 (uses Emax1) versus CYCLE >= 2 (uses Emax2)."
      ),
      source_name = "treatment cure"
    )
  )

  paper_specific_parameters <- c("lemax1", "lemax2", "llog_capacity_ratio")

  compartmentData <- list(
    depot = list(
      analyte = "paclitaxel (Ptx-PAAm polymer prodrug, Aab)",
      units = "ug",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "paclitaxel (free drug, A1)",
      units = "ug",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "paclitaxel (free drug, A2)",
      units = "ug",
      specimen = "tissue",
      verified = TRUE
    ),
    cycling_cells = list(
      analyte = "proliferating tumor cells (TV)",
      units = "mm^3",
      specimen = "tumor",
      verified = TRUE
    ),
    damaged_cells1 = list(
      analyte = "drug-damaged tumor cells, transit stage 1 (TV1)",
      units = "mm^3",
      specimen = "tumor",
      verified = TRUE
    ),
    damaged_cells2 = list(
      analyte = "drug-damaged tumor cells, transit stage 2 (TV2)",
      units = "mm^3",
      specimen = "tumor",
      verified = TRUE
    ),
    damaged_cells3 = list(
      analyte = "drug-damaged tumor cells, transit stage 3 (TV3)",
      units = "mm^3",
      specimen = "tumor",
      verified = TRUE
    )
  )

  population <- list(
    species = "mouse (female BALB/c OlaHsd for PK; female BALB/c nude with MCF-7 xenograft for PD)",
    n_subjects = 124L,
    n_studies = 2L,
    age_range = "6-8 weeks",
    weight_median = "22 g",
    sex_female_pct = 100,
    disease_state = "Subcutaneous MCF-7 human breast cancer xenograft (PD); tumor-free BALB/c mice (PK)",
    dose_range = "PK: 7 mg/kg IV Ptx or SC Ptx-PAAm (~154 ug in a 22 g mouse); PD calibration: SC PAAm 60 mg/kg eq. control, IV Ptx 15 mg/kg Q7Dx3, SC Ptx-PAAm 15 and 60 mg/kg Q7Dx3; prospective validation: 180-540 mg/kg total SC Ptx-PAAm over 21 days",
    regions = "France (Marseille, Orsay, and Dijon)",
    notes = paste(
      "Model development used two in vivo cohorts (Materials and Methods, Data",
      "for Model Development): (1) 72 seven-week-old female BALB/c OlaHsd mice",
      "(~22 g) in a destructive-sampling PK study (0.25-72 h, LLOQ 0.005 ug/mL);",
      "and (2) 52 six- to eight-week-old female BALB/c nude mice inoculated with",
      "10^7 MCF-7 cells (36 mice across 4 arms of 9 shown in Figure S2; Q7Dx3",
      "starting Day 17). A third prospective validation study of 70 female BALB/c",
      "nude mice (7 arms x 10 mice, Table 1) confirmed the in silico schedules.",
      sep = " "
    )
  )

  ini({
    # Pharmacokinetic parameters -- Table S2 (identical to Table S1)
    lvc <- log(10.73); label("Central volume of distribution V1 (mL)") # Table S2: V1 = 10.73 mL (RSE 5.82%)
    lk12 <- log(0.65); label("Central-to-peripheral distribution rate constant k12 (1/h)") # Table S2: k12 = 0.65 h^-1 (RSE 12.8%)
    lk21 <- log(0.51); label("Peripheral-to-central distribution rate constant k21 (1/h)") # Table S2: k21 = 0.51 h^-1 (RSE 0.0852%)
    lkel <- log(2.76); label("Elimination rate constant ke (1/h)") # Table S2: ke = 2.76 h^-1 (RSE 0.134%)
    lka <- log(0.047); label("Subcutaneous absorption and release rate constant kb (1/h)") # Table S2: kb = 0.047 h^-1 (RSE 13.5%)
    lfdepot <- fixed(log(0.36)); label("Apparent subcutaneous bioavailability Ft (fraction)") # Materials and Methods: estimated logit-normal then set to 36%

    # Pharmacodynamic parameters -- Table S2 (full-dataset retrained model) and Materials and Methods
    lrbase <- fixed(log(10)); label("Initial tumor volume at inoculation TV0 (mm^3)") # Materials and Methods & Table S3: TV0 = 10 mm^3 (10^7 cells at t = 0)
    llog_capacity_ratio <- log(7.17); label("Reduced-Gompertz population growth parameter gamma (unitless)") # Table S2: gamma = 7.17 (RSE 5.25%)
    lkdecay_growth <- log(0.0013); label("Reduced-Gompertz exponential growth-deceleration rate beta (1/h)") # Table S2: beta = 0.0013 h^-1 (RSE 10.3%)
    lktr <- log(0.05); label("Damaged-cell transit rate constant ktran (1/h)") # Table S2: ktran = 0.05 h^-1 (RSE 0.402%)
    lemax1 <- log(15.48); label("Maximum drug-kill rate for first administration Emax1 (1/h)") # Table S2: Emax1 = 15.48 h^-1 (RSE 40.1%)
    lemax2 <- log(13.8); label("Maximum drug-kill rate for subsequent administrations Emax2 (1/h)") # Table S2: Emax2 = 13.8 h^-1 (RSE 3.51%)
    lec50 <- log(462.7); label("Free paclitaxel concentration at half-maximal kill EC50 (ug/mL)") # Table S2: EC50 = 462.7 ug/mL (RSE 1.16%)

    # Inter-animal variability -- Table S2 (Monolix Omega is SD on log scale; variance = Omega^2)
    etalvc ~ 0.0676 # Table S2 'Omega_v1' = 0.26 (RSE 19.4%); variance = 0.26^2 = 0.0676
    etalk12 ~ 0.0441 # Table S2 'Omega_k12' = 0.21 (RSE 37%); variance = 0.21^2 = 0.0441
    etalka ~ 0.3249 # Table S2 'Omega_kb' = 0.57 (RSE 19.9%); variance = 0.57^2 = 0.3249
    etalkdecay_growth ~ 0.0196 # Table S2 'Omega_beta' = 0.14 (RSE 24.5%); variance = 0.14^2 = 0.0196
    etalemax1 ~ 1.5129 # Table S2 'Omega_Emax1' = 1.23 (RSE 25.4%); variance = 1.23^2 = 1.5129

    # Residual error -- Materials and Methods (PK set to 10%; PD Combined 2 magnitudes not reported)
    propSd <- fixed(0.10); label("Proportional residual SD on free paclitaxel concentration (fraction)") # Materials and Methods: proportional error SD manually tested and set to 10%
    addSd_tumor_vol <- fixed(0); label("Additive residual SD on tumor volume; not reported (mm^3)") # Materials and Methods: Monolix Combined 2 error model; parameter a not reported
    propSd_tumor_vol <- fixed(0); label("Proportional residual SD on tumor volume; not reported (fraction)") # Materials and Methods: Monolix Combined 2 error model; parameter b not reported
  })

  model({
    # 1. Individual pharmacokinetic parameters
    vc <- exp(lvc + etalvc)
    k12 <- exp(lk12 + etalk12)
    k21 <- exp(lk21)
    kel <- exp(lkel)
    ka <- exp(lka + etalka)
    fdepot <- exp(lfdepot)

    # 2. Individual pharmacodynamic parameters
    rbase <- exp(lrbase)
    log_capacity_ratio <- exp(llog_capacity_ratio)
    kdecay_growth <- exp(lkdecay_growth + etalkdecay_growth)
    ktr <- exp(lktr)
    emax1 <- exp(lemax1 + etalemax1)
    emax2 <- exp(lemax2)
    ec50 <- exp(lec50)

    # 3. Pharmacokinetic ODEs (Equation S1; SC Ptx-PAAm into depot, IV Ptx into central)
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    f(depot) <- fdepot

    # Free paclitaxel plasma concentration (ug/mL)
    Cc <- central / vc

    # 4. Sigmoid Emax drug effect with acquired resistance after first administration (Equation S1)
    emax_cur <- emax2
    if (CYCLE == 1) {
      emax_cur <- emax1
    }
    eff <- emax_cur * max(Cc, 0) / (ec50 + max(Cc, 0))

    # 5. Reduced-Gompertz tumor growth and Simeoni 3-stage damaged-cell transit (Equation S1)
    tv_pos <- max(cycling_cells, 1e-12)
    growth <- kdecay_growth * (log_capacity_ratio - log(tv_pos / rbase)) * cycling_cells
    if (cycling_cells <= 0) {
      growth <- 0
    }
    d/dt(cycling_cells) <- growth - eff * max(cycling_cells, 0)
    cycling_cells(0) <- rbase
    d/dt(damaged_cells1) <- eff * max(cycling_cells, 0) - ktr * damaged_cells1
    d/dt(damaged_cells2) <- ktr * (damaged_cells1 - damaged_cells2)
    d/dt(damaged_cells3) <- ktr * (damaged_cells2 - damaged_cells3)

    # 6. Observations and residual error (Monolix proportional PK; Combined 2 PD)
    tumor_vol <- cycling_cells + damaged_cells1 + damaged_cells2 + damaged_cells3
    Cc ~ prop(propSd)
    tumor_vol ~ add(addSd_tumor_vol) + prop(propSd_tumor_vol)
  })
}
