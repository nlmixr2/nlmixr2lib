Igarashi_2023_aztreonam_mouse <- function() {
  description <- paste(
    "Preclinical (mouse). Two-compartment pharmacokinetic model for the",
    "monobactam antibiotic aztreonam in neutropenic male ICR mice after",
    "subcutaneous dosing, with first-order absorption, central-peripheral",
    "distribution and linear elimination (Igarashi 2023). Single subcutaneous",
    "doses of 20, 50, 100, 200 and 400 mg/kg were evaluated with destructive",
    "cardiac-puncture sampling (n = 3 mice per timepoint from 5 to 300 min),",
    "and free plasma concentrations were fitted in Phoenix WinNonlin v8.0.",
    "Because Table S2 reports arithmetic means across fits whose",
    "micro-constant product ke * V1/F (1.91 L/h/kg) exceeds reported CLtot/F",
    "(1.35 L/h/kg) by 41%, the model encodes CLtot/F, V1/F, ka, k12 and k21",
    "directly (kel = cl / vc) to preserve total exposure (Figure S2 AUC) and",
    "the reported 0.20 h half-life. Cu is the directly fitted free plasma",
    "concentration and Cc = Cu / fu recovers total plasma concentration using",
    "the measured 57.09% murine plasma protein binding (fu = 0.4291; 57.1%",
    "in text). Companion of Igarashi_2023_nacubactam_mouse. No",
    "between-subject variability or residual error model was reported, so no",
    "etas are declared and propSd is fixed(0).",
    sep = " "
  )
  reference <- paste(
    "Igarashi Y, Takemura W, Liu X, Kojima N, Morita T, Chuang VTG, Enoki Y,",
    "Taguchi K, Matsumoto K. Development of an optimized and practical",
    "pharmacokinetics/pharmacodynamics analysis method for",
    "aztreonam/nacubactam against carbapenemase-producing K. pneumoniae.",
    "J Antimicrob Chemother. 2023;78(4):991-999. doi:10.1093/jac/dkad033.",
    "PMID: 36775998. PMCID: PMC10068424. PK parameters from Supplementary",
    "Table S2; plasma protein binding from Results ('PK analysis') and",
    "Supplementary Table S3; concentration-time profiles and exposure",
    "linearity from Figure 3b and Supplementary Figure S2.",
    sep = " "
  )
  vignette <- "Igarashi_2023_aztreonam_nacubactam_mouse"
  units <- list(time = "h", dosing = "mg/kg", concentration = "mg/L")

  covariateData <- list()

  compartmentData <- list(
    depot = list(
      analyte = "aztreonam",
      units = "mg/kg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "aztreonam",
      units = "mg/kg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "aztreonam",
      units = "mg/kg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  population <- list(
    species = "mouse (ICR, male, 5 weeks old, neutropenic)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    age_range = "5 weeks at experiment (after 1-week acclimatization)",
    sex_female_pct = 0,
    disease_state = paste(
      "Neutropenic mice rendered neutropenic with intraperitoneal",
      "cyclophosphamide (150 mg/kg 4 days before and 100 mg/kg 1 day before",
      "experiment). Companion PD studies used a neutropenic murine thigh",
      "infection model inoculated with carbapenemase-producing Klebsiella",
      "pneumoniae (ATCC BAA-2473 NDM-1, MSC 21664 IMP-6/CTX-M-2, MSC 21444",
      "OXA-48).",
      sep = " "
    ),
    dose_range = paste(
      "PK: single subcutaneous doses of 20, 50, 100, 200 and 400 mg/kg",
      "(Figure 3b, Figure S2). PD: 0, 1200, 2400 and 4800 mg/kg/day",
      "subcutaneously q2h over 24 h (100, 200 and 400 mg/kg per dose) with",
      "nacubactam.",
      sep = " "
    ),
    regions = "Japan (Keio University, Tokyo)",
    notes = paste(
      "Methods ('Animals', 'PK analysis', 'LC-MS/MS analysis'): destructive",
      "cardiac-puncture plasma sampling at 5, 15, 30, 60, 120, 240 and 300 min",
      "after subcutaneous dosing (n = 3 per timepoint). Total mouse count for",
      "the PK study is not stated explicitly (5 dose levels x 7 timepoints x",
      "n = 3 = 105 observations). Plasma assayed by LC-MS/MS (10-2500 ng/mL",
      "quantitative range, Table S1); mouse plasma protein binding by",
      "ultrafiltration averaged 57.09% across 1, 10 and 400 mg/L (Table S3;",
      "rounded to 57.1% in Results). No covariates were assessed.",
      sep = " "
    )
  )

  ini({
    # Structural PK parameters from Supplementary Table S2 (row 'Aztreonam'),
    # fitted to free plasma concentrations in Phoenix WinNonlin v8.0.
    # Table S2 also reports mean (SD) ke = 4.77 (3.04) 1/h, V2/F = 0.43 (0.54)
    # L/kg and t1/2 = 0.20 (0.10) h. Here kel is derived as cl / vc = 3.375 1/h
    # (implied distribution-phase t1/2 = ln(2)/kel = 0.205 h) and peripheral
    # distribution follows k12 and k21 (implied V2/F = vc * k12 / k21 = 0.08
    # L/kg), preserving CLtot/F and Figure S2 AUC.
    lka <- log(6.00)
    label("First-order absorption rate constant from subcutaneous depot (1/h)") # Table S2, row 'Aztreonam', ka = 6.00 (SD 2.61) h-1

    lcl <- log(1.35)
    label("Apparent unbound total clearance CLtot/F (L/h/kg)") # Table S2, row 'Aztreonam', CLtot/F = 1.35 (SD 0.18) L/h/kg

    lvc <- log(0.40)
    label("Apparent unbound central volume of distribution V1/F (L/kg)") # Table S2, row 'Aztreonam', V1/F = 0.40 (SD 0.21) L/kg

    lk12 <- log(0.05)
    label("Central-to-peripheral distribution rate constant k12 (1/h)") # Table S2, row 'Aztreonam', k12 = 0.05 (SD 0.04) h-1

    lk21 <- log(0.25)
    label("Peripheral-to-central distribution rate constant k21 (1/h)") # Table S2, row 'Aztreonam', k21 = 0.25 (SD 0.30) h-1

    fu <- fixed(0.4291)
    label("Unbound fraction of aztreonam in mouse plasma (unitless)") # Table S3: mean protein binding 57.09% (60.45%, 65.01%, 45.80% at 1, 10, 400 mg/L; 57.1% in Results); fu = 1 - 0.5709

    # Residual error was not reported for the Phoenix WinNonlin compartmental
    # fits from destructive-sampling mean profiles.
    propSd <- fixed(0)
    label("Proportional residual error on total plasma concentration; not reported in source (fraction)") # Methods 'PK analysis': no error model reported
  })

  model({
    # 1. Structural PK parameters (no between-subject variability estimable
    #    from destructive-sampling naive-pooled profiles)
    ka <- exp(lka)
    cl <- exp(lcl)
    vc <- exp(lvc)
    k12 <- exp(lk12)
    k21 <- exp(lk21)

    # 2. Elimination micro-constant derived from apparent unbound CLtot/F and V1/F
    kel <- cl / vc

    # 3. Two-compartment ODE system with first-order subcutaneous absorption.
    #    Subcutaneous bioavailability F is absorbed into apparent CLtot/F and V1/F.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # 4. Observations. Table S2 was fitted to free plasma concentrations
    #    (Methods 'PK analysis'), so central / vc gives free concentration Cu
    #    directly; Cc = Cu / fu recovers total plasma concentration.
    Cc_unbound <- central / vc
    Cc <- Cc_unbound / fu
    Cc ~ prop(propSd)
  })
}
