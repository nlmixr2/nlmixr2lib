Seymour_1994_fluorouracil <- function() {
  description <- "One-compartment PK model for intravenous 5-fluorouracil (FUra) with parallel first-order and Michaelis-Menten elimination in adults with colorectal cancer receiving the de Gramont bolus + 22-h infusion FUra/leucovorin regimen with or without interferon alpha-2a (Seymour 1994). Individual fits in TopFit (Km fixed at 15 uM) summarised as arm means; volume scales linearly with body surface area, and interferon alpha shifts each parameter to the interferon-arm mean (no statistically significant difference)."
  reference <- "Seymour MT, Patel N, Johnston A, Joel SP, Slevin ML. Lack of effect of interferon alpha 2a upon fluorouracil pharmacokinetics. Br J Cancer. 1994;70(4):724-728. doi:10.1038/bjc.1994.383"
  vignette <- "Seymour_1994_fluorouracil"
  units <- list(time = "h", dosing = "mg", concentration = "umol/L")

  compartmentData <- list(
    central = list(
      analyte = "fluorouracil",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list(
    BSA = list(
      description = "Body surface area",
      units = "m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Seymour 1994 Methods (Pharmacokinetic analysis): 'parameters were calculated relative to body surface area'; Table II reports Vd in L/m^2. The volume is therefore Vd x BSA (linear, no exponent). Vmax is reported as a concentration rate (uM/h) and k10 as a rate constant, so neither scales with BSA. Arm medians 1.8 m^2 (range 1.2-2.1) and 1.7 m^2 (1.4-2.2) (Table I). The BSA formula is not stated.",
      source_name = "Surface area"
    ),
    CONMED_IFNALPHA = list(
      description = "Concomitant interferon alpha indicator (1 = FUra/LV/IFN-alpha arm, 0 = FUra/LV control arm)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 = no concomitant IFN-alpha (FUra/LV control arm)",
      notes = "Recombinant interferon alpha-2a 6 MU s.c. on alternate evenings throughout the 14-day cycle, started at least 2 weeks before the PK study, last injection 12-16 h before it (Seymour 1994 Treatment). The paper reports per-arm means of the individual estimates (Table II) and found no statistically significant difference (P = 0.58, 0.09, 0.15 for Vd, Vmax, k10). The cov_ifna_* effects are the log ratios of the two printed arm means, so CONMED_IFNALPHA = 1 reproduces the IFN-arm means exactly.",
      source_name = "FUra/LV/IFN arm"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 19L,
    n_studies = 1L,
    n_pk_profiles = "20 profiles (one patient studied twice); 18 profiles analysed after two outliers were excluded (9 per arm)",
    age_range = "23-71 years",
    age_median = "65 years (FUra/LV) and 54 years (FUra/LV/IFN-alpha)",
    bsa_range = "1.2-2.2 m^2",
    bsa_median = "1.8 m^2 (FUra/LV) and 1.7 m^2 (FUra/LV/IFN-alpha)",
    sex_female_pct = 36.8,
    disease_state = "Histologically proven advanced colorectal carcinoma not amenable to local treatment, no prior FUra, ECOG 0-2; 9 patients with hepatic dysfunction and 5 with renal dysfunction (creatinine clearance < 60 mL/min)",
    dose_range = "Leucovorin 200 mg/m^2 over 2 h, then FUra 400 mg/m^2 i.v. bolus over 5 min followed by FUra 400 mg/m^2 over 22 h, on days 1 and 2 of a 14-day cycle; PK on day 1 of the second or a later cycle",
    co_medication = "High-dose leucovorin in all patients; interferon alpha-2a 6 MU s.c. every 48 h in 9 patients (10 profiles)",
    regions = "United Kingdom (St Bartholomew's Hospital, London; MRC trial CR04)",
    notes = "Seymour 1994 Table I (patient characteristics) and Patients and methods. Male:female 7:3 (FUra/LV) and 5:4 (FUra/LV/IFN); 7 of 19 female. Fourteen plasma samples per profile from 0 to 22 h after the start of the bolus; FUra by reversed-phase HPLC (limit of detection 0.2 uM)."
  )

  ini({
    # Arm means of the individual TopFit estimates, FUra/LV control arm (Table II)
    lvc <- log(10.39); label("Volume of distribution per m^2 of body surface area, Vd (L/m^2)") # Table II 'Vd (l m-2)' FUra/LV control mean = 10.39 (s.d. 1.89)
    lvmax <- log(181.8); label("Maximum Michaelis-Menten elimination rate as a concentration rate, Vmax (umol/L/h)") # Table II 'Vmax (uM h-1)' FUra/LV control mean = 181.8 (s.d. 58.7)
    lkm <- fixed(log(15)); label("Michaelis-Menten constant, Km (umol/L)") # Michaelis constant section: 'a fixed Km of 15 uM was used for this study' (from Collins 1980)
    lkel <- log(4.352); label("First-order (linear) elimination rate constant, k10 (1/h)") # Table II 'k_linear (h-1)' FUra/LV control mean = 4.352 (s.d. 0.575)

    # Interferon alpha arm: log ratio of the FUra/LV/IFN-alpha arm mean to the control mean (Table II)
    cov_ifna_lvc <- log(10.00 / 10.39); label("Log ratio of the interferon-arm Vd to the control-arm Vd (unitless)") # Table II Vd IFN-alpha mean 10.00 vs control 10.39 (P = 0.58)
    cov_ifna_lvmax <- log(141.3 / 181.8); label("Log ratio of the interferon-arm Vmax to the control-arm Vmax (unitless)") # Table II Vmax IFN-alpha mean 141.3 vs control 181.8 (P = 0.09)
    cov_ifna_lkel <- log(3.961 / 4.352); label("Log ratio of the interferon-arm k10 to the control-arm k10 (unitless)") # Table II k_linear IFN-alpha mean 3.961 vs control 4.352 (P = 0.15)

    # Between-subject variability: log-normal variance log(1 + CV^2) from the control-arm
    # mean and s.d. of the individual estimates (Table II)
    etalvc ~ 0.03255 # Table II control Vd s.d. 1.89 / mean 10.39 = CV 18.2 percent
    etalvmax ~ 0.09917 # Table II control Vmax s.d. 58.7 / mean 181.8 = CV 32.3 percent
    etalkel ~ 0.01731 # Table II control k_linear s.d. 0.575 / mean 4.352 = CV 13.2 percent

    # Residual error: weighted least squares with weight 1/[FUra] (Methods); magnitude not reported
    propSd <- fixed(0); label("Proportional residual error; not reported in the source (fraction)") # Methods: 'Regression weighting was set at 1/[FUra]'; no residual SD reported
  })

  model({
    # 5-fluorouracil molecular weight (C4H3FN2O2), g/mol = mg/mmol
    mw <- 130.08

    vc <- exp(lvc + etalvc + cov_ifna_lvc * CONMED_IFNALPHA) * BSA
    vmax <- exp(lvmax + etalvmax + cov_ifna_lvmax * CONMED_IFNALPHA)
    km <- exp(lkm)
    kel <- exp(lkel + etalkel + cov_ifna_lkel * CONMED_IFNALPHA)

    # Figure 1 legend, model (c): dC/dt = -k10*C - Vmax*C/(Km + C) + k0 with C in uM.
    # The state is carried in mg, so the concentration-rate Vmax is multiplied by
    # vc (uM/h * L = umol/h) and by mw / 1000 (umol -> mg).
    Cc <- central / vc * 1000 / mw
    d/dt(central) <- -kel * central - vmax * Cc / (km + Cc) * vc * mw / 1000

    Cc ~ prop(propSd)
  })
}
