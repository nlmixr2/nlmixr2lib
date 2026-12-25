Gardiner_2018_flucloxacillin <- function() {
  description <- "One-compartment oral population PK model for unbound (free) plasma flucloxacillin in healthy adult volunteers under fasting and fed (high-fat high-calorie breakfast) conditions, with first-order absorption, absorption lag time (Tlag), and elimination rate constant (kel) parameterization (Gardiner 2018)."
  reference <- "Gardiner SJ, Drennan PG, Begg R, Zhang M, Green JK, Isenman HL, Everts RJ, Chambers ST, Begg EJ. In healthy volunteers, taking flucloxacillin with food does not compromise effective plasma concentrations in most circumstances. PLoS ONE. 2018;13(7):e0199370. doi:10.1371/journal.pone.0199370. PMID:30001392. PMCID:PMC6042703."
  vignette <- "Gardiner_2018_flucloxacillin"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  covariateData <- list(
    FED_HIGHFAT = list(
      description        = "High-fat high-calorie meal at dosing indicator (1 = FDA-standard high-fat breakfast, 0 = fasting)",
      units              = "(binary)",
      type               = "binary",
      reference_category = "0 (fasting; >=8 h overnight fast, water only until 2 h post-dose)",
      notes              = "Standardized FDA-compliant high-fat high-calorie breakfast (~968 kcal: croissants 75 g, streaky bacon 50 g, cheddar cheese 50 g; 38 g protein, 65 g fat, 58 g carbohydrate) ingested within 30 min prior to dosing (Methods; S5 Study protocol). Shifts all four structural parameters log-additively in the simultaneous fed/fasting Monolix model (Table 2: Tlag 0.19 -> 0.35 h, ka 3.6 -> 0.74 1/h, V/F 670 -> 822 L, kel 0.53 -> 0.55 1/h).",
      source_name        = "Fed/Fasting"
    )
  )

  compartmentData <- list(
    depot = list(
      analyte  = "flucloxacillin",
      units    = "mg",
      specimen = "administration site",
      verified = TRUE,
      notes    = "Oral dosing compartment (2 x 500 mg capsules = 1000 mg flucloxacillin administered with 240 mL tap water); first-order absorption with lag time Tlag."
    ),
    central = list(
      analyte  = "flucloxacillin (unbound)",
      units    = "mg",
      specimen = "plasma",
      verified = TRUE,
      notes    = "Apparent oral amount scaled by apparent unbound volume of distribution V/F (670 L fasting, 822 L fed) so Cc = central / vc equals unbound (free) plasma flucloxacillin concentration in mg/L (Methods; Table 2). Measured mean plasma protein binding was 96.3% (95% CI 95.5-97.0%), unchanged between fed and fasting states (Results)."
    )
  )

  population <- list(
    species        = "human",
    n_subjects     = 12L,
    n_studies      = 1L,
    age_mean       = "26 years",
    age_range      = "21-38 years",
    weight_mean    = "74 kg",
    weight_range   = "54-96 kg",
    height_mean    = "176 cm",
    height_range   = "155-193 cm",
    sex_female_pct = 41.7,
    disease_state  = "healthy non-smoking adult volunteers",
    renal_function = "normal renal function (eGFR >= 80 mL/min/1.73 m^2 at screening)",
    dose_range     = "1000 mg oral single dose (2 x 500 mg Staphlex capsules), two-way crossover (fed vs fasting, 7-day washout)",
    regions        = "New Zealand (Christchurch Hospital, Christchurch)",
    notes          = "Prospective, open-label, randomized two-way crossover trial (ACTRN12617001046392); 5 female and 7 male volunteers; all 12 completed both fed and fasting occasions (Results, Fig 1). Race/ethnicity not reported. Plasma sampled at 0, 0.5, 1, 1.5, 2, 2.5, 3, 4, 6, 8, 10, and 12 h post-dose (S1 Dataset and S5 Study protocol; Methods prose omits 2.5 and 10 h)."
  )

  ini({
    # Structural parameters -- fasting reference state (FED_HIGHFAT = 0)
    # Table 2 reports population means (and 95% variability intervals) for free
    # flucloxacillin concentrations modelled simultaneously in Monolix.
    ltlag <- log(0.19); label("Absorption lag time, fasting reference (h)")                               # Table 2: Fasting Tlag = 0.19 h (95% interval 0.08-0.45)
    lka   <- log(3.6);  label("First-order absorption rate constant, fasting reference (1/h)")            # Table 2: Fasting ka = 3.6 h^-1 (95% interval 0.71-18.2)
    lvc   <- log(670);  label("Apparent oral volume of distribution of free drug, fasting reference (L)") # Table 2: Fasting V/F = 670 L (95% interval 341-1317)
    lkel  <- log(0.53); label("First-order elimination rate constant, fasting reference (1/h)")           # Table 2: Fasting kel = 0.53 h^-1 (95% interval 0.34-0.83)

    # High-fat high-calorie meal effects (FED_HIGHFAT = 1 vs 0), log-additive shifts
    e_fed_highfat_tlag <- log(0.35 / 0.19); label("Log-scale shift in Tlag with high-fat meal (unitless)") # Table 2: Fed Tlag = 0.35 h vs Fasting 0.19 h (1.84-fold)
    e_fed_highfat_ka   <- log(0.74 / 3.6);  label("Log-scale shift in ka with high-fat meal (unitless)")   # Table 2: Fed ka = 0.74 h^-1 vs Fasting 3.6 h^-1 (0.206-fold)
    e_fed_highfat_vc   <- log(822 / 670);   label("Log-scale shift in V/F with high-fat meal (unitless)")  # Table 2: Fed V/F = 822 L vs Fasting 670 L (1.23-fold; reflects ~19% lower F)
    e_fed_highfat_kel  <- log(0.55 / 0.53); label("Log-scale shift in kel with high-fat meal (unitless)")  # Table 2: Fed kel = 0.55 h^-1 vs Fasting 0.53 h^-1 (1.04-fold)

    # Combined inter-individual + inter-occasion variability (IIV + IOV).
    # Results state: 'The 95% CIs include both inter-individual and inter-occasion
    # variability.' Separate IIV/IOV components and off-diagonal correlations are
    # not reported. Each total log-normal SD is recovered from Table 2's symmetric
    # log-scale 95% intervals as sigma_total = mean(log(upper / lower)) / (2 * 1.96)
    # across the fed and fasting rows (both rows agree to <= 0.004 in SD).
    etaltlag ~ 0.1910  # Table 2 95% intervals (Fed 0.15-0.82, Fasting 0.08-0.45): sigma_total = 0.437, var = 0.1910 (45.9% CV)
    etalka   ~ 0.6823  # Table 2 95% intervals (Fed 0.15-3.8, Fasting 0.71-18.2): sigma_total = 0.826, var = 0.6823 (98.9% CV)
    etalvc   ~ 0.1190  # Table 2 95% intervals (Fed 418-1617, Fasting 341-1317): sigma_total = 0.345, var = 0.1190 (35.6% CV)
    etalkel  ~ 0.05154 # Table 2 95% intervals (Fed 0.35-0.85, Fasting 0.34-0.83): sigma_total = 0.227, var = 0.05154 (23.0% CV)

    # Residual error: Methods ('Modelling') state 'Proportional error was assumed',
    # but no numeric estimate of the proportional error SD is reported in the article
    # or supplements; encoded as zero rather than invented.
    propSd <- fixed(0); label("Proportional residual SD; not reported in the source (fraction)") # Methods ('Modelling'): proportional error assumed, value not published
  })

  model({
    # 1. Individual parameters (simultaneous fed/fasting model, Table 2)
    tlag <- exp(ltlag + e_fed_highfat_tlag * FED_HIGHFAT + etaltlag)
    ka   <- exp(lka   + e_fed_highfat_ka   * FED_HIGHFAT + etalka)
    vc   <- exp(lvc   + e_fed_highfat_vc   * FED_HIGHFAT + etalvc)
    kel  <- exp(lkel  + e_fed_highfat_kel  * FED_HIGHFAT + etalkel)

    # 2. ODE system (one-compartment first-order absorption with Tlag)
    d/dt(depot)   <- -ka * depot
    d/dt(central) <-  ka * depot - kel * central

    # 3. Absorption lag time
    alag(depot) <- tlag

    # 4. Observation (unbound/free plasma flucloxacillin concentration, mg/L) and error
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
