Jakob_2025_GRM01_monkey <- function() {
  description <- paste(
    "Preclinical (cynomolgus monkey). One-compartment oral PK and indirect-response",
    "plasma cortisol suppression PD model for the selective glucocorticoid receptor",
    "modulator GRM-01 in male cynomolgus monkeys (Macaca fascicularis; n = 6, single",
    "nasogastric doses of 1 and 10 mg/kg; Jakob 2025, Table 3 and Figure 4). Oral",
    "absorption (Ka) feeds a weight-normalized central compartment (V/f, CL/f) whose",
    "total plasma GRM-01 concentration (Cc, nmol/L) inhibits the zero-order cortisol",
    "production rate (Kin) via a simple inhibitory Emax (Imax, IC50) model with",
    "first-order cortisol elimination (Kout). Fitted in Phoenix NLME v8.1; only",
    "typical-value structural parameters (with SE and RSE) are published, with no",
    "between-subject variability or residual error estimates reported (residual SDs",
    "are fixed at 0 placeholders). Doses are supplied in nmol/kg into depot so",
    "central/vc directly yields nmol/L (= nM), matching the reported IC50 of 211 nmol/L."
  )
  reference <- paste(
    "Jakob F, Hennen S, Gautrois M, Khalil F, Lockhart A. Novel selective",
    "glucocorticoid receptor modulator GRM-01 demonstrates dissociation of",
    "anti-inflammatory effects from adverse effects on glucose and bone metabolism.",
    "Front Pharmacol. 2025;16:1542351. doi:10.3389/fphar.2025.1542351.",
    "PMID:40110125. PMCID:PMC11920646."
  )
  vignette <- "Jakob_2025_GRM01_monkey"
  units <- list(
    time = "h",
    dosing = "nmol/kg",
    concentration = "nmol/L",
    dosing_notes = paste(
      "Amounts in depot and central are carried in nmol/kg and apparent volume V/f in",
      "L/kg (Table 3), so Cc = central / vc is in nmol/L (= nM), directly matching",
      "tv IC50 = 211 nmol/L without embedding an unprinted molecular weight in the",
      "model equations. Jakob 2025 does not explicitly print the molecular weight of",
      "GRM-01; the individual intravenous dog CL and AUC values in Table 4 imply",
      "MW ~= 476.2 g/mol (Dog 1: 476.6 g/mol; Dog 2: 475.9 g/mol), under which the",
      "studied oral doses of 1 and 10 mg/kg correspond to approximately 2100 and",
      "21000 nmol/kg (2.10 and 21.0 umol/kg). The secondary PD output `cortisol` is",
      "plasma cortisol concentration in ng/mL (baseline Kin / Kout = 174.7 ng/mL)."
    )
  )

  covariateData <- list()

  compartmentData <- list(
    depot = list(
      analyte = "GRM-01",
      units = "nmol/kg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "GRM-01",
      units = "nmol/kg",
      specimen = "plasma",
      verified = TRUE
    ),
    effect = list(
      analyte = "cortisol",
      units = "ng/mL",
      specimen = "plasma",
      verified = TRUE
    )
  )

  population <- list(
    species = "cynomolgus monkey (Macaca fascicularis)",
    n_subjects = 6L,
    n_studies = 1L,
    weight_range = "4.6-5.6 kg",
    sex_female_pct = 0,
    disease_state = "Healthy male cynomolgus monkeys",
    dose_range = "Single nasogastric oral dose of 1 mg/kg (n = 3) or 10 mg/kg (n = 3) as a homogeneous suspension in 1% HPMC / 0.5% Tween 80 in water (5 mL/kg)",
    regions = "Shanghai, China (DMPK Group, ChemPartner Co., Ltd.; animals from Hainan Jingang Biotechnology Co. Ltd.)",
    notes = paste(
      "Exploratory non-blinded single-dose PK/PD study (Methods, 'Effect of GRM-01 on",
      "plasma cortisol levels in cynomolgus monkeys'; Supplement Section 1.2.2.1).",
      "Animals were fasted overnight prior to dosing and fed 4 h post-dose. Blood",
      "samples were collected at -96 and -48 h pre-dose (baseline cortisol) and at",
      "0, 0.25, 0.5, 1, 2, 4, 8, 12, 24, 48, 96, 144, 192, 240, 288, 336, 384, 432,",
      "and 480 h post-dose; GRM-01 and plasma cortisol were assayed by LC-MS/MS.",
      "Fraction unbound in cynomolgus monkey plasma fu = 0.0488 (Table 3 footnote)."
    )
  )

  ini({
    # PK structural parameters -- 1-compartment oral model (Jakob 2025 Table 3)
    lka <- log(0.329); label("First-order oral absorption rate constant Ka (1/h)") # Table 3: tv Ka = 0.329 +/- 0.069 1/h (RSE 21%)
    lvc <- log(5.43); label("Apparent oral volume of distribution V/f (L/kg)") # Table 3: tv V/f = 5.43 +/- 0.18 L/kg (RSE 3%)
    lcl <- log(0.0947); label("Apparent oral clearance CL/f (L/h/kg)") # Table 3: tv CL/f = 0.0947 +/- 0.0045 L/kg*h (RSE 5%)

    # PD structural parameters -- indirect response model inhibiting cortisol
    # production rate Kin via a simple inhibitory Emax model (Jakob 2025 Table 3)
    lkin <- log(33.2); label("Zero-order cortisol production rate constant Kin (ng/mL/h)") # Table 3: tv Kin = 33.2 +/- 6.8 ng/mL*h (RSE 21%)
    lkout <- log(0.190); label("First-order cortisol elimination rate constant Kout (1/h)") # Table 3: tv Kout = 0.190 +/- 0.037 1/h (RSE 20%)
    limax <- log(1.03); label("Maximum fractional drug-induced inhibition of cortisol production Imax (fraction)") # Table 3: tv Imax = 1.03 +/- 0.04 (RSE 4%); estimated slightly above 1 without upper bound
    lec50 <- log(211); label("Total plasma GRM-01 concentration for 50% inhibition of cortisol production IC50 (nmol/L)") # Table 3: tv IC50 = 211 +/- 81 nmol/L (RSE 38%); IC50,free = 10 +/- 3.8 nmol/L with fu = 0.0488

    # Inter-individual variability: individual fits are shown in Figure 4, but
    # no omega/IIV estimates are reported in Jakob 2025 or its supplement.

    # Residual error -- not reported in Jakob 2025; zero placeholders only
    propSd <- fixed(0); label("Proportional residual error on GRM-01 plasma concentration; not reported (fraction)") # Not reported in Jakob 2025; deterministic placeholder
    addSd_cortisol <- fixed(0); label("Additive residual error on plasma cortisol concentration; not reported (ng/mL)") # Not reported in Jakob 2025; deterministic placeholder
  })

  model({
    # 1. Individual structural parameters (typical values; no IIV reported)
    ka <- exp(lka)
    vc <- exp(lvc)
    cl <- exp(lcl)

    kin <- exp(lkin)
    kout <- exp(lkout)
    imax <- exp(limax)
    ec50 <- exp(lec50)

    # 2. Elimination micro-constant (1/h)
    kel <- cl / vc

    # 3. PK ODEs (amounts in nmol/kg, volumes in L/kg -> Cc in nmol/L)
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    Cc <- central / vc

    # 4. PD indirect-response ODE (IDR Model I: inhibition of Kin; ng/mL)
    # Guard against tiny negative integrator noise in the far tail of Cc
    cpos <- max(Cc, 0.0)
    effect(0) <- kin / kout
    d/dt(effect) <- kin * (1 - imax * cpos / (ec50 + cpos)) - kout * effect

    cortisol <- effect

    # 5. Observations and residual error (zero placeholders; not reported)
    Cc ~ prop(propSd)
    cortisol ~ add(addSd_cortisol)
  })
}
