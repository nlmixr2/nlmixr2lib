Kuiper_2020_fosfomycin <- function() {
  description <- "Two-compartment population PK model for oral and intravenous fosfomycin in adult patients receiving prophylactic treatment for recurrent Escherichia coli urinary tract infection (Kuiper 2020). Linear two-compartment serum disposition (CL, Vc, Q, Vp) is paired with a Savic (2007) Stirling-approximation transit-compartment oral absorption model (MTT, N, with absorption rate constant equal to ktr = (N + 1) / MTT) and absolute oral bioavailability F. Inter-individual variability is placed on CL, Vc, and F with combined proportional and additive residual error; no covariates were retained. Published parameters reproduce the paper's Figures 1a, 2, and S1 when doses are supplied on the fosfomycin disodium mass basis (3960 mg per 3 g fosfomycin free-acid dose)."
  reference <- "Kuiper SG, Dijkmans AC, Wilms EB, Kamerling IMC, Burggraaf J, Stevens J, van Nieuwkoop C. Pharmacokinetics of fosfomycin in patients with prophylactic treatment for recurrent Escherichia coli urinary tract infection. J Antimicrob Chemother. 2020;75(11):3278. doi:10.1093/jac/dkaa294"
  vignette <- "Kuiper_2020_fosfomycin"
  dosing <- c("depot", "central")
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    depot = list(
      analyte = "fosfomycin",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "fosfomycin",
      units = "mg",
      specimen = "serum",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "fosfomycin",
      units = "mg",
      specimen = "serum",
      verified = TRUE
    )
  )

  covariateData <- list()

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age at baseline",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened against empirical Bayes estimates (threshold Pearson r > 0.5) in Patients and methods ('Pharmacokinetic analysis') and not retained in the final model (Results: 'No covariates were identified that could explain variability').",
      source_name = "age"
    ),
    SEXF = list(
      description = "Sex (female indicator)",
      units = "(binary)",
      type = "categorical",
      reference_category = "0 (male)",
      notes = "Screened in covariate analysis and not retained in the final model (Results, 'Serum pharmacokinetics').",
      source_name = "sex"
    ),
    HT = list(
      description = "Height at baseline",
      units = "cm",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened in covariate analysis and not retained in the final model (Results, 'Serum pharmacokinetics').",
      source_name = "height"
    ),
    WT = list(
      description = "Body weight at baseline",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened in covariate analysis and not retained in the final model (Results, 'Serum pharmacokinetics'; Discussion notes limited sample size).",
      source_name = "weight"
    ),
    CREAT = list(
      description = "Serum creatinine concentration at baseline",
      units = "not stated",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened in covariate analysis and not retained in the final model (Results, 'Serum pharmacokinetics'; Discussion notes narrow renal-function range in the 12-patient cohort).",
      source_name = "serum creatinine"
    ),
    BMI = list(
      description = "Body mass index at baseline",
      units = "kg/m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened in covariate analysis and not retained in the final model (Results, 'Serum pharmacokinetics').",
      source_name = "BMI"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 12L,
    n_studies = 1L,
    age_range = "44-76 years",
    age_median = "66 years",
    weight_range = "57-97 kg",
    weight_median = "79.9 kg",
    height_range = "153-186 cm",
    height_median = "169.5 cm",
    bmi_range = "19.7-28.7 kg/m^2 (Table 1 Patient 10 is 19.7; Results prose reports 20.4-28.7)",
    bmi_median = "26.8 kg/m^2",
    sex_female_pct = 75,
    renal_function = "CKD-EPI eGFR median 83 mL/min/1.73 m^2 (range 63-103 mL/min/1.73 m^2); exclusion criterion eGFR < 30 mL/min/1.73 m^2",
    disease_state = "Adults with recurrent Escherichia coli urinary tract infection (rUTI) on stable prophylactic oral fosfomycin",
    dose_range = "3 g fosfomycin free acid orally every 72 h (5.63 g fosfomycin tromethamine, Monuril) for at least 14 days; optional equivalent 30 min IV infusion (3.96 g fosfomycin disodium, Fomicyt) in 9 of 12 patients",
    regions = "The Netherlands (single centre, Haga Teaching Hospital, The Hague)",
    notes = "Prospective open-label single-centre study (EudraCT 2018-000616-25; Table 1). Nine of 12 patients (3 men, 6 women) received both oral and IV fosfomycin. Serum samples were drawn pre-dose and at 30, 60, 90, 120, 180, 240, 300, and 360 min after oral dosing, and at 10, 20, 30, 60, 90, 120, 180, 240, 300, and 360 min after the 30 min IV infusion (LC-MS/MS, LLOQ 0.75 mg/L, ULOQ 375 mg/L). Race was also listed among candidate covariates in Methods but not tabulated in Table 1 and not retained. Urine fosfomycin concentrations were summarised descriptively (Figure 3) and were not included in the NONMEM 7.3 population PK model."
  )

  ini({
    # Structural PK parameters (Kuiper 2020 Table 2, 'Parameter estimate (RSE%)')
    lcl <- log(5.05); label("Clearance CL (L/h)") # Table 2: Clearance = 5.05 L/h (RSE 18.6%)
    lvc <- log(1.32); label("Central volume of distribution Vc (L)") # Table 2: Central volume of distribution = 1.32 L (RSE 16.3%)
    lq <- log(6.31); label("Intercompartmental clearance Q (L/h)") # Table 2: Intercompartmental clearance = 6.31 L/h (RSE 10.6%)
    lvp <- log(8.19); label("Peripheral volume of distribution Vp (L)") # Table 2: Peripheral volume of distribution = 8.19 L (RSE 7.7%)
    lfdepot <- log(0.18); label("Absolute oral bioavailability F (fraction)") # Table 2: Bioavailability = 18% (RSE 17.8%); Discussion 95% CI 11.5%-23.7%
    lmtt <- log(1.72); label("Mean transit time MTT (h)") # Table 2: Mean transit time = 1.72 h (RSE 5.16%)
    lntr <- log(0.60); label("Number of transit compartments N (unitless)") # Table 2: Number of transit compartments = 0.60 (RSE 29.6%)

    # Inter-individual variability (Kuiper 2020 Table 2, '%CV (shrinkage%)')
    # Log-normal variance conversion: omega^2 = log(CV^2 + 1)
    etalcl ~ 0.062998 # Table 2: Clearance IIV = 25.5% CV (shrinkage 17.8%), log(0.255^2 + 1) = 0.062998
    etalvc ~ 0.050245 # Table 2: Central volume IIV = 22.7% CV (shrinkage 16.9%), log(0.227^2 + 1) = 0.050245
    etalfdepot ~ 0.149802 # Table 2: Bioavailability IIV = 40.2% CV (shrinkage 3.61%), log(0.402^2 + 1) = 0.149802

    # Combined proportional + additive residual error (Kuiper 2020 Table 2)
    # Table 2 reports variances labelled omega^2; converted to SD = sqrt(variance)
    propSd <- 0.158114; label("Proportional residual error SD (fraction)") # Table 2: Proportional error variance = 0.025 (shrinkage 7.34%), sqrt(0.025) = 0.158114
    addSd <- 1.852026; label("Additive residual error SD (mg/L)") # Table 2: Additive error variance = 3.43 (shrinkage 7.44%), sqrt(3.43) = 1.852026
  })

  model({
    # 1. Individual parameters
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    q <- exp(lq)
    vp <- exp(lvp)
    fdepot <- exp(lfdepot + etalfdepot)
    mtt <- exp(lmtt)
    ntr <- exp(lntr)

    # 2. Micro-constants
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    ktr <- (ntr + 1) / mtt

    # 3. Savic (2007) Stirling-approximation transit-compartment absorption
    # Kuiper 2020 cites Savic et al. (2007, ref. 26) and reports MTT and N with
    # no separate ka (ka = ktr = (N + 1) / MTT). The NONMEM Stirling
    # approximation for N! (sqrt(2*pi) * N^(N + 0.5) * exp(-N)) is kept
    # explicitly rather than substituting rxode2::transit()'s exact lgamma(N+1):
    # at N = 0.60, Gamma(1.60) / Stirling(0.60) = 1.1394 (+13.9% input), and
    # retaining Stirling's denominator keeps F = 18% self-consistent with the
    # authors' published oral predictions in Figures 1a, 2, and S1.
    tad_dep <- tad(depot)
    podo_dep <- podo(depot)
    lfact_ntr <- 0.5 * log(2 * pi) + (ntr + 0.5) * log(ntr) - ntr
    transit_in <- ifelse(
      podo_dep > 0 & tad_dep > 0,
      podo_dep * fdepot * ktr * exp(ntr * log(ktr * tad_dep) - ktr * tad_dep - lfact_ntr),
      0
    )

    # 4. ODE system (oral doses enter depot via transit_in; IV infusions dose central)
    d/dt(depot) <- transit_in - ktr * depot
    d/dt(central) <- ktr * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # 5. Suppress ordinary bolus into depot so transit_in is the sole oral input
    f(depot) <- 0

    # 6. Observation and combined residual error
    Cc <- central / vc
    Cc ~ prop(propSd) + add(addSd)
  })
}
