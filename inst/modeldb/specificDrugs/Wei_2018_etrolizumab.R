Wei_2018_etrolizumab <- function() {
  description <- paste(
    "Two-compartment quasi-steady-state (QSS) target-mediated drug disposition",
    "(TMDD) population PK/PD model for etrolizumab (humanized anti-beta7 IgG1",
    "monoclonal antibody) in adult patients with moderately to severely active",
    "ulcerative colitis (Wei 2018): simultaneous description of free serum",
    "etrolizumab concentration after IV or SC administration and free",
    "circulating beta7 receptors on intestinal-homing CD4+ T lymphocytes",
    "(expressed as percent of predose baseline)."
  )
  reference <- paste(
    "Wei X, Gibiansky L, Wang Y, Fuh F, Erickson R, O'Byrne S, Tang MT.",
    "Pharmacokinetic and Pharmacodynamic Modeling of Serum Etrolizumab and",
    "Circulating beta7 Receptor Occupancy in Patients With Ulcerative Colitis.",
    "J Clin Pharmacol. 2018;58(3):386-398. doi:10.1002/jcph.1031"
  )
  vignette <- "Wei_2018_etrolizumab"
  dosing <- c("depot", "central")

  # Time in days; doses entered in mg (IV into central or SC into depot) and
  # converted to nmol inside model() using the nominal IgG1 molecular weight
  # (150,000 g/mol; not printed in Wei 2018). Drug compartments carry amounts in
  # nmol and volumes are in L, so molar drug concentration matches Kss and R0
  # (nmol/L = nM). Observed serum etrolizumab Cc is reported in ug/mL and
  # observed free circulating beta7 receptors (freeBeta7) in % of baseline.
  units <- list(
    time = "day",
    dosing = "mg",
    concentration = "ug/mL",
    concentration_freeBeta7 = "%"
  )

  # Issue #482: analyte, state units, and biological matrix confirmed against
  # Wei 2018 Methods ('Assays...', 'PK/PD Model', Equation 1, and Figure 2).
  # Note the mixed amount/concentration bases matching Equation 1: depot (A1),
  # central (A2), and peripheral1 (A3) carry drug amounts in nmol, whereas
  # total_target (Rtot) carries total beta7 receptor concentration in nmol/L.
  compartmentData <- list(
    depot = list(
      analyte = "etrolizumab",
      units = "nmol",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "total (free + beta7-bound) etrolizumab",
      units = "nmol",
      specimen = "serum",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "free etrolizumab",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    target_total = list(
      analyte = "total (free + etrolizumab-bound) beta7 receptors on circulating intestinal-homing CD4+ T lymphocytes",
      units = "nmol/L",
      specimen = "blood cell",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = 38L,
    n_studies = 1L,
    n_observations_pk = 609L,
    n_observations_pd = 448L,
    sex_female_pct = 26.3,
    disease_state = "Moderately to severely active ulcerative colitis (UC)",
    dose_range = paste(
      "Phase 1 SAD (n = 20 active): single IV 0.3, 1.0, 3.0, or 10 mg/kg or",
      "single SC 3.0 mg/kg. Phase 1 MD (n = 18 active; Q4W on study days 1,",
      "29, and 57): SC 0.5, 1.5, or 3.0 mg/kg or IV 4.0 mg/kg. External phase",
      "2 verification (EUCALYPTUS, N = 81 active): SC 100 mg at weeks 0, 4,",
      "and 8 (N = 40) or 420 mg at week 0 followed by 300 mg at weeks 2, 4,",
      "and 8 (N = 41)."
    ),
    regions = "15 centers in Canada, the United States, and Europe (United Kingdom, Belgium, The Netherlands, and Germany)",
    ada_positive_pct = 5.3,
    notes = paste(
      "Model developed from 38 etrolizumab-treated UC patients in phase 1",
      "study ABS4262g (NCT00694980; Rutgeerts et al. Gut 2013;62(8):1122-1130):",
      "20 active patients in SAD (75% male, i.e., 15 male / 5 female) and 18",
      "active patients in MD (72% male, i.e., 13 male / 5 female), giving",
      "26.3% female overall. Wei 2018 does not tabulate age or body-weight",
      "distributions from the phase 1 trial, and no covariate model was fitted.",
      "Anti-etrolizumab antibodies were detected in 2/38 (5.3%) drug-treated",
      "patients at low titers near the 1.30 titer-unit reporting limit with no",
      "apparent impact on PK. External model verification used phase 2 study",
      "ABS4986g (EUCALYPTUS, NCT01336465)."
    )
  )

  ini({
    # ---- Structural PK parameters (Wei 2018 Table 1; Results 'PK/PD Model Parameters') ----
    # Table 1 reports CL, CLd in mL/d and V2, V3 in mL; converted here to L/day
    # and L (matching the Results prose: CL = 0.303 L/day, V2 = 2.57 L) so that
    # central (nmol) / vc (L) is directly in nmol/L (= nM).
    lcl     <- log(0.303);  label("Nonspecific linear clearance CL (L/day)")               # Table 1: CL = 303 mL/d (10.9% RSE); Results prose: 0.303 L/day
    lvc     <- log(2.57);   label("Central volume of distribution V2 (L)")                 # Table 1: V2 = 2570 mL (8.79% RSE); Results prose: 2.57 L
    lq      <- log(0.543);  label("Intercompartmental distribution clearance CLd (L/day)") # Table 1: CLd = 543 mL/d (12.6% RSE)
    lvp     <- log(2.08);   label("Peripheral volume of distribution V3 (L)")              # Table 1: V3 = 2080 mL (4.78% RSE)
    lfdepot <- log(0.504);  label("Subcutaneous bioavailability F (fraction)")             # Table 1: F = 0.504 (15.0% RSE); Results prose: 50.4%
    lka     <- log(0.248);  label("First-order SC absorption rate constant ka (1/day)")    # Table 1: Ka = 0.248 1/d (6.25% RSE)

    # ---- QSS TMDD target binding and turnover parameters (Wei 2018 Table 1) ----
    lkss          <- log(0.240);  label("Quasi-steady-state constant Kss (nmol/L)")                 # Table 1: Kss = 0.240 nmol/L (7.38% RSE)
    lkdeg         <- log(0.144);  label("Free beta7 receptor degradation rate constant kdeg (1/day)") # Table 1: Kdeg = 0.144 1/d (11.5% RSE)
    lkint         <- log(0.0314); label("Drug-receptor complex internalization rate constant kint (1/day)") # Table 1: Kint = 0.0314 1/d (5.38% RSE)
    lrbase_target <- log(3.28);   label("Baseline free beta7 receptor concentration R0 (nmol/L)")   # Table 1: R0 = 3.28 nmol/L (5.61% RSE)

    # ---- Interindividual variability (Wei 2018 Table 1; log-normal diagonal) ----
    # Converted from reported %CV via omega^2 = log(1 + CV^2):
    #   CL:   61.7% -> log(1 + 0.617^2) = 0.32258
    #   V2:   57.9% -> log(1 + 0.579^2) = 0.28911
    #   Kint: 87.2% -> log(1 + 0.872^2) = 0.56553
    etalcl   ~ 0.32258  # Table 1: omega_CL = 61.7% (8.83% RSE); log(1 + 0.617^2)
    etalvc   ~ 0.28911  # Table 1: omega_V2 = 57.9% (4.46% RSE); log(1 + 0.579^2)
    etalkint ~ 0.56553  # Table 1: omega_Kint = 87.2% (13.0% RSE); log(1 + 0.872^2)

    # ---- Residual unexplained variability (Wei 2018 Table 1; Methods 'Statistical Model') ----
    propSd           <- 0.271; label("Proportional residual error on serum etrolizumab Cc (fraction)")             # Table 1: sigma_prop,PK = 27.1% (2.17% RSE)
    propSd_beta7_unbound <- 0.782; label("Proportional residual error on free circulating beta7 receptors (fraction)") # Table 1: sigma_prop,PD = 78.2% (10.5% RSE)
    addSd_beta7_unbound  <- 8.78;  label("Additive residual error on free circulating beta7 receptors (%)")            # Table 1: sigma_add,PD = 8.78 (5.73% RSE); %BL units
  })

  model({
    # ---- Physical unit-conversion constant (non-paper provenance) ----
    # Etrolizumab molecular weight is not printed in Wei 2018. The nominal
    # human IgG1 molecular weight of 150,000 g/mol (150 kDa) bridges mg doses
    # and ug/mL serum concentrations to the paper's nmol/L QSS TMDD equations.
    # Documented in the vignette Assumptions and deviations (with sensitivity
    # across 145-150 kDa).
    mw_etrolizumab <- 150000
    nmol_per_mg    <- 1e6 / mw_etrolizumab

    # ---- Individual PK/PD parameters ----
    cl           <- exp(lcl + etalcl)
    vc           <- exp(lvc + etalvc)
    q            <- exp(lq)
    vp           <- exp(lvp)
    fdepot       <- exp(lfdepot)
    ka           <- exp(lka)
    kss          <- exp(lkss)
    kdeg         <- exp(lkdeg)
    kint         <- exp(lkint + etalkint)
    rbase_target <- exp(lrbase_target)

    # Zero-order receptor synthesis rate holding baseline steady state
    # (Methods 'PK/PD Model': ksyn = kdeg * R0 = 0.472 nM/day typical)
    ksyn <- kdeg * rbase_target

    # ---- QSS TMDD algebraic free drug concentration (Equation 1) ----
    # ctot: total central etrolizumab concentration A2/V2 (nmol/L)
    # cf:   free central etrolizumab concentration Cf (nmol/L)
    Cc_total <- central / vc
    qss_disc <- Cc_total - target_total - kss
    Cc_unbound_nM <- 0.5 * (qss_disc + sqrt(qss_disc * qss_disc + 4 * kss * Cc_total))

    # ---- ODE system (Equation 1) ----
    d/dt(depot)        <- -ka * depot
    d/dt(central)      <-  ka * depot -
                           (cl + q) * Cc_unbound_nM +
                           (q / vp) * peripheral1 -
                           (target_total * kint * Cc_unbound_nM / (kss + Cc_unbound_nM)) * vc
    d/dt(peripheral1)  <-  q * Cc_unbound_nM - (q / vp) * peripheral1
    d/dt(target_total) <-  ksyn -
                           kdeg * target_total -
                           (kint - kdeg) * target_total * Cc_unbound_nM / (kss + Cc_unbound_nM)

    # Initial condition: baseline total beta7 receptor pool at steady state
    target_total(0) <- rbase_target

    # Route-specific dosing conversion from mg to nmol (and SC bioavailability F)
    f(depot)   <- fdepot * nmol_per_mg
    f(central) <- nmol_per_mg

    # ---- Observations and residual error (Methods 'PK/PD Model' & 'Statistical Model') ----
    # Cc:        free serum etrolizumab concentration (ug/mL = mg/L = nM * MW / 1e6)
    # freeBeta7: free circulating beta7 receptors expressed as % of predose baseline
    #            Rf (%BL) = 100 * (Rtot * Kss / (Kss + Cf)) / R0
    Cc        <- Cc_unbound_nM * mw_etrolizumab / 1e6
    beta7_unbound <- 100 * (target_total * kss / (kss + Cc_unbound_nM)) / rbase_target

    Cc        ~ prop(propSd)
    beta7_unbound ~ add(addSd_beta7_unbound) + prop(propSd_beta7_unbound)
  })
}
