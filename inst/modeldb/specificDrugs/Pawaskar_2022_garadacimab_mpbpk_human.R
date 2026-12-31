Pawaskar_2022_garadacimab_mpbpk_human <- function() {
  description <- "Second-generation minimal physiologically-based PK (mPBPK; Cao 2013 two-tissue-group form) model with quasi-steady-state target-mediated drug disposition (TMDD) against FXII(a) for the anti-activated-factor-XII (anti-FXIIa) IgG4 monoclonal antibody garadacimab (CSL312), translated from the cynomolgus-monkey fit to a 70 kg adult human for first-in-human dose selection: human physiology, allometrically scaled CLp, ka and kint, human in-vitro binding kinetics, literature human FXII baseline and turnover, and a literature human aPTT baseline. Outputs total plasma garadacimab, FXIIa-mediated kallikrein activity (percent of baseline) and aPTT. A prospective projection, not a fit to human data. All volumes and flows are per kg body weight, so doses are entered per kg. Sister model file (the cynomolgus-monkey fit it was scaled from): modellib('Pawaskar_2022_garadacimab_mpbpk_cyno')."
  reference <- paste(
    "Pawaskar DK, Chen X, Glassman F, May F, Roberts A, Biondo M, McKenzie A,",
    "Nolte MW, Jusko WJ, Tortorici MA. Pharmacokinetic/pharmacodynamic",
    "modeling for dose selection for the first-in-human trial of the",
    "activated Factor XII inhibitor garadacimab (CSL312). Clin Transl Sci.",
    "2022;15(3):709-720. doi:10.1111/cts.13192. PMID 34811931. PMCID",
    "PMC8932701. Structural equations",
    "from the NONMEM control stream in the Supplementary Information;",
    "human parameter values from Table 2 and binding kinetics from Table S2.",
    sep = " "
  )
  vignette <- "Pawaskar_2022_garadacimab"
  units <- list(time = "h", dosing = "nmol/kg", concentration = "nmol/mL")

  # IV doses go straight into `plasma`; SC doses into `depot`. Declared
  # explicitly because the registry's automatic detection only recognises
  # `depot` / `central`.
  dosing <- c("plasma", "depot")

  paper_specific_parameters <- c("pow_kal_frac", "aptt_int", "aptt_slope", "vlymph")

  compartmentData <- list(
    plasma = list(
      analyte = "garadacimab (total: free + FXII(a)-bound)",
      units = "nmol/kg",
      specimen = "plasma",
      verified = TRUE
    ),
    tight = list(analyte = "free garadacimab", units = "nmol/kg", specimen = "tissue", verified = TRUE),
    leaky = list(analyte = "free garadacimab", units = "nmol/kg", specimen = "tissue", verified = TRUE),
    lymph = list(analyte = "free garadacimab", units = "nmol/kg", specimen = "lymph", verified = TRUE),
    target_total = list(
      analyte = "total FXII(a) (free + garadacimab-bound)",
      units = "nmol/mL",
      specimen = "plasma",
      verified = TRUE
    ),
    depot = list(analyte = "garadacimab", units = "nmol/kg", specimen = "administration site", verified = TRUE)
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    n_studies = 0,
    age_range = "adult",
    weight_range = "70 kg typical adult body weight assumed for the projection (Pawaskar 2022 Methods, Model prediction in humans)",
    sex_female_pct = NA_real_,
    race_ethnicity = NA,
    disease_state = "Healthy adult volunteers (prospective projection for the phase I first-in-human single ascending dose study; 48 volunteers aged 19-44 years)",
    dose_range = "Projected single doses IV 0.1, 0.3, 1, 3, 10 mg/kg and SC 1, 3, 10 mg/kg (Table S1)",
    regions = NA,
    notes = paste0(
      "Translational projection: no parameter was estimated from human data. ",
      "The paper compares the projection against unpublished first-in-human ",
      "observations graphically (Figures 4 and 5). Typical-value simulator ",
      "with no IIV or residual error."
    ),
    model_class = "mPBPK with quasi-steady-state TMDD (6 states)",
    n_states = 6
  )

  ini({
    # ---- Garadacimab PK (Table 2) ----
    lfdepot     <- fixed(log(0.529));  label("SC bioavailability (fraction)")                        # Table 2: F = 0.529, same value as monkey
    lka         <- fixed(log(0.0107)); label("First-order SC absorption rate constant (1/h)")        # Table 2: ka = 0.0107 1/h, allometric scaling with exponent -0.25
    reflection_vascular_tight <- fixed(0.98);        label("Vascular reflection coefficient, tight tissues (unitless)") # Table 2: sigma1 = 0.98, same value as monkey
    reflection_vascular_leaky <- fixed(0.426);       label("Vascular reflection coefficient, leaky tissues (unitless)") # Table 2: sigma2 = 0.426, same value as monkey
    lcl         <- fixed(log(0.137));  label("Linear plasma clearance of free garadacimab (mL/h/kg)") # Table 2: CLp = 0.137 mL/h/kg, allometric scaling with exponent 0.85

    # ---- FXII(a) dynamics (Table 2) ----
    rbase     <- fixed(0.395);   label("Baseline FXII(a) concentration in plasma (nmol/mL)")        # Table 2: FXIIaB = 0.395 nmol/mL (Table 2 ref 17)
    kdeg      <- fixed(0.017);   label("Degradation rate constant of free FXII(a) (1/h)")            # Table 2: kdeg_FXII = 0.017 1/h (Table 2 refs 17, 18)
    kint      <- fixed(0.0031);  label("Elimination rate constant of the garadacimab-FXII(a) complex (1/h)") # Table 2: kint = 0.0031 1/h, allometric scaling with exponent 0.85
    kon       <- fixed(3600);    label("Second-order binding association rate constant (mL/nmol/h)") # Table 2: kon_FXII = 3600 mL/nmol/h (Table S2 human FXII: 1.0e6 1/M/s)
    koff      <- fixed(205);     label("Binding dissociation rate constant (1/h)")                    # Table 2: koff_FXII = 205 1/h (Table S2 human FXII: 5.7e-2 1/s)
    pow_kal_frac <- fixed(1.59);    label("Exponent of the FXIIa-mediated kallikrein activity assay on the free-FXII(a) fraction (unitless)") # Table 2: alpha = 1.59, same assay-specific parameter as monkey

    # ---- aPTT (Table 2) ----
    aptt_slope <- fixed(-0.259); label("Power (log-log slope) of aPTT on fractional kallikrein activity (unitless)") # Table 2: AAT = -0.259, same as monkey
    aptt_int   <- fixed(28);     label("aPTT at baseline (100%) kallikrein activity, the log-log intercept (s)")    # Table 2: AAI = 28 s (Table 2 refs 19, 20)

    # ---- Physiological parameters, 70 kg adult (Table 2) ----
    visf    <- fixed(223);       label("Total tissue interstitial fluid volume (mL/kg)")          # Table 2: ISF = 223 mL/kg
    f_isf_available      <- fixed(0.4);       label("Fraction of interstitial fluid available to the antibody (unitless)") # Table 2: Kp = 0.4
    v_plasma <- fixed(37.1);      label("Plasma volume (mL/kg)")                                   # Table 2: VP = 37.1 mL/kg
    vlymph  <- fixed(74.3);      label("Lymph volume, set equal to blood volume (mL/kg)")         # Table 2: VL = 74.3 mL/kg
    q_lymph_total    <- fixed(1.73);      label("Total lymph flow rate (mL/h/kg)")                         # Table 2: L = 1.73 mL/h/kg
    reflection_lymph  <- fixed(0.2);       label("Lymphatic capillary reflection coefficient (unitless)")   # Methods Step I: sigmaL assumed 0.2 (not species-specific)
  })

  model({
    ka <- exp(lka)
    cl <- exp(lcl)
    fdepot <- exp(lfdepot)

    # Cao 2013 tissue partition, as written in the control stream: the tight
    # group holds 65% of the available ISF and receives 33% of lymph flow; the
    # leaky group holds 35% and receives 67%.
    vtight <- 0.65 * visf * f_isf_available
    vleaky <- 0.35 * visf * f_isf_available
    l1 <- 0.33 * q_lymph_total
    l2 <- 0.67 * q_lymph_total

    # Quasi-steady-state binding (Eqs 10-12, 14). `plasma` holds total
    # garadacimab; `total_target` holds total FXII(a) as a concentration.
    kss <- (koff + kint) / kon
    Cc_total <- plasma / v_plasma
    Cc_unbound <- 0.5 * ((Cc_total - kss - target_total) +
      sqrt((Cc_total - kss - target_total)^2 + 4 * Cc_total * kss))
    complex_conc <- target_total * Cc_unbound / (kss + Cc_unbound)
    target_unbound <- target_total * kss / (kss + Cc_unbound)

    ksyn <- kdeg * rbase
    target_total(0) <- rbase

    # Only free drug distributes and is cleared by CLp; the complex stays in
    # plasma and is eliminated at kint (control stream DADT(1)-DADT(5)).
    d/dt(depot) <- -ka * depot
    d/dt(plasma) <- ka * depot -
      Cc_unbound * (cl + l1 * (1 - reflection_vascular_tight) + l2 * (1 - reflection_vascular_leaky)) +
      lymph * q_lymph_total / vlymph -
      kint * complex_conc * v_plasma
    d/dt(tight) <- Cc_unbound * l1 * (1 - reflection_vascular_tight) -
      tight / vtight * l1 * (1 - reflection_lymph)
    d/dt(leaky) <- Cc_unbound * l2 * (1 - reflection_vascular_leaky) -
      leaky / vleaky * l2 * (1 - reflection_lymph)
    d/dt(lymph) <- tight / vtight * l1 * (1 - reflection_lymph) +
      leaky / vleaky * l2 * (1 - reflection_lymph) -
      lymph * q_lymph_total / vlymph
    d/dt(target_total) <- ksyn - kdeg * (target_total - complex_conc) -
      kint * complex_conc

    f(depot) <- fdepot

    # Outputs: total plasma garadacimab (nmol/mL), FXIIa-mediated kallikrein
    # activity (% of baseline, Eq 13) and aPTT (s, Eq 15).
    Cc <- Cc_total
    kal_frac <- (target_unbound / rbase)^pow_kal_frac
    kallikrein_pct <- 100 * kal_frac
    aPTT <- aptt_int * kal_frac^aptt_slope
  })
}
