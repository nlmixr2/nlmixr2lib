Pawaskar_2022_garadacimab_mpbpk_cyno <- function() {
  description <- "Preclinical (cynomolgus monkey). Second-generation minimal physiologically-based PK (mPBPK; Cao 2013 two-tissue-group form) model for the anti-activated-factor-XII (anti-FXIIa) IgG4 monoclonal antibody garadacimab (CSL312) with quasi-steady-state target-mediated drug disposition (TMDD) against FXII(a) in plasma, an assay-exponent model for FXIIa-mediated kallikrein activity (percent of baseline) driven by free FXII(a), and a log-log linear model for activated partial thromboplastin time (aPTT) driven by that activity. Fit sequentially in NONMEM to IV (0.5-100 mg/kg) and SC (6-200 mg/kg) single-dose PK/PD data in cynomolgus monkeys. All volumes and flows are per kg body weight, so doses are entered per kg. Sister model file (human first-in-human projection): modellib('Pawaskar_2022_garadacimab_mpbpk_human')."
  reference <- paste(
    "Pawaskar DK, Chen X, Glassman F, May F, Roberts A, Biondo M, McKenzie A,",
    "Nolte MW, Jusko WJ, Tortorici MA. Pharmacokinetic/pharmacodynamic",
    "modeling for dose selection for the first-in-human trial of the",
    "activated Factor XII inhibitor garadacimab (CSL312). Clin Transl Sci.",
    "2022;15(3):709-720. doi:10.1111/cts.13192. PMID 34811931. PMCID",
    "PMC8932701. Structural equations and the binding constants KON/KOFF",
    "from the NONMEM control stream in the Supplementary Information;",
    "estimates from Table 1.",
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
    species = "cynomolgus monkey",
    n_subjects = NA_integer_,
    n_studies = 3,
    age_range = "27-77 months",
    weight_range = "3.5 kg typical body weight assumed for the physiological parameters (Pawaskar 2022 Methods, Step I)",
    sex_female_pct = NA_real_,
    race_ethnicity = NA,
    disease_state = "Healthy male and female cynomolgus monkeys",
    dose_range = "PK fit: single or weekly IV 0.5-100 mg/kg and SC 6-200 mg/kg (short-term toxicity, single-dose PK and PK/PD studies). FXIIa-mediated kallikrein activity and aPTT: chiefly the single-dose PK study (IV 0.5, 1, 3 mg/kg; SC 6, 20 mg/kg), the only study with both measurements (Discussion).",
    regions = NA,
    notes = paste0(
      "Typical-value mechanistic simulator. The control stream carries an ",
      "exponential IIV on CLp (ETA(1)) and a combined proportional + additive ",
      "residual error, but the paper reports no OMEGA or SIGMA estimates, so ",
      "neither is encoded. Parameters were estimated in three sequential ",
      "steps (PK; then TMDD + kallikrein activity with PK fixed; then aPTT), ",
      "each step fixing the previous step's estimates."
    ),
    model_class = "mPBPK with quasi-steady-state TMDD (6 states)",
    n_states = 6
  )

  ini({
    # ---- Step I: garadacimab PK (Table 1) ----
    lfdepot     <- log(0.529);   label("SC bioavailability (fraction)")                         # Table 1 Step I: F = 0.529 (RSE 17%); control stream BIO = 0.529
    lka         <- log(0.0227);  label("First-order SC absorption rate constant (1/h)")         # Table 1 Step I: ka = 0.0227 1/h (RSE 23%); control stream KABS = 0.0227
    reflection_vascular_tight <- fixed(0.98);  label("Vascular reflection coefficient, tight tissues (unitless)") # Table 1 Step I: sigma1 = 0.98 (Fixed)
    reflection_vascular_leaky <- 0.426;        label("Vascular reflection coefficient, leaky tissues (unitless)") # Table 1 Step I: sigma2 = 0.426 (RSE 14%)
    lcl         <- log(0.215);   label("Linear plasma clearance of free garadacimab (mL/h/kg)") # Table 1 Step I: CLp = 0.215 mL/h/kg (RSE 14%)

    # ---- Step II: FXII(a) turnover, binding and kallikrein-activity assay (Table 1) ----
    rbase   <- fixed(0.3);       label("Baseline FXII(a) concentration in plasma (nmol/mL)")    # Table 1 Step II: FXIIaB = 0.3 nmol/mL (Fixed; Table 1 ref 32)
    kdeg    <- 0.0058;           label("Degradation rate constant of free FXII(a) (1/h)")        # Table 1 Step II: kdeg = 0.0058 1/h (RSE 20%)
    kint    <- 0.004;            label("Elimination rate constant of the garadacimab-FXII(a) complex (1/h)") # Table 1 Step II: kint = 0.004 1/h (RSE 17%)
    kon     <- fixed(140.4);     label("Second-order binding association rate constant (mL/nmol/h)") # Supplementary control stream $DES: KON = 140.4 (not tabulated in the article)
    koff    <- fixed(20.88);     label("Binding dissociation rate constant (1/h)")               # Supplementary control stream $DES: KOFF = 20.88 (not tabulated in the article)
    pow_kal_frac <- 1.59;           label("Exponent of the FXIIa-mediated kallikrein activity assay on the free-FXII(a) fraction (unitless)") # Table 1 Step II: alpha = 1.59 (RSE 11%); control stream GAMMA

    # ---- Step III: aPTT vs FXIIa-mediated kallikrein activity (Table 1, Eq 15) ----
    aptt_slope <- -0.259;        label("Power (log-log slope) of aPTT on fractional kallikrein activity (unitless)") # Table 1 Step III: AAT = -0.259 (RSE 8%)
    aptt_int   <- 18.9;          label("aPTT at baseline (100%) kallikrein activity, the log-log intercept (s)")    # Table 1 Step III: AAI = 18.9 (RSE 2%)

    # ---- Physiological parameters, 3.5 kg monkey (Table 1, control stream $DES) ----
    visf    <- fixed(210);       label("Total tissue interstitial fluid volume (mL/kg)")          # Table 1: ISF = 210 mL/kg
    f_isf_available      <- fixed(0.4);       label("Fraction of interstitial fluid available to the antibody (unitless)") # Table 1: Kp = 0.4
    v_plasma <- fixed(44.9);      label("Plasma volume (mL/kg)")                                   # Table 1: VP = 44.9 mL/kg
    vlymph  <- fixed(89.7);      label("Lymph volume, set equal to blood volume (mL/kg)")         # Table 1: VL = 89.7 mL/kg
    q_lymph_total    <- fixed(3.51);      label("Total lymph flow rate (mL/h/kg)")                         # Table 1: L = 3.51 mL/h/kg
    reflection_lymph  <- fixed(0.2);       label("Lymphatic capillary reflection coefficient (unitless)")   # Methods Step I: sigmaL assumed 0.2; control stream SIGMAL = 0.2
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
