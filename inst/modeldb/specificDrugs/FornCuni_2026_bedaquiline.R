FornCuni_2026_bedaquiline <- function() {
  description <- "Preclinical (zebrafish, Danio rerio larva): sequential PKPD model of waterborne bedaquiline against a Mycobacterium marinum infection, used as a New Approach Methodology (NAM). A reversible two-state PK (exposure medium <-> whole-body larva) describes internal exposure after waterborne treatment: the larva absorbs drug from the medium and effluxes it back, and the only true sink is first-order degradation of bedaquiline in the medium. Age (days post-fertilization) increases the larval efflux rate at 5 dpf, and nominal-concentration-dependent dose-correction factors scale the delivered medium dose. The whole-body internal concentration (amount / larval volume) drives an Emax reduction of a delayed logistic M. marinum growth, with the maximum effect rising after 3 days post-infection. All parameters are fixed to the published final estimates (NONMEM, FOCE-I). Bacterial burden is in integrated fluorescence intensity (RFU, calibrated to CFU in Figure S1)."
  reference <- paste(
    "Forn-Cuni G, van Lieshout B, Koch B, Villellas C, Van Asten S, Berlina D,",
    "Lanckacker E, Stoops B, Vreeken RJ, Roymans D, Krekels EHJ, van Hasselt JGC,",
    "Spaink HP, van Wijk RC. (2026). Accelerating Drug Development Using Zebrafish",
    "Disease Models Supported by Pharmacokinetic-Pharmacodynamic Modeling as New",
    "Approach Methodology (NAM). Clin Pharmacol Ther. doi:10.1002/cpt.70567.",
    "Structural model, fixed parameter values, OMEGA and SIGMA from the",
    "Supplementary Materials NONMEM model code and Table 1.",
    "The clinical translation of this zebrafish exposure-response relationship is",
    "modellib('vanLieshout_2026_bedaquiline').",
    sep = " "
  )
  vignette <- "FornCuni_2026_bedaquiline"
  units <- list(
    time = "h",
    dosing = "ng",
    concentration = paste(
      "ng/mL (Cmedium, medium concentration); ng/larva (amt_larva, whole-body amount);",
      "ng/mL (Cc, internal larval concentration driving PD); log10 RFU (log_bacteria)"
    )
  )

  # The exposure medium is a genuinely paper-mechanistic state (an external
  # waterborne reservoir with first-order chemical degradation that exchanges
  # drug reversibly with the organism); it does not map to a canonical PK
  # compartment role, so it is declared here. 'central' (the whole-body larva)
  # and 'bacteria' (the M. marinum burden) are canonical.
  paper_specific_compartments <- c("medium")
  paper_specific_parameters <- c("dkel_5dpf", "fdcf_high", "fdcf_mid", "tgrowdelay")

  # Waterborne dosing goes into the exposure medium, not a depot/central route;
  # declare it so the registry and the article-dose check know the dose target.
  dosing <- "medium"

  compartmentData <- list(
    medium = list(
      analyte = "bedaquiline",
      units = "ng",
      specimen = "culture medium",
      verified = TRUE
    ),
    central = list(
      analyte = "bedaquiline",
      units = "ng",
      specimen = "tissue",
      verified = TRUE
    ),
    bacteria = list(
      analyte = "Mycobacterium marinum",
      units = "integrated fluorescence intensity (RFU)",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    AGE_DPF = list(
      description = "Zebrafish-larval age in days post-fertilization",
      units = "days",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying within a larva across the 3-5 dpf treatment window (3 dpf at the",
        "start of waterborne treatment, i.e. 48 h after infection on the model time axis).",
        "Three distinct effects, all keyed on the integer dpf (model code $PK / $DES):",
        "(i) the larval efflux rate constant kel increases by dkel_5dpf at 5 dpf",
        "(IF(DPF.GT.4) K21 = K21 + K21_5dpf); (ii) the maximum drug effect switches from",
        "emax_early to emax_late from 4 dpf onward, the '3 days post-infection' increase",
        "(IF(DPF.GE.4) EMAX = EMAX_3dpi); (iii) the larval volume used to convert the",
        "internal amount to the PD-driving concentration steps with age",
        "(0.000253 mL at 3 dpf, 0.000263 mL at 4 dpf, 0.0003 mL at 5 dpf; measured by",
        "3D tomographic microscopy, Methods and reference 27).",
        "Source column DPF renamed to the canonical AGE_DPF (days post-fertilization) to",
        "avoid collision with the human-PK AGE (years)."
      ),
      source_name = "DPF"
    ),
    DOSE_BEDAQUILINE_UM = list(
      description = "Nominal waterborne bedaquiline concentration in the exposure medium",
      units = "uM",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "The nominal treatment level (0, 0.5, 1, 5, 10 or 50 uM) that selects the",
        "dose-correcting factor applied to the medium dose (model code $PK): F1 = 1 for",
        "DOSE <= 0.5 uM, F1 = fdcf_mid for 0.5 < DOSE <= 10 uM, F1 = fdcf_high for",
        "DOSE > 10 uM, accounting for drug sticking to plastic and precipitation at the",
        "highest concentrations. Carried as the dose grouping variable DOSE in the source",
        "data; time-fixed per larva. The administered amount in ng is the nominal",
        "concentration times the 2 mL well volume times the molar mass",
        "(DOSE_uM * 0.002 L * 555.5 ng/nmol = DOSE_uM * 1111 ng)."
      ),
      source_name = "DOSE"
    )
  )

  population <- list(
    species = "zebrafish (Danio rerio) larva",
    n_subjects = 60L,
    n_studies = 1L,
    age_range = "3-5 days post-fertilization (dpf); infected as embryos ~30-32 hours post-fertilization.",
    disease_state = paste(
      "Zebrafish embryo/larva blood-island infection with Mycobacterium marinum",
      "expressing mWasabi fluorescence, a non-tuberculous-mycobacterial model used as a",
      "predictive surrogate for tuberculosis in higher vertebrates."
    ),
    dose_range = paste(
      "Waterborne (bath) bedaquiline at nominal 0, 0.5, 1, 5, 10 and 50 uM in E3-buffered",
      "medium from 3 dpf (48 h after infection); drug removed from the medium after 48 h of",
      "incubation (96 h after infection)."
    ),
    regions = "In vivo aquatic preclinical study; no clinical regions.",
    notes = paste(
      "PD on 60 larvae (>= 5 per dose x time) with longitudinal fluorescence imaging of the",
      "bacterial burden at 0, 48, 72 and 96 h post-infection. PK on 45 medium measurements",
      "(0.5, 5, 50 uM) and 120 whole-body homogenates of n = 5 larvae each (0.5, 1, 5, 10,",
      "50 uM), all in triplicate. Inter-individual variability could be estimated only on the",
      "two PD parameters informed by repeated per-larva observations (the growth rate and the",
      "inoculum); the destructive single-sample PK design supports residual variability only."
    )
  )

  ini({
    # All values are fixed to the published final estimates. $THETA are FIX in
    # the Supplementary Materials NONMEM model code; the printed point estimates
    # are in Table 1. $OMEGA and $SIGMA are FIX variances (Table 1 reports the
    # same SIGMA as variances and the two nonzero OMEGA as CV%, back-calculated
    # below).

    # --- Pharmacokinetics: reversible medium <-> larva exchange.
    # The larval "elimination" (k21) effluxes drug back into the medium
    # (DADT(1) gains K21*A(2) in $DES), so the exchange is reversible and the
    # only true sink is first-order degradation of drug in the medium (k10).
    lkdeg <- fixed(log(0.0189)); label("Degradation rate constant of bedaquiline in the exposure medium (1/h)") # Table 1 k10 = 0.0189 (RSE 30.6%); model code TVK10 = THETA(1)/1e2, THETA(1) = 1.89
    lka <- fixed(log(0.000941)); label("Absorption rate constant of bedaquiline from medium into the larva (1/h)") # Table 1 k12 = 0.000941 (RSE 40.6%); model code TVK12 = THETA(4)/1e3, THETA(4) = 0.941
    lkel <- fixed(log(0.089)); label("Efflux (elimination) rate constant of bedaquiline from the larva back into the medium (1/h)") # Table 1 k21 = 0.089 (RSE 33.7%); model code TVK21 = THETA(5)/1e1, THETA(5) = 0.89
    dkel_5dpf <- fixed(0.122); label("Increase in the larval efflux rate constant at 5 days post-fertilization (1/h)") # Table 1 k21,5dpf = 0.122 (RSE 44.6%); model code IF(DPF.GT.4) K21 = K21 + THETA(6)

    # --- Dose-correcting factors on the medium dose (nominal-concentration bands).
    fdcf_mid <- fixed(0.299); label("Dose-correcting factor for nominal medium concentrations 0.5 < DOSE <= 10 uM (fraction)") # Table 1 'DCF 0.5<x<=10' = 0.299 (RSE 28.4%); model code THETA(2), IF(DOSE.GT.0.5) F1 = THETA(2)
    fdcf_high <- fixed(0.216); label("Dose-correcting factor for nominal medium concentrations above 10 uM (fraction)") # Table 1 'DCF 10<x' = 0.216 (RSE 26.9%); model code THETA(3), IF(DOSE.GT.10) F1 = THETA(3)

    # --- Pharmacodynamics: delayed logistic M. marinum growth with Emax kill.
    lrbase <- fixed(6.52 * log(10)); label("Bacterial inoculum size, initial burden, in RFU (unitless)") # Table 1 B0 = 6.52 log10 a.u. (RSE 1.7%); model code TVINOC = 10**THETA(8), A_0(3) = INOC
    lkgrow <- fixed(log(0.0853)); label("M. marinum growth rate constant (1/h)") # Table 1 kg = 0.0853 (RSE 26%); model code TVKGROWTH = THETA(7)/1e1, THETA(7) = 0.853
    lpopmax_bacteria <- fixed(8.19 * log(10)); label("Zebrafish bacterial carrying capacity, in RFU (unitless)") # Table 1 K = 8.19 log10 a.u. (RSE 0.9%); model code TVBMAX = 10**THETA(9)
    tgrowdelay <- fixed(48); label("Time delay before bacterial growth begins, from infection (h)") # Table 1 tdelay = 48 (RSE 20.4%); model code TVTLAG_KG = THETA(10), IF(T.LT.TLAG_KG) KG = KG*1e-6
    emax_early <- fixed(1.09); label("Maximum fractional reduction in the growth rate by bedaquiline, before 3 days post-infection (fraction)") # Table 1 Emax = 1.09 (RSE 42.9%); model code THETA(11)
    emax_late <- fixed(1.37); label("Maximum fractional reduction in the growth rate by bedaquiline, from 3 days post-infection (fraction)") # Table 1 Emax 3dpi = 1.37 (RSE 14.5%); model code THETA(13), IF(DPF.GE.4) EMAX = THETA(13)
    lec50 <- fixed(log(26500)); label("Bedaquiline internal concentration for half-maximal effect (ng/mL)") # Table 1 EC50 = 26.5 ug/mL (RSE 47.2%) = 26500 ng/mL; model code TVEC50 = THETA(12)*1000, THETA(12) = 26.5; internal C2 = A(2)/VOLUME is in ng/mL

    # --- Inter-individual variability (log-normal; FIX variances).
    etalkgrow ~ fixed(0.442) # $OMEGA ETA7 (KGROWTH) = 0.442; Table 1 IIVgrowth CV 74.6% = 100*sqrt(exp(0.442)-1)
    etalrbase ~ fixed(1.5) # $OMEGA ETA8 (INOC) = 1.5; Table 1 IIVinoc CV 186.6% = 100*sqrt(exp(1.5)-1)

    # --- Residual error (FIX; Table 1 SIGMA are variances, SDs are their sqrt).
    propSd_Cmedium <- fixed(sqrt(0.381)); label("Proportional residual error on the medium concentration; SD (fraction)") # $SIGMA EPS1 = 0.381 (RSE 38.3%)
    propSd_amt_larva <- fixed(sqrt(0.247)); label("Proportional residual error on the whole-body larval amount; SD (fraction)") # $SIGMA EPS2 = 0.247 (RSE 36.8%)
    addSd_amt_larva <- fixed(sqrt(11.1)); label("Additive residual error on the whole-body larval amount; SD (ng)") # $SIGMA EPS3 = 11.1 (RSE 10.4%)
    addSd_log_bacteria <- fixed(sqrt(0.0443)); label("Additive residual error on the log10 bacterial burden; SD (unitless)") # $SIGMA EPS4 = 0.0443 (RSE 19%)
  })

  model({
    # --- Rate constants, with the age effect on the larval efflux rate.
    kdeg <- exp(lkdeg)
    ka <- exp(lka)
    kel <- exp(lkel)
    if (AGE_DPF > 4) {
      kel <- kel + dkel_5dpf # IF(DPF.GT.4): only at 5 dpf
    }

    # --- Dose-correcting factor, by nominal-concentration band.
    fdcf <- 1
    if (DOSE_BEDAQUILINE_UM > 0.5) {
      fdcf <- fdcf_mid
    }
    if (DOSE_BEDAQUILINE_UM > 10) {
      fdcf <- fdcf_high
    }

    # --- Larval volume (mL) used to express the internal amount as a
    # concentration; measured per age by 3D tomographic microscopy (Methods,
    # reference 27). Hardcoded structural constants, not estimated.
    vc <- 0.000253 # 3 dpf
    if (AGE_DPF == 4) {
      vc <- 0.000263
    }
    if (AGE_DPF >= 5) {
      vc <- 0.0003
    }
    # Well (exposure medium) volume, fixed at 2 mL (DVs in ng/mL, doses in ng;
    # model code V1 = 2, S1 = V1).
    vmedium <- 2

    # --- Pharmacodynamics.
    rbase <- exp(lrbase)
    kgrow <- exp(lkgrow + etalkgrow)
    popmax_bacteria <- exp(lpopmax_bacteria)
    ec50 <- exp(lec50)
    emax <- emax_early
    if (AGE_DPF >= 4) {
      emax <- emax_late # IF(DPF.GE.4): the 3-days-post-infection increase
    }

    # Internal (whole-body) concentration drives the effect; before the growth
    # delay the net growth is switched off (as in the model code).
    Cc <- central / vc
    eff <- emax * Cc / (ec50 + Cc)
    grow <- kgrow * (1 - bacteria / popmax_bacteria)
    if (t < tgrowdelay) {
      grow <- grow * 1e-6
    }

    # --- ODEs. The larval efflux returns drug to the medium (reversible
    # exchange); degradation in the medium is the only true sink.
    d/dt(medium) <- -kdeg * medium - ka * medium + kel * central
    d/dt(central) <- ka * medium - kel * central
    d/dt(bacteria) <- grow * bacteria * (1 - eff) # proportional drug effect on growth

    f(medium) <- fdcf
    bacteria(0) <- rbase * exp(etalrbase)

    # --- Observations.
    Cmedium <- medium / vmedium # medium concentration (ng/mL)
    amt_larva <- central # whole-body amount (ng/larva)
    log_bacteria <- log10(bacteria + 1e-5) # log10 integrated fluorescence intensity

    Cmedium ~ prop(propSd_Cmedium)
    amt_larva ~ prop(propSd_amt_larva) + add(addSd_amt_larva)
    log_bacteria ~ add(addSd_log_bacteria)
  })
}
