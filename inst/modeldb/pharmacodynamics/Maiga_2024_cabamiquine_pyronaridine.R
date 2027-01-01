Maiga_2024_cabamiquine_pyronaridine <- function() {
  description <- paste(
    "In vitro (Plasmodium falciparum, immediate ex vivo Malian field isolates,",
    "cabamiquine-susceptible wild type). Semi-mechanistic time-kill",
    "pharmacodynamic model of the antimalarials cabamiquine (eEF2 inhibitor,",
    "formerly DDD107498 / M5717) and pyronaridine, alone and in combination,",
    "against P. falciparum (Maiga 2024, Table 1 and Eqs. 1-8). A single parasite",
    "state grows exponentially at kgrowth and is killed by a sigmoidal Emax",
    "effect of each drug; the joint effect is combined by Bliss Independence",
    "scaled by the larger Emax. Cabamiquine shows adaptive resistance (initial",
    "killing then regrowth), modelled as a concentration- and time-dependent",
    "rise of the cabamiquine EC50 via two adaptive-resistance states (ar_off,",
    "ar_on): EC50_cab(t) = EC50_cab,t=0 * (1 + ar_on), with ar_on rising from 0",
    "toward MAXadapt. Pyronaridine kills mono-phasically with a static EC50.",
    "Drug exposures are static (the assay holds each drug at a constant",
    "concentration, carried as the cab and pyr compartment states in nM). The",
    "measured assay signal is the parasite state plus a baseline offset. This is",
    "the in vitro PD model only; the clinical dose-ratio simulations in the",
    "paper couple it to published population PK models of cabamiquine (Courlet",
    "2023, modellib('Courlet_2023_cabamiquine')) and pyronaridine (Ayyoub 2016,",
    "modellib('Ayyoub_2016_pyronaridine')).",
    sep = " "
  )
  reference <- paste(
    "Maiga M, Dembele L, Courlet P, Khandelwal A, Dara A, Sogore F, Diakite O,",
    "Maiga FO, Dao F, Sissoko S, Barre Y, Goita S, Diakite M, Diakite SAS,",
    "Djimde AA, Oeuvray C, Spangenberg T, Wicha SG, Demarta-Gatsi C. Towards",
    "clinically relevant dose ratios for Cabamiquine and Pyronaridine",
    "combination using P. falciparum field isolate data. Nat Commun.",
    "2024;15(1):7659. doi:10.1038/s41467-024-51994-3.",
    sep = " "
  )
  vignette <- "Maiga_2024_cabamiquine_pyronaridine"
  units <- list(
    time = "h",
    dosing = "nM (static assay concentration)",
    concentration = "assay signal, parasite count (dimensionless); nM (drug states)"
  )

  # Static in vitro drug exposures are applied as dosing events into the `cab`
  # and `pyr` compartments at time 0, with `amt` interpreted as the constant
  # assay concentration in nM (the compartment state IS the bath concentration,
  # which is held constant by d/dt = 0). This follows the in vitro convention of
  # Wicha 2017 (a co-author here), modellib('Wicha_2017_linezolid_meropenem_vancomycin').
  dosing <- c("cab", "pyr")

  # The parasite, adaptive-resistance and drug-concentration states are
  # paper-mechanistic and do not map onto any canonical compartment role.
  paper_specific_compartments <- c("parasite", "ar_off", "ar_on", "cab", "pyr")
  paper_specific_parameters <- c("lkadapt", "lmaxadapt", "lrbase", "lrmin_parasite")

  # Issue #482: what each ODE state holds. All are dimensionless PD / bookkeeping
  # states except cab / pyr, which carry the static drug concentration in nM.
  compartmentData <- list(
    parasite = list(
      analyte = "P. falciparum parasite count (SYBR Green + MitoTracker assay signal surrogate)",
      units = NA_character_,
      specimen = "not applicable",
      verified = TRUE
    ),
    ar_off = list(
      analyte = "cabamiquine adaptive-resistance OFF reservoir (dimensionless EC50 shifter)",
      units = NA_character_,
      specimen = "not applicable",
      verified = TRUE
    ),
    ar_on = list(
      analyte = "cabamiquine adaptive-resistance ON state (dimensionless EC50 shifter)",
      units = NA_character_,
      specimen = "not applicable",
      verified = TRUE
    ),
    cab = list(analyte = "cabamiquine", units = "nM", specimen = "not applicable", verified = TRUE),
    pyr = list(analyte = "pyronaridine", units = "nM", specimen = "not applicable", verified = TRUE)
  )

  covariateData <- list()

  population <- list(
    species = "in vitro (Plasmodium falciparum, immediate ex vivo Malian field isolates, cabamiquine-susceptible wild type)",
    n_subjects = 7L,
    n_studies = 1L,
    organism = "Plasmodium falciparum, seven immediate ex vivo (IEV) field isolates from Malian patients (EEF210, EFF211, EFF223, EEF209, EEF192, EFF204, EFF269)",
    system = "96-well static time-kill combination (dynamic checkerboard) assay; viability by flow cytometry (SYBR Green + MitoTracker Deep Red); readouts at 0, 12, 24, 48, 72 h",
    medium = "RPMI 1640 with 0.5% AlbuMAX II, 2% hematocrit, 1% starting parasitemia, 37 C, 5% O2 / 5% CO2",
    drug_concentrations = "cabamiquine and pyronaridine spanning EC50, Emax and clinically relevant ranges referenced to the 3D7 strain",
    notes = paste(
      "In vitro pharmacodynamic study; no human or animal subjects. The model",
      "was fit to the seven cabamiquine-susceptible wild-type field isolates",
      "simultaneously by nonlinear mixed effects (NONMEM 7.5); 'interparasite",
      "variability' plays the role of IIV. Emax was not precisely estimable and",
      "was fixed to the monotherapy estimate; N0 and its variability were fixed",
      "to experimentally obtained values; the cabamiquine Hill factor was fixed",
      "to 20 ('high' / on-off). See Maiga 2024 Table 1."
    )
  )

  ini({
    # ---- Parasite growth and baseline ----
    lrbase <- fixed(log(909))
    label("Assay signal at experiment initiation, N0 (count)")  # Maiga 2024 Table 1, N0 = 909 (fixed to experimental value)
    lkgrow <- log(0.015)
    label("First-order parasite growth rate, kgrowth (1/h)")  # Maiga 2024 Table 1, kgrowth = 0.015 (CI 0.0082-0.0237)
    lrmin_parasite <- log(115)
    label("Minimum assay signal after full killing, baseline (count)")  # Maiga 2024 Table 1, Baseline = 115 (CI 86-214)

    # ---- Cabamiquine drug effect ----
    emax_cab <- fixed(0.629)
    label("Cabamiquine maximum killing rate, Emax (1/h)")  # Maiga 2024 Table 1, Emax,cabamiquine = 0.629 (fixed to monotherapy estimate)
    lec50_cab_t0 <- log(0.799)
    label("Cabamiquine EC50 at t = 0 (nM)")  # Maiga 2024 Table 1, EC50,cabamiquine,t=0 = 0.799 (CI 0.33-1.03)
    hill_cab <- fixed(20)
    label("Cabamiquine Hill coefficient, on-off shape (unitless)")  # Maiga 2024 Table 1, h cabamiquine = 20 (fixed to 'high' value)

    # ---- Cabamiquine adaptive resistance (concentration- and time-dependent EC50) ----
    lkadapt <- log(0.0316)
    label("Cabamiquine adaptive-resistance second-order delay rate, kadapt (1/(nM*h))")  # Maiga 2024 Table 1, kadapt = 0.0316 (CI 0.027-0.035)
    lmaxadapt <- log(6.38)
    label("Maximum fractional rise of the cabamiquine EC50, MAXadapt (unitless)")  # Maiga 2024 Table 1, MAXadapt = 6.38 (CI 2.46-7.74)

    # ---- Pyronaridine drug effect ----
    emax_pyr <- fixed(0.629)
    label("Pyronaridine maximum killing rate, Emax (1/h)")  # Maiga 2024 Table 1, Emax,Pyr = 0.629 (fixed to monotherapy estimate)
    lec50_pyr <- log(28.3)
    label("Pyronaridine EC50 (nM)")  # Maiga 2024 Table 1, EC50,Pyr = 28.3 (CI 20.9-42.8)
    hill_pyr <- 2.42
    label("Pyronaridine Hill coefficient (unitless)")  # Maiga 2024 Table 1, hPyr = 2.42 (CI 1.44-2.59)

    # ---- Interparasite variability (log-normal; omega^2 = ln(CV^2 + 1)) ----
    # CV% values from Maiga 2024 Table 1, 'Interparasite variability'.
    etalrbase ~ fixed(0.248363)          # 'omega N0' = 53.1% CV, experimentally determined: ln(0.531^2 + 1)
    etalkgrow ~ 0.434742            # 'omega kgrowth' = 73.8% CV (CI 48.3-139): ln(0.738^2 + 1)
    etalec50_cab_t0 ~ 0.152610        # 'omega EC50,cabamiquine,t=0' = 40.6% CV (CI 5.9-74.0): ln(0.406^2 + 1)
    etalmaxadapt ~ 0.577454           # 'omega MAXadapt' = 88.4% CV (CI 38.3-131): ln(0.884^2 + 1)
    etalec50_pyr ~ 0.234437           # 'omega EC50,Pyr' = 51.4% CV (CI 26.1-78.2): ln(0.514^2 + 1)
    etalrmin_parasite ~ 0.350582           # 'omega Baseline' = 64.8% CV (CI 33.6-103): ln(0.648^2 + 1)

    # ---- Residual error ----
    propSd <- 0.25
    label("Proportional residual error on the parasite signal (fraction)")  # Maiga 2024 Table 1, Prop. sigma = 25.0% (CI 24.1-25.3)
  })

  model({
    # ---- Individual parameters ----
    rbase <- exp(lrbase + etalrbase)
    kgrow <- exp(lkgrow + etalkgrow)
    rmin_parasite <- exp(lrmin_parasite + etalrmin_parasite)
    ec50_cab_t0 <- exp(lec50_cab_t0 + etalec50_cab_t0)
    kadapt <- exp(lkadapt)
    maxadapt <- exp(lmaxadapt + etalmaxadapt)
    ec50_pyr <- exp(lec50_pyr + etalec50_pyr)

    # ---- Concentration- and time-dependent cabamiquine EC50 (Maiga 2024 Eq. 6) ----
    # ar_off starts at MAXadapt and drains into ar_on under cabamiquine exposure
    # (Eqs. 4-5), so ar_on rises from 0 toward MAXadapt and the cabamiquine EC50
    # rises from ec50_cab_t0 to ec50_cab_t0 * (1 + MAXadapt) (0.799 -> 5.90 nM,
    # a 7.38-fold increase per Maiga 2024 Fig. 2 and text).
    ec50_cab <- ec50_cab_t0 * (1 + ar_on)

    # ---- Sigmoidal Emax drug effects (Maiga 2024 Eqs. 3, 8) ----
    e_cab <- emax_cab * cab^hill_cab / (ec50_cab^hill_cab + cab^hill_cab)
    e_pyr <- emax_pyr * pyr^hill_pyr / (ec50_pyr^hill_pyr + pyr^hill_pyr)

    # ---- Bliss Independence combined effect, scaled by the larger Emax (Eq. 8) ----
    e_comb <- e_cab + e_pyr - e_cab * e_pyr / max(emax_cab, emax_pyr)

    # ---- ODE system ----
    # Parasite growth and killing (Eqs. 1, 3, 7).
    d/dt(parasite) <- (kgrow - e_comb) * parasite
    # Cabamiquine adaptive-resistance states (Eqs. 4-5); cab is the static
    # cabamiquine concentration (nM). ar_off + ar_on is conserved at MAXadapt.
    d/dt(ar_off) <- -kadapt * ar_off * cab
    d/dt(ar_on) <- kadapt * ar_off * cab
    # Static in vitro drug concentrations (held constant by dosing at t = 0).
    d/dt(cab) <- 0
    d/dt(pyr) <- 0

    parasite(0) <- rbase
    ar_off(0) <- maxadapt

    # ---- Observation (Maiga 2024 Eq. 2) ----
    # The measured assay signal `parasites` (canonical parasite-burden output) is
    # the modelled live-parasite count plus the baseline (residual assay signal
    # after full killing). The paper applies the proportional error to the
    # parasite count before adding baseline (Y = N*(1+eps) + Baseline); here it is
    # applied to the full prediction, which differs only near full kill
    # (parasite << baseline).
    parasites <- parasite + rmin_parasite
    parasites ~ prop(propSd)
  })
}
