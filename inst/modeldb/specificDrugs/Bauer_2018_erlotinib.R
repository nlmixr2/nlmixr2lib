Bauer_2018_erlotinib <- function() {
  description <- paste(
    "Three-compartment hepatobiliary PET pharmacokinetic model of [11C]erlotinib",
    "in healthy adult volunteers (Bauer 2018): systemic blood (central, volume V_d),",
    "liver tissue (liver, physiological volume V_liver), and combined extrahepatic",
    "bile duct and gall bladder sink (gallbladder, amount X_bile). Each subject",
    "underwent a baseline microdose scan (CONMED_ERLOTINIB = 0, <10 ug erlotinib)",
    "and a second scan 3 h after 300 mg oral unlabelled erlotinib",
    "(CONMED_ERLOTINIB = 1). Deterministic two-stage summary model: rate constants",
    "are the printed n = 5 scan-condition means of per-subject multir fits",
    "(Subject 5 excluded by the authors because CL_uptake exceeded liver blood",
    "flow) and volumes are the n = 5 means of Supplementary Table 3, switched by",
    "CONMED_ERLOTINIB. Outputs are arterial blood concentration Cc (kBq/mL),",
    "vascular-corrected liver tissue concentration Cliver (kBq/mL), and bile duct",
    "plus gall bladder radioactivity amount Xbile (kBq); raw liver PET ROI",
    "concentration Cpet_liver = (1 - fvasc_liver) * Cliver + fvasc_liver * Cc",
    "and hepatic uptake clearance cl_uptake = kinf_liver * vc are also derived.",
    "Companion model Bauer_2018_erlotinib_oatp2b1_invitro carries the in vitro",
    "A431-OATP2B1 concentration-dependent uptake velocity model from the same paper.",
    sep = " "
  )

  reference <- paste(
    "Bauer M, Matsuda A, Wulkersdorfer B, Philippe C, Traxl A, Ozvegy-Laczka C,",
    "Stanek J, Nics L, Klebermass EM, Poschner S, Jager W, Patik I, Bakos E,",
    "Szakacs G, Wadsak W, Hacker M, Zeitlinger M, Langer O.",
    "Influence of OATPs on Hepatic Disposition of Erlotinib Measured With",
    "Positron Emission Tomography.",
    "Clin Pharmacol Ther. 2018;104(1):139-147.",
    "doi:10.1002/cpt.888. PMID: 28940241. PMCID: PMC6083370.",
    "Structure and ODEs: Methods 'Modeling', Equations 1-4 and Figure 3.",
    "Rate constants: Table 1 and Results 'PET study' (n = 5 scan means).",
    "Distribution and liver volumes: Supplementary Table 3.",
    sep = " "
  )

  vignette <- "Bauer_2018_erlotinib"

  units <- list(
    time = "min",
    dosing = "kBq",
    concentration = "kBq/mL"
  )

  dosing <- c("central")

  compartmentData <- list(
    central = list(
      analyte = "[11C]erlotinib",
      units = "kBq",
      specimen = "whole blood",
      verified = TRUE
    ),
    liver = list(
      analyte = "[11C]erlotinib",
      units = "kBq",
      specimen = "tissue",
      verified = TRUE
    ),
    gallbladder = list(
      analyte = "[11C]erlotinib",
      units = "kBq",
      specimen = "bile",
      verified = TRUE
    )
  )

  covariateData <- list(
    CONMED_ERLOTINIB = list(
      description = "Unlabelled therapeutic oral erlotinib (300 mg) administered 3 h before the [11C]erlotinib PET scan",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (baseline PET microdose scan 1 without oral erlotinib pretreatment)",
      notes = paste(
        "0 = baseline scan 1 ([11C]erlotinib microdose <10 ug i.v. bolus over 20 s);",
        "1 = scan 2 acquired 3 h after a single 300 mg oral dose of unlabelled",
        "erlotinib (two 150-mg Tarceva tablets; mean plasma concentration during PET",
        "scan 4.2 +/- 1.0 uM, unbound 0.18 uM). Switches between the baseline and",
        "post-erlotinib scan-condition mean parameter sets.",
        sep = " "
      ),
      source_name = "Scan 2 (after oral erlotinib)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 5L,
    n_studies = 1L,
    age_mean_sd = "27 +/- 6 years (n = 6 enrolled; Methods 'Imaging and sampling')",
    weight_mean_sd = "79 +/- 7 kg (n = 6 enrolled; Methods 'Imaging and sampling')",
    sex_female_pct = 16.7,
    disease_state = "healthy volunteers",
    dose_range = paste(
      "i.v. bolus over 20 s of 365 +/- 20 MBq [11C]erlotinib (5 +/- 4 ug",
      "unlabelled erlotinib) per 90-min dynamic abdominal PET scan; scan 2",
      "acquired 3 h after 300 mg oral unlabelled erlotinib",
      sep = " "
    ),
    regions = "Austria (Medical University of Vienna; EudraCT 2015-001593-18)",
    notes = paste(
      "Six healthy volunteers (1 female, 5 male) completed both PET scans after",
      "at least 6 h fasting (Methods 'Imaging and sampling'). Subject 5 was",
      "excluded from compartmental modeling because CL_uptake greatly exceeded",
      "liver blood flow, leaving n = 5 modeled subjects (Subjects 1, 2, 3, 4, 6;",
      "Results 'PET study', Table 1, Supplementary Table 3). Each subject and",
      "scan was fitted individually by nonlinear least squares in multir",
      "(Yano et al. 1989); no population mixed-effects model was fitted.",
      sep = " "
    )
  )

  ini({
    # Two-stage summary of individual multir fits in n = 5 healthy volunteers
    # (Subjects 1, 2, 3, 4, 6; Subject 5 excluded). Scan-condition means are
    # held fixed here; between-subject SDs are recorded in comments and no
    # random effects are encoded.

    # ---- Baseline scan 1 (CONMED_ERLOTINIB = 0) ----
    kinf_liver_before <- fixed(0.74)
    label("Blood-to-liver influx rate constant k_influx; baseline scan 1 (1/min)") # Results p. 141: 'k_influx scan 1: 0.74 +/- 0.11 min-1' (Table 1 n = 5 mean = 0.736)

    keff_liver_before <- fixed(0.035)
    label("Liver-to-blood backflux rate constant k_backflux; baseline scan 1 (1/min)") # Results p. 141: 'k_backflux scan 1: 0.035 +/- 0.016 min-1' (Table 1 n = 5 mean = 0.0346)

    lkbile_before <- fixed(log(0.0030))
    label("Biliary excretion rate constant k_bile; baseline scan 1 (1/min)") # Results p. 141: 'k_bile scan 1: 0.0030 +/- 0.0012 min-1' (Table 1 n = 5 mean = 0.00298)

    lkel_before <- fixed(log(0.069))
    label("Systemic blood elimination rate constant k_el; baseline scan 1 (1/min)") # Results p. 141: 'k_el scan 1: 0.069 +/- 0.057 min-1' (Table 1 n = 5 mean = 0.0690)

    lvc_before <- fixed(log(2295.8))
    label("Central blood volume of distribution V_d; baseline scan 1 (mL)") # Supplementary Table 3 n = 5 arithmetic mean of 2596, 2819, 1792, 2416, 1856 mL (SD 454.3 mL)

    # ---- Post-erlotinib scan 2 (CONMED_ERLOTINIB = 1, 3 h after 300 mg oral erlotinib) ----
    kinf_liver_after <- fixed(0.70)
    label("Blood-to-liver influx rate constant k_influx; scan 2 after oral erlotinib (1/min)") # Results p. 141: 'k_influx scan 2: 0.70 +/- 0.28 min-1' (Table 1 n = 5 mean = 0.698)

    keff_liver_after <- fixed(0.160)
    label("Liver-to-blood backflux rate constant k_backflux; scan 2 after oral erlotinib (1/min)") # Results p. 141: 'k_backflux scan 2: 0.160 +/- 0.025 min-1' (Table 1 n = 5 mean = 0.1596)

    lkbile_after <- fixed(log(0.0023))
    label("Biliary excretion rate constant k_bile; scan 2 after oral erlotinib (1/min)") # Results p. 141: 'k_bile scan 2: 0.0023 +/- 0.0018 min-1' (Table 1 n = 5 mean = 0.00234)

    lkel_after <- fixed(log(0.063))
    label("Systemic blood elimination rate constant k_el; scan 2 after oral erlotinib (1/min)") # Results p. 141: 'k_el scan 2: 0.063 +/- 0.040 min-1' (Table 1 n = 5 mean = 0.0634)

    lvc_after <- fixed(log(2258.8))
    label("Central blood volume of distribution V_d; scan 2 after oral erlotinib (mL)") # Supplementary Table 3 n = 5 arithmetic mean of 2349, 2890, 1804, 2252, 1999 mL (SD 412.6 mL)

    # ---- Physiological liver parameters ----
    lv_liver <- fixed(log(1702.4))
    label("Physiological liver volume V_liver (mL)") # Supplementary Table 3 n = 5 arithmetic mean of 1851, 1870, 1580, 1533, 1678 mL (SD 153.7 mL; Vauthey 2002 method)

    fvasc_liver <- fixed(0.20)
    label("Hepatic vascular blood volume fraction in PET liver ROI (fraction)") # Methods Eq. 4: C_liver = (C_PET - 0.20 * C_blood) / 0.80

    # ---- Residual error (not reported by multir nonlinear least-squares fits) ----
    propSd <- fixed(0)
    label("Proportional residual SD on arterial blood concentration; not reported (fraction)") # Methods 'Modeling': multir nonlinear least squares; no residual SD reported

    propSd_Cliver <- fixed(0)
    label("Proportional residual SD on liver tissue concentration; not reported (fraction)") # Methods 'Modeling': multir nonlinear least squares; no residual SD reported

    propSd_Xbile <- fixed(0)
    label("Proportional residual SD on bile duct and gall bladder amount; not reported (fraction)") # Methods 'Modeling': multir nonlinear least squares; no residual SD reported
  })

  model({
    # 1. Scan-condition selection via CONMED_ERLOTINIB (0 = scan 1, 1 = scan 2)
    sel_before <- 1 - CONMED_ERLOTINIB
    sel_after <- CONMED_ERLOTINIB

    kinf_liver <- sel_before * kinf_liver_before + sel_after * kinf_liver_after
    keff_liver <- sel_before * keff_liver_before + sel_after * keff_liver_after
    kbile <- sel_before * exp(lkbile_before) + sel_after * exp(lkbile_after)
    kel <- sel_before * exp(lkel_before) + sel_after * exp(lkel_after)
    vc <- sel_before * exp(lvc_before) + sel_after * exp(lvc_after)
    v_liver <- exp(lv_liver)

    # Derived hepatic uptake clearance (mL/min, Methods & Figure 3 caption)
    cl_uptake <- kinf_liver * vc

    # 2. ODE system in radioactivity amounts (kBq), Methods Equations 1-3:
    #    central     = C_blood * V_d
    #    liver       = C_liver * V_liver
    #    gallbladder = X_bile
    d/dt(central) <- keff_liver * liver - (kinf_liver + kel) * central
    d/dt(liver) <- kinf_liver * central - (keff_liver + kbile) * liver
    d/dt(gallbladder) <- kbile * liver

    # 3. Observations (kBq/mL for blood and liver, kBq for bile duct + gall bladder)
    Cc <- central / vc
    Cliver <- liver / v_liver
    Xbile <- gallbladder

    # Raw PET liver ROI concentration including 20% hepatic vascular blood (Eq. 4 inverted)
    Cpet_liver <- (1 - fvasc_liver) * Cliver + fvasc_liver * Cc

    Cc ~ prop(propSd)
    Cliver ~ prop(propSd_Cliver)
    Xbile ~ prop(propSd_Xbile)
  })
}
