Daryaee_2017_CC292_rat <- function() {
  description <- paste(
    "Preclinical (rat). Mechanistic PK / target-occupancy / efficacy model of",
    "the irreversible covalent Bruton tyrosine kinase (Btk) inhibitor CC-292",
    "(AVL-292, spebrutinib) in female Lewis rats, linking plasma exposure to",
    "intracellular Btk engagement and to collagen-induced-arthritis (CIA)",
    "efficacy (Daryaee 2017). Three layers: (1) a dose-specific one-compartment",
    "oral PK fit (ESI Table S3; strongly non-linear PK fitted separately at 3,",
    "30 and 100 mg/kg and selected by the DOSE_CC292_MGKG covariate); (2) an",
    "ATP-competitive irreversible covalent Btk occupancy model with target",
    "turnover, where the active enzyme-substrate fraction btk_es decays under",
    "covalent inactivation and is replenished by first-order turnover, giving",
    "time-dependent occupancy TO = (1 + rho*t - ES)/(1 + rho*t) (ESI Eqs.",
    "S10-S16, Table 1 in vivo global fit); and (3) a CIA ankle-diameter",
    "disease-progression ODE whose logarithmic growth is suppressed by a",
    "sigmoidal target-occupancy vulnerability function (Eq. 3 / ESI Eq. S17).",
    "The free plasma concentration (fu = 0.08) drives occupancy. Deterministic",
    "least-squares fits with no reported IIV or residual error. Time in hours,",
    "oral doses in mg/kg into depot, plasma concentration in ng/mL, free",
    "concentration in nM, occupancy as a fraction, ankle diameter in mm."
  )
  reference <- paste(
    "Daryaee F, Zhang Z, Gogarty KR, Li Y, Merino J, Fisher SL, Tonge PJ.",
    "A quantitative mechanistic PK/PD model directly connects Btk target",
    "engagement and in vivo efficacy. Chem Sci. 2017;8(5):3434-3443.",
    "doi:10.1039/c6sc03306g"
  )
  vignette <- "Daryaee_2017_CC292_rat"
  units <- list(time = "h", dosing = "mg/kg", concentration = "ng/mL")

  compartmentData <- list(
    depot = list(analyte = "CC292", units = "mg/kg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "CC292", units = "mg/kg", specimen = "plasma", verified = TRUE),
    btk_es = list(
      analyte = "active Btk enzyme-substrate fraction ES",
      units = "fraction of total Btk",
      specimen = "blood cell",
      verified = TRUE
    ),
    ankle_diameter = list(analyte = "ankle diameter AD", units = "mm", specimen = "not applicable", verified = TRUE)
  )

  # ES is this paper's own algebraic enzyme-substrate turnover construct
  # (ESI Eqs. S10-S16); it is specific to this model, so it is declared here
  # rather than registered as a reusable compartment name.
  paper_specific_compartments <- c("btk_es", "ankle_diameter")

  covariateData <- list(
    DOSE_CC292_MGKG = list(
      description = "CC-292 oral dose per administration of the rat's treatment group (mg/kg)",
      units = "mg/kg",
      type = "continuous",
      notes = paste(
        "Selects the dose-specific one-compartment oral PK parameters of Daryaee",
        "2017 ESI Table S3: 30 mg/kg and 100 mg/kg use their own ka, kel and Vd;",
        "every other value (including 3 mg/kg and the untreated control group)",
        "takes the 3 mg/kg values. The dose-specific values were fitted to single",
        "3, 30 and 100 mg/kg oral doses (WinNonlin) and are not an exposure-response;",
        "do not interpolate to other doses. Reference: 3 mg/kg."
      ),
      source_name = "dose group (3, 30 or 100 mg/kg)"
    )
  )

  population <- list(
    species = "rat (female Lewis)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    sex_female_pct = 100,
    age_range = "6-8 weeks",
    disease_state = "collagen-induced arthritis (CIA); PK and target-occupancy arms in non-arthritic rats",
    dose_range = paste(
      "CC-292 3, 30 or 100 mg/kg by oral gavage: single dose (PK and target",
      "occupancy); once daily for 5 days (CIA efficacy). Untreated control: vehicle."
    ),
    notes = paste(
      "Btk occupancy seed parameters from Ramos human B-lymphocyte cell assays,",
      "re-optimised by a global fit of in vivo rat lymphocyte occupancy across",
      "all three doses (Table 1). Mean data fitted deterministically (WinNonlin,",
      "MATLAB, Mathematica); no IIV or residual error reported."
    )
  )

  paper_specific_parameters <- c("ltarget_occupancy50")

  ini({
    # One-compartment oral PK, dose-specific (ESI Table S3). Reference 3 mg/kg;
    # 30 and 100 mg/kg carry their own values. Fitted in WinNonlin.
    lka <- log(3.5); label("CC-292 absorption rate ka at 3 mg/kg (1/h)") # Table S3: ka 3 mg/kg = 3.5 1/h
    lkel <- log(1.0); label("CC-292 elimination rate kel at 3 mg/kg (1/h)") # Table S3: ke 3 mg/kg = 1.0 1/h
    lvc <- log(8); label("CC-292 apparent central volume Vd/F at 3 mg/kg (L/kg)") # Table S3: Vd/F 3 mg/kg = 8 L/kg
    lka_dose30 <- log(3.0); label("CC-292 absorption rate ka at 30 mg/kg (1/h)") # Table S3: ka 30 mg/kg = 3.0 1/h
    lkel_dose30 <- log(0.6); label("CC-292 elimination rate kel at 30 mg/kg (1/h)") # Table S3: ke 30 mg/kg = 0.6 1/h
    lvc_dose30 <- log(20); label("CC-292 apparent central volume Vd/F at 30 mg/kg (L/kg)") # Table S3: Vd/F 30 mg/kg = 20 L/kg
    lka_dose100 <- log(8.5); label("CC-292 absorption rate ka at 100 mg/kg (1/h)") # Table S3: ka 100 mg/kg = 8.5 1/h
    lkel_dose100 <- log(0.08); label("CC-292 elimination rate kel at 100 mg/kg (1/h)") # Table S3: ke 100 mg/kg = 0.08 1/h
    lvc_dose100 <- log(32); label("CC-292 apparent central volume Vd/F at 100 mg/kg (L/kg)") # Table S3: Vd/F 100 mg/kg = 32 L/kg

    # Plasma free fraction (measured in vitro), structural constant.
    fu <- fixed(0.08); label("CC-292 plasma free fraction (fraction)") # ESI Table S3 footnote: 'CC-292 is 92% protein bound', fu = 0.08

    # Btk occupancy with turnover: in vivo global fit across all 3 doses
    # (Table 1 'Output'); ATP-competitive irreversible covalent kinetics.
    lkd <- log(79); label("Apparent Btk dissociation constant Ki_app (nM)") # Table 1: K app i output = 79 nM
    lkinact <- log(2.5); label("Maximum covalent Btk inactivation rate k5 (1/h)") # Table 1: k5 output = 2.5 1/h
    lkm_s_ratio <- log(0.17); label("Km/[S] substrate-competition ratio M (unitless)") # Table 1: K M/[S] (M) output = 0.17
    lkdeg <- log(0.013); label("Btk target turnover rate rho (1/h)") # Table 1: rho output = 0.013 1/h

    # CIA ankle-diameter efficacy (Eq. 3 / ESI Eq. S17). k_inf from the
    # untreated-control fit; TO50 and n from the treated-group fit (Fig. 5b).
    lkgrow <- log(0.015); label("Disease-progression rate k_inf (1/h)") # p.3438 / Fig. 5b: k_inf = 0.015 log AD (1/h)
    ltarget_occupancy50 <- log(0.69); label("Target occupancy for 50% maximum efficacy TO50 (fraction)") # Fig. 5b: TO50 = 69% (fitted)
    hill <- 7; label("Target-occupancy vulnerability Hill coefficient n (unitless)") # Fig. 5b: n = 7 (fitted); cross-check Fig. 8 n = 6.8

    # Ankle diameters (mm), structural constants.
    lrbase <- fixed(log(6.8)); label("Healthy-rat ankle diameter AD0 (mm)") # p.3438: AD0 = 6.8 mm (healthy rats)
    lrbase_onset <- fixed(log(7.5)); label("Ankle diameter at disease onset AD(0) (mm)") # read by the maintainers from Figs. 5b, 5c, 7, 9: AD(0) = 7.5 mm at t = 0
  })

  model({
    # Dose-specific one-compartment oral PK (ESI Table S3); any dose other than
    # 30 or 100 mg/kg (including the untreated control) takes the 3 mg/kg values.
    ka <- exp(lka)
    kel <- exp(lkel)
    vc <- exp(lvc)
    if (DOSE_CC292_MGKG == 30) {
      ka <- exp(lka_dose30)
      kel <- exp(lkel_dose30)
      vc <- exp(lvc_dose30)
    }
    if (DOSE_CC292_MGKG == 100) {
      ka <- exp(lka_dose100)
      kel <- exp(lkel_dose100)
      vc <- exp(lvc_dose100)
    }

    kd <- exp(lkd)
    kinact <- exp(lkinact)
    km_s_ratio <- exp(lkm_s_ratio)
    kdeg <- exp(lkdeg)
    kgrow <- exp(lkgrow)
    target_occupancy50 <- exp(ltarget_occupancy50)
    rbase <- exp(lrbase)
    rbase_onset <- exp(lrbase_onset)

    # PK: dose in mg/kg into depot, Vd/F in L/kg -> central/vc = mg/L; x1000 = ng/mL
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central
    Cc <- central / vc * 1000

    # Free plasma CC-292 in nM. fu x Cc(ng/mL) x 1000 / MW, MW(CC-292) = 423.45
    # g/mol (C22H22FN5O3; from ESI demethylated CC-292 C21H20FN5O3 [M+H]+ 410.16
    # plus the removed CH2, CAS 1202757-89-8).
    Cc_unbound_nm <- fu * Cc * 1000 / 423.45

    # Btk occupancy with turnover (ESI Eqs. S10-S16). M = Km/[S]; the lumped
    # factors occ_beta and occ_k carry the substrate competition and covalent
    # trapping. ES starts at its no-drug steady state 1/(1 + M) (Eq. S13 at t = 0).
    occ_beta <- 1 + km_s_ratio + Cc_unbound_nm / kd * km_s_ratio
    occ_k <- kinact / occ_beta * (Cc_unbound_nm / kd) * km_s_ratio
    btk_es(0) <- 1 / (1 + km_s_ratio)
    d/dt(btk_es) <- kdeg / occ_beta - occ_k * btk_es
    target_occupancy <- (1 + kdeg * t - btk_es) / (1 + kdeg * t)

    # CIA ankle-diameter efficacy (Eq. 3 / ESI Eq. S17): logarithmic growth of
    # ankle diameter above the healthy value, suppressed by the sigmoidal Btk
    # vulnerability function. State starts at the disease-onset diameter.
    ankle_diameter(0) <- rbase_onset
    d/dt(ankle_diameter) <-
      kgrow *
      (1 - target_occupancy^hill / (target_occupancy^hill + target_occupancy50^hill)) *
      (ankle_diameter - rbase)

    # Deterministic mechanistic model: Daryaee 2017 fitted the mean profiles by
    # least squares (WinNonlin / MATLAB / Mathematica) and reports no IIV and no
    # residual error, so none is encoded (cf. vandenMaagdenberg_2025_a2ar_tme_qsp).
    # Cc (ng/mL), target_occupancy (fraction) and ankle_diameter (mm) are the
    # three observable outputs, returned as columns by rxode2::rxSolve().
  })
}
