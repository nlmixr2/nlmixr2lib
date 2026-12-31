Kosinsky_2018_antipdl1_radiotherapy_mouse_qsp <- function() {
  description <- paste(
    "Preclinical (mouse). QSP. Population quantitative systems pharmacology",
    "model of the cancer-immunity cycle and tumor size dynamics in CT26",
    "syngeneic BALB/c mice receiving fractionated or single-dose radiotherapy",
    "(RT) and/or anti-PD-L1/anti-PD-1 monoclonal antibody therapy. Nine ODE",
    "states: a fast radiotherapy beam-delivery input compartment (Gy),",
    "radiation-induced DNA double-strand breaks per cell (U), proliferating",
    "and radiation-damaged tumor volumes (TV, TVd; uL = mm^3),",
    "nondifferentiated and differentiated cytotoxic effector T cells (nTeff,",
    "dTeff), a PD-L1 immune-suppression state (0-1), and a one-compartment",
    "first-order-absorption PK model for intraperitoneal anti-PD-(L)1 mAb",
    "(depot and central in nmol; plasma Cc in nM). Inter-animal variability",
    "is encoded as a log-normal random effect on SL (T-cell tumor infiltration",
    "sensitivity to systemic antigen) with a combined additive plus",
    "proportional residual error model (Monolix combined1) on total tumor volume.",
    sep = " "
  )
  reference <- paste(
    "Kosinsky Y, Dovedi SJ, Peskov K, Voronova V, Chu L, Tomkinson H,",
    "Al-Huniti N, Stanski DR, Helmlinger G. Radiation and PD-(L)1 treatment",
    "combinations: immune response and dose optimization via a predictive",
    "systems model. J Immunother Cancer. 2018;6:17.",
    "doi:10.1186/s40425-018-0327-9. PMID 29486799; PMCID PMC5830328.",
    sep = " "
  )
  vignette <- "Kosinsky_2018_antipdl1_radiotherapy_mouse_qsp"

  paper_specific_parameters <- c("K_pdl", "K_tcd", "TVmax", "prod_dsb", "e_kill", "r_tum", "k_proliferation_nteff")
  units <- list(
    time = "day",
    dosing = "nmol (anti-PD-L1 mAb into depot); Gy (radiotherapy into rtBeam)",
    volume = "uL (tumor volume, 1 uL = 1 mm^3); L (mAb Vd)",
    concentration = "nM (anti-PD-L1 mAb plasma concentration)"
  )
  dosing <- c("depot", "rtBeam")

  covariateData <- list()

  compartmentData <- list(
    rtBeam = list(
      analyte = "Radiotherapy beam-delivery input compartment implementing R(t)",
      units = "Gy",
      specimen = "not applicable",
      verified = TRUE
    ),
    dsb = list(
      analyte = "Average radiation-induced DNA double-strand breaks per tumor cell (U)",
      units = "count/cell",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor = list(
      analyte = "Proliferating CT26 tumor volume (TV)",
      units = "uL",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_damaged = list(
      analyte = "Radiation-damaged non-proliferating pre-apoptotic tumor volume (TVd)",
      units = "uL",
      specimen = "tumor",
      verified = TRUE
    ),
    nTeff = list(
      analyte = "Nondifferentiated precursor effector T cells in tumor",
      units = "cells",
      specimen = "tumor",
      verified = TRUE
    ),
    dTeff = list(
      analyte = "Differentiated cytotoxic effector T cells in tumor",
      units = "cells",
      specimen = "tumor",
      verified = TRUE
    ),
    pdl1 = list(
      analyte = "PD-L1-mediated immune-suppression variable (0-1)",
      units = "fraction",
      specimen = "tumor",
      verified = TRUE
    ),
    depot = list(
      analyte = "Anti-PD-L1/anti-PD-1 mAb at intraperitoneal administration site",
      units = "nmol",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "Anti-PD-L1/anti-PD-1 mAb in plasma",
      units = "nmol",
      specimen = "plasma",
      verified = TRUE
    )
  )

  # Paper-mechanistic QSP compartments that are not in the canonical PK register;
  # depot, central, and tumor are canonical compartments.
  paper_specific_compartments <- c(
    "rtBeam",
    "dsb",
    "tumor_damaged",
    "nTeff",
    "dTeff",
    "pdl1"
  )

  population <- list(
    species = "mouse (BALB/c, CT26 syngeneic colon carcinoma)",
    n_subjects = 59L,
    n_studies = 1L,
    disease_state = "Subcutaneous CT26 syngeneic murine colon carcinoma (5e5 cells inoculated on Day 0)",
    dose_range = paste(
      "Calibration (Dovedi 2014): 5 x 2 Gy fractionated RT on Days 7-11 and/or",
      "anti-PD-L1 mAb (clone 10F.9G2) 10 mg/kg IP 3qw for up to 3 weeks",
      "initiated on Day 7, 12, or 19 (6 arms, 7-16 mice/arm, n = 59).",
      "External validation (Dovedi 2014, 2017): 7 Gy single dose or 3 x 4 Gy",
      "RT alone or with anti-PD-1 (clone RMP1-14) 10 mg/kg IP 3qw; 5 x 2 Gy +",
      "anti-PD-L1 +/- anti-CD8 depletion.",
      sep = " "
    ),
    notes = paste(
      "Model calibrated in Monolix (SAEM) to longitudinal tumor volumes in 59",
      "BALB/c mice across 6 treatment arms from Dovedi et al. 2014 (Cancer Res",
      "74:5458-5468); externally validated against Dovedi et al. 2017 (Clin",
      "Cancer Res 23:5514-5526) and anti-CD8 depletion and PD-L1 MFI datasets.",
      "RT was delivered at 0.80 Gy/min (1152 Gy/day) once tumors reached >=100",
      "mm^3 (Days 7-11 post-inoculation).",
      sep = " "
    )
  )

  ini({
    # ---- Tumor growth and baseline (Table 1; tv0 digitised from Figs S1F, S2) ----
    r_tum <- fixed(0.4); label("Intrinsic logistic tumor growth rate r (1/day)") # Table 1, r = 0.4 d^-1 (taken from ref 41)
    TVmax <- fixed(2500); label("Maximal tumor volume TVmax (uL)") # Table 1, TVmax = 2500 uL (taken from ref 41)
    kdeath <- fixed(0.01); label("Spontaneous tumor cell death rate d0 (1/day)") # Table 1, d0 = 0.01 d^-1 (assumed, ref 25)
    # Initial tumor volume at Day 0 is not printed in Table 1 or Section S2;
    # digitised from Figures S1F and S2A-F (~150 uL at Day 7, ~1050 uL at Day 20)
    # and verified against Table S2 control max DCm (46-47%) and dTeff (178-182).
    rbase_tumor <- fixed(15); label("Initial proliferating tumor volume at Day 0; figure-derived (uL)") # digitised from Figure S1F and Figure S2A-F (Day 0 -> 149 uL at Day 7)

    # ---- Effector T-cell recruitment, turnover, and tumor kill (Table 1) ----
    kin_nTeff <- 279; label("Maximal influx rate of nTeff cells kLN (cells/day)") # Table 1, kLN = 279 cells/d (RSE 8%, estimated)
    lec50_antigen_infiltration <- log(8.89); label("Sensitivity of nTeff tumor infiltration to systemic antigen SL (unitless)") # Table 1, SL = 8.89 (RSE 13%, estimated)
    k_proliferation_nteff <- fixed(3.0); label("nTeff proliferation rate constant kpro (1/day)") # Table 1, kpro = 3.0 d^-1 (ref 42)
    k_nteff_dteff <- fixed(3.2); label("nTeff differentiation rate constant kdif (1/day)") # Table 1, kdif = 3.2 d^-1 (assumed, ref 43)
    kel_nTeff <- fixed(0.2); label("nTeff elimination rate constant kel (1/day)") # Table 1, kel = 0.2 d^-1 (ref 42)
    k_apop_teff <- fixed(2.0); label("dTeff apoptosis rate constant kapo (1/day)") # Table 1, kapo = 2.0 d^-1 (ref 42)
    e_kill <- fixed(0.001); label("Tumor cell kill rate constant by dTeff e (1/(day*cell))") # Table 1, e = 0.001 d^-1 cell^-1 (assumed, refs 12, 25)

    # ---- Dendritic-cell maturation, PD-L1, and immune suppression (Table 1) ----
    K_pdl <- 478; label("Sensitivity of PD-L1 upregulation to dTeff count Kpdl (cells)") # Table 1, Kpdl = 478 cells (RSE 23%, estimated)
    kout_pdl1 <- fixed(1.0); label("PD-L1 upregulation rate constant kpdl (1/day)") # Table 1, kpdl = 1.0 d^-1 (assumed, ref 44)
    K_tcd <- fixed(0.2); label("Sensitivity of DC maturation to tumor cell death rate Ktcd (1/day)") # Table 1, Ktcd = 0.2 d^-1 (assumed, ref 17)
    ec50_antigen_suppressive_cell <- 30.5; label("Sensitivity of immune-suppressive cell accumulation to systemic antigen SR (unitless)") # Table 1, SR = 30.5 (RSE 12%, estimated)

    # ---- Radiotherapy linear-quadratic and DSB repair parameters (Table 1, Eq 8) ----
    radiosensitivity_linear <- 0.146; label("Linear component of radiation cell kill alpha (1/Gy)") # Table 1, alpha = 0.146 Gy^-1 (RSE 9%, estimated)
    abratio <- fixed(10); label("Linear-quadratic alpha/beta ratio for tumor cells (Gy)") # Supplement Section S2 Eq 7-8, alpha/beta = 10 (ref 21)
    prod_dsb <- fixed(19); label("DNA double-strand breaks formed per cell per Gy delta (count/Gy)") # Table 1, delta = 19 Gy^-1 (taken from ref 45)
    time_constant_dsb_repair <- fixed(0.02); label("DNA double-strand break repair time constant tau (day)") # Table 1, tau = 0.02 day (taken from ref 46)
    kdeath_tumor_damaged <- fixed(0.1725); label("Elimination rate constant of radiation-damaged tumor cells mu (1/day)") # Table 1, mu = 0.1725 d^-1 (calculated from 4-day half-life, ref 47)

    # ---- Anti-PD-L1 / anti-PD-1 mAb PK and target binding (Table 1) ----
    lvc <- fixed(log(0.003)); label("Anti-PD-(L)1 mAb volume of distribution Vd (L)") # Table 1, Vd = 0.003 L (estimated from ref 48)
    lka <- fixed(log(8.0)); label("Anti-PD-(L)1 mAb IP absorption rate constant ka (1/day)") # Table 1, ka = 8.0 d^-1 (estimated from ref 48)
    lkel <- fixed(log(0.15)); label("Anti-PD-(L)1 mAb plasma elimination rate constant kelmAB (1/day)") # Table 1, kelmAB = 0.15 d^-1 (estimated from ref 48)
    kd <- fixed(30); label("Anti-PD-(L)1 mAb binding affinity KD (nM)") # Table 1, KD = 30 nM (internal data)

    # ---- Inter-animal variability on SL (Table 1, Supplement Eq 21) ----
    # Monolix reports Omega_SL = 0.696 (RSE 10%) as the SD of eta_i on log(SL);
    # variance = 0.696^2 = 0.484416. Note Table 1 description prints a typo
    # 'Random effects on kLN', while the parameter symbol, Eq 21, Results, and
    # Fig S1C all assign the random effect to SL.
    etalec50_antigen_infiltration ~ 0.484416 # Table 1 Omega_SL = 0.696 SD (RSE 10%, Supplement Eq 21); variance = 0.696^2

    # ---- Combined residual error on total tumor volume (Table 1, Supplement Eq 22) ----
    addSd <- 21.2; label("Additive residual error SD on total tumor volume a (uL)") # Table 1, a = 21.2 uL (RSE 13%, estimated; Eq 22)
    propSd <- 0.176; label("Proportional residual error SD on total tumor volume b (fraction)") # Table 1, b = 0.176 (RSE 10%, estimated; Eq 22)
  })

  model({
    # Individual parameters
    SL <- exp(lec50_antigen_infiltration + etalec50_antigen_infiltration) # Supplement Eq 21: SL(i) = SL * exp(eta_i)
    vc <- exp(lvc)
    ka <- exp(lka)
    kel <- exp(lkel)

    # Quadratic DSB-interaction kill coefficient (Supplement Eqs 7-8)
    kappa <- 2 * (radiosensitivity_linear / abratio) / (prod_dsb^2 * time_constant_dsb_repair)

    # Fast beam-delivery rate constant (5000 /day, time constant 0.29 min << tau = 28.8 min)
    # so dosing amt = D Gy into rtBeam (either as bolus or as zero-order infusion at
    # rate = 1152 Gy/day = 0.80 Gy/min) produces radiation dose rate R_rt(t) with
    # integral equal to D Gy.
    k_rt <- 5000
    R_rt <- k_rt * rtBeam

    # Derived algebraic quantities (Supplement Eqs 6, 10-12, 17-20)
    tumor_vol <- tumor + tumor_damaged # Eq 6: TVtot = TV + TVd [uL = mm^3]
    tumor_vol_safe <- max(tumor_vol, 1e-12)
    TCD <- kdeath_tumor_damaged * tumor_damaged / tumor_vol_safe + e_kill * dTeff + kdeath # Eq 10 [1/day]
    DCm <- TCD^2 / (TCD^2 + K_tcd^2) # Eq 11 [fraction, 0-1]
    Agsys <- DCm * tumor_vol # Eq 12 [uL]
    Cc <- central / vc # Plasma anti-PD-(L)1 mAb concentration [nM = nmol/L]
    PDL1_unbound <- pdl1 / (1 + Cc / kd) # Eq 17 [fraction]
    ISC <- Agsys / (Agsys + ec50_antigen_suppressive_cell) # Eq 20 [fraction, 0-1]
    IAR <- (1 - PDL1_unbound) * (1 - ISC) # Eq 18 [fraction, 0-1]
    PDL1_mfi <- pdl1 / max(1 - pdl1, 1e-6) # Eq 19: relative PD-L1 MFI observable

    # ODE system (Supplement Eqs 3, 5, 9, 13, 14, 16 + 1-cmt IP mAb PK + RT input)
    d/dt(rtBeam) <- -k_rt * rtBeam
    d/dt(dsb) <- prod_dsb * R_rt - dsb / time_constant_dsb_repair # Eq 3: dU/dt
    d/dt(tumor) <- r_tum * tumor * (1 - tumor / TVmax) -
      (radiosensitivity_linear * R_rt + kappa * dsb^2) * tumor -
      (e_kill * dTeff + kdeath) * tumor # Eq 9: dTV/dt
    d/dt(tumor_damaged) <- (radiosensitivity_linear * R_rt + kappa * dsb^2) * tumor -
      kdeath_tumor_damaged * tumor_damaged # Eq 5: dTVd/dt
    d/dt(nTeff) <- kin_nTeff * Agsys / (Agsys + SL) +
      IAR * nTeff * (k_proliferation_nteff - k_nteff_dteff) -
      kel_nTeff * nTeff # Eq 13: dnTeff/dt
    d/dt(dTeff) <- IAR * nTeff * k_nteff_dteff - k_apop_teff * dTeff # Eq 14: ddTeff/dt
    d/dt(pdl1) <- kout_pdl1 * (dTeff / (dTeff + K_pdl) - pdl1) # Eq 16: dPD-L1/dt
    d/dt(depot) <- -ka * depot # IP mAb depot
    d/dt(central) <- ka * depot - kel * central # Plasma mAb central

    # Initial conditions at Day 0 (tumor cell inoculation)
    tumor(0) <- rbase_tumor

    # Observation and combined residual error model (Supplement Eq 22; Monolix combined1)
    tumor_vol ~ add(addSd) + prop(propSd) + combined1()
  })
}
