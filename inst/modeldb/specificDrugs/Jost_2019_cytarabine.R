Jost_2019_cytarabine <- function() {
  description <- paste(
    "Two-compartment intravenous cytarabine (Ara-C) PK model coupled to a",
    "one-transit-compartment extended Friberg myelosuppression NLME model",
    "(model M10 with steady-state initial condition I1) describing white blood",
    "cell (WBC) dynamics during consolidation therapy in adults with acute",
    "myeloid leukemia (AML). Ara-C suppresses bone marrow progenitor",
    "proliferation via a log-linear pharmacodynamic effect E = slope * ln(1 + C_uM)",
    "and modulates the endogenous rebound feedback exponent gamma by",
    "S(C_uM) = 1 + ln(1 + C_uM), capturing the faster WBC recovery observed",
    "with dense day-1/2/3 (D123) schedules compared with day-1/3/5 (D135).",
    sep = " "
  )
  reference <- paste(
    "Jost F, Schalk E, Rinke K, Fischer T, Sager S. (2019).",
    "Mathematical models for cytarabine-derived myelosuppression in acute myeloid leukaemia.",
    "PLoS ONE 14(7):e0204540. doi:10.1371/journal.pone.0204540",
    "(PMID 31260449; PMCID PMC6602180).",
    "High-dose Ara-C PK parameters were estimated by naive pooling of 86",
    "concentration-time measurements digitized from Figure 2 of Kern W, Schleyer E,",
    "Unterhalt M, Wormann B, Buchner T, Hiddemann W. (1997).",
    "Cancer 79(1):59-68. doi:10.1002/(SICI)1097-0142(19970101)79:1<59::AID-CNCR9>3.0.CO;2-H.",
    sep = " "
  )
  vignette <- "Jost_2019_cytarabine"
  units <- list(
    time = "day",
    dosing = "mg",
    concentration = "mg/L",
    wbc = "10^9/L"
  )

  covariateData <- list()

  compartmentData <- list(
    central = list(
      analyte = "cytarabine",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "cytarabine",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    ),
    precursor1 = list(
      analyte = "proliferating white blood cell progenitors",
      units = "10^9/L",
      specimen = "not applicable",
      verified = TRUE
    ),
    precursor2 = list(
      analyte = "maturing white blood cell progenitors",
      units = "10^9/L",
      specimen = "not applicable",
      verified = TRUE
    ),
    circ = list(
      analyte = "white blood cells",
      units = "10^9/L",
      specimen = "whole blood",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 23L,
    n_studies = 1L,
    age_median = "62 years",
    sex_female_pct = 39.1,
    bsa_range = "1.61-2.07 m^2",
    disease_state = paste(
      "Adults with acute myeloid leukemia (AML) in complete remission after",
      "7+3 induction therapy, receiving consolidation cytarabine without G-CSF",
      "support (19/23 de novo AML, 9/19 FAB-M2, 12/20 intermediate cytogenetic risk)",
      sep = " "
    ),
    dose_range = paste(
      "Intermediate-dose (1 g/m^2, d135, 15 cycles) or high-dose (3 g/m^2,",
      "D135 23 cycles, D123 2 cycles, D12 2 cycles) IV cytarabine infused over",
      "3 h twice daily; 42 consolidation cycles across 23 patients (1, 2, or 3",
      "consecutive cycles in 9, 9, and 5 patients)",
      sep = " "
    ),
    regions = "Germany (Magdeburg University Hospital, 2008-2015)",
    pk_cohort = paste(
      "11 refractory acute leukemia patients from Kern et al. (1997),",
      "86 digitized plasma Ara-C concentrations during 3 g/m^2 q12h 3-h IV",
      "infusions on days 1 and 8 (assumed BSA = 1.78 m^2)",
      sep = " "
    ),
    notes = paste(
      "Methods (Clinical data & personalisation) and S3 Table.",
      "NLME estimation (S4 Table) used the 42 cycle-wise consolidation records",
      "(1119 WBC observations in S1 File, NONMEMtableAMLcyclewise181210.csv)",
      "with NONMEM 7.4 FOCEi. Doses are supplied as BSA-adjusted amounts in mg",
      "with 3-h (0.125 day) IV infusions into central.",
      sep = " "
    )
  )

  ini({
    # -------------------------------------------------------------------------
    # Two-compartment high-dose cytarabine PK -- Table 2 ('Ours' column),
    # naive-pooled fit to 86 concentrations from Kern et al. (1997) Fig 2,
    # held constant during PD NLME estimation (Methods: 'Development of PK
    # Model'). Rates converted from L/h to L/day (* 24). Table 2 values (not
    # S3 Table, which has a 10x decimal typo on k21) reproduce both S4 Table
    # recovery times (trec123 = 20.35 d, trec135 = 23.96 d) and the exact
    # NONMEM FOCEi objective function (-348.51 vs -348.49).
    # -------------------------------------------------------------------------
    lcl <- fixed(log(154.225 * 24)); label("Cytarabine total clearance (L/day)")          # Table 2 (Ours): CL = 154.225 L/h * 24 h/day (k10 = 4.0955 1/h, RSE 15.09%)
    lvc <- fixed(log(37.6571));      label("Cytarabine central volume of distribution (L)")    # Table 2 (Ours): Vc = 37.6571 L (RSE 21.30%)
    lq  <- fixed(log(4.1761 * 24));  label("Cytarabine intercompartmental clearance (L/day)")  # Table 2 (Ours): Q = 4.1761 L/h * 24 h/day (k12 = 0.1109 1/h, RSE 67.64%)
    lvp <- fixed(log(7.7825));       label("Cytarabine peripheral volume of distribution (L)") # Table 2 (Ours): Vp = 7.7825 L (k21 = 0.5366 1/h, RSE 69.50%)

    # -------------------------------------------------------------------------
    # Mature circulating leukocyte apoptosis rate -- S3 Table, held constant
    # per Methods ('Mature cells xma die by apoptosis with a death rate
    # constant kma... we fixed kma to a constant value').
    # -------------------------------------------------------------------------
    lkdeath_circ <- fixed(log(2.3765)); label("Mature circulating WBC apoptosis rate constant k_ma (1/day)") # S3 Table: Death rate k_ma = 2.3765 1/day

    # -------------------------------------------------------------------------
    # Extended Friberg myelosuppression PD -- S4 Table, model M10 (with I1),
    # NONMEM 7.4 FOCEi on 42 AML consolidation cycles (1119 WBC observations).
    # -------------------------------------------------------------------------
    lrbase <- log(5.1939);  label("Baseline circulating WBC count B (10^9/L)")                  # S4 Table, M10 (with I1): B = 5.1939 10^9/L (RSE 9%)
    lktr   <- log(0.19383); label("WBC maturation transition rate constant k_tr (1/day)")       # S4 Table, M10 (with I1): k_tr = 0.19383 1/day (RSE 4%)
    lpow_feedback <- log(0.46885); label("Feedback exponent gamma on (B / x_ma) (unitless)")           # S4 Table, M10 (with I1): gamma = 0.46885 (RSE 5%)
    lslope <- log(5.5101);  label("Log-linear pharmacodynamic slope on Ara-C (L/umol)")         # S4 Table, M10 (with I1): slope = 5.5101 L/umol (RSE 7%)

    # Inter-individual variability -- S4 Table, M10 (with I1), log-normal IIV
    # reported as CV% (RSE%); converted via omega^2 = log(CV^2 + 1).
    etalrbase ~ log(0.349^2 + 1) # S4 Table, M10 (with I1): IIV B = 34.9% CV (RSE 10%)
    etalktr   ~ log(0.217^2 + 1) # S4 Table, M10 (with I1): IIV k_tr = 21.7% CV (RSE 16%)
    etalpow_feedback ~ log(0.366^2 + 1) # S4 Table, M10 (with I1): IIV gamma = 36.6% CV (RSE 23%)
    etalslope ~ log(0.343^2 + 1) # S4 Table, M10 (with I1): IIV slope = 34.3% CV (RSE 14%)

    # Residual error -- S4 Table, M10 (with I1): 'Proportional = 0.109 (10)'.
    # Verified against the published NONMEM dataset (S1 File) as NONMEM $SIGMA
    # variance 0.109 (SD = sqrt(0.109) = 0.33015; FOCEi OFV = -348.51 vs -348.49).
    propSd_WBC <- sqrt(0.109); label("Proportional residual error SD on circulating WBC count (fraction)") # S4 Table, M10 (with I1): Proportional = 0.109 (RSE 10%), variance -> SD = 0.33015
  })

  model({
    # 1. Individual parameters
    cl    <- exp(lcl)
    vc    <- exp(lvc)
    q     <- exp(lq)
    vp    <- exp(lvp)
    kdeath_circ  <- exp(lkdeath_circ)

    rbase <- exp(lrbase + etalrbase)
    ktr   <- exp(lktr   + etalktr)
    pow_feedback <- exp(lpow_feedback + etalpow_feedback)
    slope <- exp(lslope + etalslope)

    # 2. PK micro-constants (1/day)
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # 3. Two-compartment IV cytarabine PK (Equations 1-2, 8-9)
    # Doses enter central in mg as 3-h (0.125 day) IV infusions.
    d/dt(central)     <- -(kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Cytarabine plasma concentration in mg/L (= ug/mL) and molar concentration
    # in umol/L using Ara-C molecular weight MM_cyt = 243.217 g/mol (S3 Table):
    # (mg/L) / (g/mol) * 1000 = umol/L. Non-negativity guards protect ODE
    # integration from solver noise undershoots in extreme stochastic draws
    # without altering any positive trajectory.
    Cc    <- central / vc
    Cc_uM <- max(Cc, 0) * 1000 / 243.217

    # 4. Extended Friberg myelosuppression PD (Equations 3-7, Table 1 M10)
    # Log-linear primary PD effect E and secondary feedback scaling S(x1).
    edrug   <- slope * log(1 + Cc_uM)
    s_pd    <- 1 + log(1 + Cc_uM)
    fb      <- (rbase / max(circ, 1e-6))^(pow_feedback * s_pd)
    xpr_pos <- max(precursor1, 0)

    # Compartment ordering matches S1/S2 NONMEM CSVs (CMT 1 = central, 5 = circ):
    # precursor1 = x_pr (proliferating), precursor2 = x_tr,1 (transit), circ = x_ma (mature WBC).
    d/dt(precursor1) <- ((1 - edrug) * ktr * fb - ktr) * xpr_pos
    d/dt(precursor2) <- ktr * (xpr_pos - precursor2)
    d/dt(circ)       <- ktr * precursor2 - kdeath_circ * circ

    # 5. Steady-state initial conditions I1 (Equations 13-14)
    precursor1(0) <- rbase * kdeath_circ / ktr
    precursor2(0) <- rbase * kdeath_circ / ktr
    circ(0)       <- rbase

    # 6. Observations and error model
    WBC <- circ
    WBC ~ prop(propSd_WBC)
  })
}
