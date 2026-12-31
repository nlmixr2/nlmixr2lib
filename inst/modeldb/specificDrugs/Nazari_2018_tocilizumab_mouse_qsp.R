Nazari_2018_tocilizumab_mouse_qsp <- function() {
  description <- paste(
    "QSP. Preclinical (mouse, SCID with primary human HNSCC cancer stem cell xenograft).",
    "Multi-scale cellular and molecular mechanistic PK/PD model of IL-6-mediated,",
    "cancer stem cell (CSC)-driven head and neck squamous cell carcinoma (HNSCC)",
    "tumor growth and targeted anti-IL-6R therapy with tocilizumab (TCZ).",
    "Tracks three hierarchical tumor cell populations (CSCs, transient-amplifying",
    "progenitor cells, and terminally differentiated cells), autocrine tumor-secreted",
    "IL-6 binding to membrane-bound IL-6R on each cell type (enhancing CSC self-renewal",
    "probability and reducing death rates of all three populations), and two-compartment",
    "systemic TCZ pharmacokinetics (fitted to normal mice, Igawa 2010) coupled to",
    "competitive TCZ binding to tumor IL-6R.",
    "Free receptor pools (RS, RE, RD) follow the exact conservation laws of Equations",
    "(20)-(22) and S1 Appendix (RS = RTS*S - CS - CSI, etc.).",
    "Deterministic typical-value model with no between-subject variability or fitted",
    "residual error. Doses enter central (Is) in fmol (1 mg/kg in a 25 g mouse = 25 ug",
    "= 1.689e5 fmol at MW 148 kDa); zero dose reproduces the pre-treatment xenograft",
    "growth model identically."
  )
  reference <- paste(
    "Nazari F, Pearson AT, Nor JE, Jackson TL (2018).",
    "A mathematical model for IL-6-mediated, stem cell driven tumor growth and",
    "targeted treatment. PLoS Comput Biol 14(1):e1005920.",
    "doi:10.1371/journal.pcbi.1005920.",
    "Equations (1)-(24), Tables 1-5, and S1 Appendix (Tables S1-S2).",
    sep = " "
  )
  vignette <- "Nazari_2018_tocilizumab_mouse_qsp"

  paper_specific_parameters <- c(
    "a_out",
    "lsf_amplification_csc_progenitor",
    "lreceptor_il6_total_differentiated",
    "lreceptor_il6_total_progenitor",
    "lreceptor_il6_total_csc",
    "s_init"
  )
  units <- list(
    time = "day",
    dosing = "fmol",
    concentration = "mm^3 (tumor_vol); fmol (systemic/tumor TCZ and IL-6 amounts)"
  )

  # Paper-mechanistic HNSCC cellular and IL-6/IL-6R/TCZ molecular states with no
  # canonical role in data-raw/registers/compartments/. Systemic/tumor drug
  # pools use canonical `central` (Is), `peripheral1` (Ip), and `tumor` (I).
  paper_specific_compartments <- c(
    "csc",
    "progenitor",
    "differentiated",
    "il6",
    "il6_csc",
    "il6_progenitor",
    "il6_differentiated",
    "tcz_csc",
    "tcz_progenitor",
    "tcz_differentiated"
  )

  compartmentData <- list(
    central = list(
      analyte = "free tocilizumab (anti-IL-6R mAb; paper variable Is)",
      units = "fmol",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "free tocilizumab (anti-IL-6R mAb; paper variable Ip)",
      units = "fmol",
      specimen = "tissue",
      verified = TRUE
    ),
    tumor = list(
      analyte = "free tocilizumab in tumor microenvironment (paper variable I)",
      units = "fmol",
      specimen = "tumor",
      verified = TRUE
    ),
    csc = list(
      analyte = "HNSCC cancer stem cells (paper variable S)",
      units = "cells",
      specimen = "tumor",
      verified = TRUE
    ),
    progenitor = list(
      analyte = "HNSCC progenitor / transient-amplifying tumor cells (paper variable E)",
      units = "cells",
      specimen = "tumor",
      verified = TRUE
    ),
    differentiated = list(
      analyte = "HNSCC terminally differentiated tumor cells (paper variable D)",
      units = "cells",
      specimen = "tumor",
      verified = TRUE
    ),
    il6 = list(
      analyte = "free tumor-secreted IL-6 (paper variable L)",
      units = "fmol",
      specimen = "tumor",
      verified = TRUE
    ),
    il6_csc = list(
      analyte = "IL-6--IL-6R complex on cancer stem cells (paper variable CS)",
      units = "fmol",
      specimen = "tumor",
      verified = TRUE
    ),
    il6_progenitor = list(
      analyte = "IL-6--IL-6R complex on progenitor cells (paper variable CE)",
      units = "fmol",
      specimen = "tumor",
      verified = TRUE
    ),
    il6_differentiated = list(
      analyte = "IL-6--IL-6R complex on differentiated cells (paper variable CD)",
      units = "fmol",
      specimen = "tumor",
      verified = TRUE
    ),
    tcz_csc = list(
      analyte = "tocilizumab--IL-6R complex on cancer stem cells (paper variable CSI)",
      units = "fmol",
      specimen = "tumor",
      verified = TRUE
    ),
    tcz_progenitor = list(
      analyte = "tocilizumab--IL-6R complex on progenitor cells (paper variable CEI)",
      units = "fmol",
      specimen = "tumor",
      verified = TRUE
    ),
    tcz_differentiated = list(
      analyte = "tocilizumab--IL-6R complex on differentiated cells (paper variable CDI)",
      units = "fmol",
      specimen = "tumor",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "mouse (SCID IL-6+/+ with primary human HNSCC ALDH-high CD44-high CSC xenograft; normal mice for TCZ PK)",
    n_subjects = NA_integer_,
    n_studies = 2L,
    disease_state = "primary human head and neck squamous cell carcinoma (HNSCC) xenograft without human endothelial cells or scaffolds (Krishnamurthy 2014 [8])",
    dose_range = "1 mg/kg IV single dose for TCZ PK calibration (Igawa 2010 [53]); 1 and 5 mg/kg weekly for 7 weeks (and 1 mg/kg q7d/q14d/q21d/q28d) simulated starting when tumor volume reaches 125 mm^3",
    notes = paste(
      "Tumor growth calibrated to mean xenograft volume over days 50-121 (24 time points) after",
      "transplanting 1,000 primary human HNSCC ALDH-high CD44-high CSCs into SCID IL-6+/+ mice",
      "(Krishnamurthy 2014 [8], redrawn in Figure 3). Baseline primary tumor CSC proportion",
      "assumed 2.1% (normalized to 1% in Figure 5B; S1 Appendix). Two-compartment TCZ PK",
      "calibrated to single-dose 1 mg/kg IV plasma profiles in normal mice (Igawa 2010 [53],",
      "Figure 4 and Table 5). Deterministic model; subject count not tabulated in source."
    )
  )

  ini({
    # --- Two-compartment TCZ PK parameters (Table 5; estimated from Igawa 2010 [53]) ---
    lk12 <- log(14.30); label("Central-to-peripheral and central-to-tumor TCZ transfer rate k12 (1/day)") # Table 5: k12 = 14.30 day^-1 (Estimated)
    lk21 <- log(5.55);  label("Peripheral-to-central and tumor-to-central TCZ transfer rate k21 (1/day)") # Table 5: k21 = 5.55 day^-1 (Estimated)
    lkel <- log(0.004); label("TCZ elimination rate constant from central compartment kel (1/day)") # Table 5: kel = 0.004 day^-1 (Estimated)

    # --- TCZ--IL-6R binding parameters (S1 Appendix Table S2; literature values) ---
    lkon_tcz <- fixed(log(8.5));  label("Volume-normalized TCZ--IL-6R association rate constant kfI*VolT (uL/fmol/day)") # S1 Appendix Table S2: kfI = 8.5/VolT fmol^-1 day^-1 [1]
    lkoff_tcz <- fixed(log(21.6)); label("TCZ--IL-6R dissociation rate constant krI (1/day)") # S1 Appendix Table S2: krI = 21.6 day^-1 (lens.org/092-218-642-694-833)

    # --- Tumor cell kinetics (Tables 2 and 3) ---
    a_out        <- fixed(2);                 label("Progenitor-to-differentiated division amplification factor Aout (unitless)") # Table 2: Aout = 2 [26]
    lsf_amplification_csc_progenitor        <- log(2);                   label("Stem-to-progenitor amplification factor Ain (unitless)") # Table 3: Ain = 2 (Best fit to data)
    lkgrow_csc     <- fixed(log(0.6));          label("Cancer stem cell division rate alphaS (1/day)") # Table 2: alphaS = 0.6 day^-1 [19, 40]
    lkgrow_progenitor     <- fixed(log(log(2) / 1.04)); label("Progenitor cell differentiation rate alphaE (1/day)") # Table 2: alphaE = log(2)/1.04 day^-1 [19, 40]
    lkdeath_max_csc     <- fixed(log(1.5 * 0.6 * 0.014)); label("Maximum cancer stem cell death rate deltaS (1/day)") # Table 3: deltaS = 1.5*alphaS*PSmin* = 0.0126 day^-1 (Assumed, based on mathematical analysis)
    lkdeath_max_progenitor     <- fixed(log(0.0612));       label("Maximum progenitor cell death rate deltaE (1/day)") # Table 3: deltaE = 0.0612 day^-1 (Assumed to be the same as deltaD)
    lkdeath_max_differentiated     <- fixed(log(0.0612));       label("Maximum differentiated cell death rate deltaD (1/day)") # Table 3: deltaD = 0.0612 day^-1 (Selected from range in [17, 27, 41, 42])

    # --- CSC self-renewal probability parameters (Tables 2 and 3; Eqs 5-6) ---
    ps_min_star  <- fixed(0.014);       label("Minimum CSC self-renewal probability without IL-6 PSmin* (fraction)") # Table 2: PSmin* = 0.014 [17]
    ps_max       <- fixed(0.90);        label("Maximum CSC self-renewal probability PSmax (fraction)") # Table 2: PSmax = 0.90
    lic50_self_renewal_csc        <- log(728455);        label("Half-maximal niche stem cell count PNs (unitless)") # Table 3: PNs = 728455 dimensionless (Best fit to data)
    hill_niche   <- fixed(2.6);         label("Hill exponent for niche regulation of CSC self-renewal n (unitless)") # Table 3: n = 2.6 (Assumed)
    lemax_il6_ps_min        <- log(0.04);          label("IL-6 modulation factor on minimum CSC self-renewal muS (unitless)") # Table 3: mu = 0.04 (Best fit to data)
    lslope_inhibition_il6   <- log(2.38);          label("IL-6 pro-survival effect parameter on tumor cell death gamma_i (unitless)") # Table 3: gamma_i = 2.38 (Best fit to data)

    # --- IL-6 secretion, decay, receptor density, and binding (Tables 2 and 3) ---
    lkon_il6      <- fixed(log(2.35));      label("IL-6 to IL-6R association rate constant kf (1/fmol/day)") # Table 2: kf = 2.35 fmol^-1 day^-1 [43]
    lkoff_il6      <- fixed(log(2.24));      label("IL-6 to IL-6R dissociation rate constant kr (1/day)") # Table 2: kr = 2.24 day^-1 [15, 43]
    lkdeg_il6  <- fixed(log(0.4152));    label("Natural decay rate constant of IL-6 lambda_L (1/day)") # Table 2: lambda = 0.4152 day^-1 [44]
    # Kept on the natural scale so the IL-6-free simulation (rho = 0; Figs 5A, 6) can be run directly
    ksyn_il6_cell      <- fixed(7e-7);           label("Tumor cell IL-6 secretion rate rho (fmol/cell/day)") # Table 2: rho = 7e-7 fmol/cell/day [45-47]
    lkint_il6      <- log(24.95);            label("IL-6--IL-6R complex internalization and receptor recycling rate kp (1/day)") # Table 3: kp = 24.95 day^-1 (Best fit to data)
    lreceptor_il6_total_csc        <- fixed(log(1.66e-6));   label("Total IL-6 receptors per cancer stem cell RTS (fmol/cell)") # Table 2: RTS = 1.66e-6 fmol/cell [48-51]
    lreceptor_il6_total_progenitor        <- fixed(log(1.66e-6 / 8)); label("Total IL-6 receptors per progenitor cell RTE (fmol/cell)") # Table 2: RTE = (1/8)*RTS = 2.075e-7 fmol/cell [8]
    lreceptor_il6_total_differentiated        <- fixed(log(1.66e-6 / 8)); label("Total IL-6 receptors per differentiated cell RTD (fmol/cell)") # Table 2: RTD = (1/8)*RTS = 2.075e-7 fmol/cell [8]

    # --- Experimental initial condition (Methods, Estimating baseline parameter values) ---
    s_init       <- fixed(1000); label("Initial transplanted HNSCC cancer stem cells S(0) (unitless)") # Methods: S(0) = 1000 cells, E(0) = D(0) = 0

    # --- Residual error (deterministic QSP model; not reported in paper) ---
    propSd_tumor_vol <- fixed(0); label("Proportional residual SD on tumor volume; not reported in source (fraction)") # Deterministic QSP model calibrated by Pearson chi-squared sweep; no residual error fitted
  })

  model({
    # 1. Back-transform parameters
    k12        <- exp(lk12)
    k21        <- exp(lk21)
    kel        <- exp(lkel)
    kf_tcz_vol <- exp(lkon_tcz)
    koff_tcz     <- exp(lkoff_tcz)

    sf_amplification_csc_progenitor       <- exp(lsf_amplification_csc_progenitor)
    kgrow_csc    <- exp(lkgrow_csc)
    kgrow_progenitor    <- exp(lkgrow_progenitor)
    kdeath_max_csc    <- exp(lkdeath_max_csc)
    kdeath_max_progenitor    <- exp(lkdeath_max_progenitor)
    kdeath_max_differentiated    <- exp(lkdeath_max_differentiated)

    ic50_self_renewal_csc       <- exp(lic50_self_renewal_csc)
    emax_il6_ps_min       <- exp(lemax_il6_ps_min)
    slope_inhibition_il6  <- exp(lslope_inhibition_il6)

    kon_il6     <- exp(lkon_il6)
    koff_il6     <- exp(lkoff_il6)
    kdeg_il6 <- exp(lkdeg_il6)
    kint_il6     <- exp(lkint_il6)
    receptor_il6_total_csc       <- exp(lreceptor_il6_total_csc)
    receptor_il6_total_progenitor       <- exp(lreceptor_il6_total_progenitor)
    receptor_il6_total_differentiated       <- exp(lreceptor_il6_total_differentiated)

    # 2. Tumor cell total, volume (uL = mm^3; 1 cell = 1e-6 uL, S1 Appendix Table S2),
    #    and volume-dependent TCZ association rate
    cells_total <- max(csc + progenitor + differentiated, 1e-12)
    vol_t       <- cells_total * 1e-6
    kon_tcz      <- kf_tcz_vol / vol_t

    # 3. Fractional receptor occupancies (Eq 2 and S1 Appendix)
    #    Guards prevent 0/0 at t = 0 when progenitor(0) = differentiated(0) = 0
    phi_s     <- ifelse(csc > 1e-12, il6_csc / (receptor_il6_total_csc * csc), 0)
    phi_e     <- ifelse(progenitor > 1e-12, il6_progenitor / (receptor_il6_total_progenitor * progenitor), 0)
    phi_d     <- ifelse(differentiated > 1e-12, il6_differentiated / (receptor_il6_total_differentiated * differentiated), 0)
    phi_s_tcz <- ifelse(csc > 1e-12, tcz_csc / (receptor_il6_total_csc * csc), 0)

    # 4. CSC self-renewal probability (Eqs 5-6)
    ps_min <- emax_il6_ps_min * (ps_max - ps_min_star) * phi_s + ps_min_star
    csc_pos <- max(csc, 0)
    p_s    <- (ps_max - ps_min) * (ic50_self_renewal_csc^hill_niche / (ic50_self_renewal_csc^hill_niche + csc_pos^hill_niche)) + ps_min

    # 5. Proliferation and death rates (Eqs 1, 3, 4, 14-19)
    kdeath_s <- kdeath_max_csc / (1 + slope_inhibition_il6 * phi_s)
    kdeath_e <- kdeath_max_progenitor / (1 + slope_inhibition_il6 * phi_e)
    kdeath_d <- kdeath_max_differentiated / (1 + slope_inhibition_il6 * phi_d)

    prol_s  <- kgrow_csc * p_s * csc
    prol_e  <- sf_amplification_csc_progenitor * kgrow_csc * (1 - p_s) * csc - kgrow_progenitor * progenitor
    prol_d  <- a_out * kgrow_progenitor * progenitor

    death_s <- kdeath_s * csc
    death_e <- kdeath_e * progenitor
    death_d <- kdeath_d * differentiated

    # 6. Free IL-6 receptors by exact receptor conservation (Eqs 20-22; S1 Appendix)
    rs_unbound <- receptor_il6_total_csc * csc - il6_csc - tcz_csc
    re_unbound <- receptor_il6_total_progenitor * progenitor - il6_progenitor - tcz_progenitor
    rd_unbound <- receptor_il6_total_differentiated * differentiated - il6_differentiated - tcz_differentiated

    # 7. Two-compartment TCZ PK (Eq 23; states in fmol)
    d/dt(central)     <- -k12 * central + k21 * peripheral1 - kel * central
    d/dt(peripheral1) <-  k12 * central - k21 * peripheral1

    # 8. Tumor free TCZ (Eq 24; S1 Appendix)
    d/dt(tumor) <- -kon_tcz * tumor * (rs_unbound + re_unbound + rd_unbound) +
      koff_tcz * (tcz_csc + tcz_progenitor + tcz_differentiated) +
      k12 * central - k21 * tumor

    # 9. Cancer cell populations (Eqs 1, 3, 4; S1 Appendix)
    d/dt(csc)            <- prol_s - death_s
    d/dt(progenitor)     <- prol_e - death_e
    d/dt(differentiated) <- prol_d - death_d

    # 10. Free tumor-secreted IL-6 (Eq 7; S1 Appendix)
    d/dt(il6) <- -kon_il6 * il6 * (rs_unbound + re_unbound + rd_unbound) +
      koff_il6 * (il6_csc + il6_progenitor + il6_differentiated) -
      kdeg_il6 * il6 + ksyn_il6_cell * (csc + progenitor + differentiated)

    # 11. IL-6--IL-6R complexes (Eqs 11-13; S1 Appendix)
    #     Using RS + CS + CSI = RTS * S, the cell-death receptor-loss term
    #     (CS / (RS + CS + CSI)) * RTS * DS simplifies identically to kdeath_s * CS
    #     with no 0/0 singularity when E(0) = D(0) = 0.
    d/dt(il6_csc)            <- kon_il6 * il6 * rs_unbound - koff_il6 * il6_csc - kint_il6 * il6_csc - kdeath_s * il6_csc
    d/dt(il6_progenitor)     <- kon_il6 * il6 * re_unbound - koff_il6 * il6_progenitor - kint_il6 * il6_progenitor - kdeath_e * il6_progenitor
    d/dt(il6_differentiated) <- kon_il6 * il6 * rd_unbound - koff_il6 * il6_differentiated - kint_il6 * il6_differentiated - kdeath_d * il6_differentiated

    # 12. TCZ--IL-6R complexes (S1 Appendix)
    d/dt(tcz_csc)            <- kon_tcz * tumor * rs_unbound - koff_tcz * tcz_csc - kdeath_s * tcz_csc
    d/dt(tcz_progenitor)     <- kon_tcz * tumor * re_unbound - koff_tcz * tcz_progenitor - kdeath_e * tcz_progenitor
    d/dt(tcz_differentiated) <- kon_tcz * tumor * rd_unbound - koff_tcz * tcz_differentiated - kdeath_d * tcz_differentiated

    # 13. Initial conditions (Methods: S(0) = 1000, all other states 0)
    csc(0) <- s_init

    # 14. Derived outputs and primary observation
    tumor_vol  <- vol_t                              # mm^3 (= uL; 1e6 cells = 1 mm^3)
    csc_pct    <- 100 * csc / cells_total            # % CSCs in tumor
    tcz_plasma <- central                            # fmol free TCZ in systemic circulation (Is)
    tcz_tumor  <- tumor                              # fmol free TCZ in tumor (I)

    tumor_vol ~ prop(propSd_tumor_vol)
  })
}
