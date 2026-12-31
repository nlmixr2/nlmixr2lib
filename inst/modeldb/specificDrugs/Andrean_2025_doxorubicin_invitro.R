Andrean_2025_doxorubicin_invitro <- function() {
  description <- paste(
    "In vitro (MM1R human multiple myeloma cell line). Mechanistic cellular",
    "PK/PD model of doxorubicin (DOXO) uptake, P-glycoprotein-mediated",
    "nonlinear efflux, irreversible DNA binding with first-order decay/dilution,",
    "and logistic cell growth with saturable DNA-bound-doxorubicin killing",
    "(Andrean 2025 Eqs. 1-4). The 3-compartment cellular PK sub-model",
    "(extracellular conc_dox, free cytosolic intracellular_free, and DNA-bound",
    "intracellular_bound, all in nM) is taken from Doshmanziari et al. (2023)",
    "and extended with first-order bound-drug decay/dilution (kdecay = gamma).",
    "DNA-bound doxorubicin drives saturable cell death kd = emax * xb / (ec50 + xb)",
    "opposing logistic proliferation of MM1R living cells (state cells, in cells;",
    "default baseline lrbase set to the control N0 = 10370 cells from Table 2).",
    "A timed drug exposure is a bolus of the applied medium concentration (nM)",
    "into conc_dox followed by media replacement via evid = 5, amt = 0 on",
    "conc_dox at the end of the 3 h exposure; alternative initial cell counts",
    "are set via evid = 5 on cells. Deterministic ODE model fitted by MAP",
    "nonlinear least squares; no IIV or residual-error model was estimated.",
    sep = " "
  )
  reference <- paste(
    "Andrean D, Da Ros F, Mazzucato M, Pedersen MG, Visentin R (2025).",
    "Doxorubicin PK/PD modeling in multiple myeloma: towards in silico trials.",
    "Biol Direct 20:33.",
    "doi:10.1186/s13062-025-00626-x.",
    "PK sub-model parameters taken from Doshmanziari R, Da Ros F, Mazzucato M,",
    "Pedersen MG, Visentin R (2023) IEEE Trans Biomed Eng p. 1-10,",
    "doi:10.1109/TBME.2023.3324017 (tabulated in Andrean 2025 Table 1).",
    sep = " "
  )
  vignette <- "Andrean_2025_doxorubicin_invitro"

  units <- list(
    time = "h",
    dosing = "nM",
    concentration = "nM"
  )

  # The three cellular doxorubicin states follow the McKenna_2017_doxorubicin_*_pk
  # precedent (well medium conc_dox, free cytosolic intracellular_free, and
  # DNA-bound intracellular_bound). The living cell-count state uses the
  # canonical compartment name `cells`.
  paper_specific_compartments <- c("conc_dox", "intracellular_unbound", "intracellular_bound")
  paper_specific_parameters <- c("lk_intracellular_unbound_intracellular_bound", "lk_conc_dox_intracellular_unbound")

  dosing <- c("conc_dox", "cells")

  compartmentData <- list(
    conc_dox = list(
      analyte = "doxorubicin",
      units = "nM",
      specimen = "culture medium",
      verified = TRUE
    ),
    intracellular_unbound = list(
      analyte = "doxorubicin (free cytosolic)",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    intracellular_bound = list(
      analyte = "doxorubicin (DNA-bound)",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    cells = list(
      analyte = "living MM1R multiple myeloma cells",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "in vitro (MM1R human multiple myeloma cell line)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    disease_state = paste(
      "multiple myeloma (MM1R human cell line, ATCC).",
      "Groups of 5.6e5 cells were exposed to 0 (control), 10, 20, 40, 50, 200,",
      "450, or 900 nM doxorubicin for 3 h in RPMI 1640 + 10% FBS, rinsed, and",
      "seeded at 1e4 cells/well (4 wells per concentration) in 96-well plates.",
      "CFDA-SE fluorescence (TECAN) was converted to living cell counts every",
      "24 h up to 456 h (4-28 replicate samples per time point; control had ~3x",
      "as many samples as treated arms)."
    ),
    dose_range = "0 (control), 10, 20, 40, 50, 200, 450, and 900 nM doxorubicin for 3 h",
    cell_line = "MM1R (ATCC)",
    culture = "RPMI 1640 medium supplemented with 10% FBS and penicillin/streptomycin; 96-well plates (VE = 100 uL, VI = 0.07 uL)",
    notes = paste(
      "PK parameters (Table 1) were taken from Doshmanziari et al. (2023)",
      "without re-fitting. PD parameters (kp, theta, Kdmax, XBHS), bound-drug",
      "decay (gamma), and per-arm initial cell counts (N0) were estimated",
      "simultaneously by MAP nonlinear least squares (MATLAB lsqnonlin) on",
      "averaged cell counts with 3x weighting on control data and bootstrap",
      "uncertainty (Table 2)."
    )
  )

  ini({
    # Cellular PK sub-model parameters (Andrean 2025 Table 1, taken from Doshmanziari 2023 [12])
    lvmax <- fixed(log(1.65e4))  ; label("Maximum P-gp-mediated efflux velocity Vmax, taken from Doshmanziari 2023 (nM/h)")  # Table 1, Vmax = 1.65e4 nM/h
    lkm   <- fixed(log(464))     ; label("DNA-bound doxorubicin threshold concentration for P-gp efflux kth, taken from Doshmanziari 2023 (nM)")  # Table 1, kth = 464 nM
    lk_conc_dox_intracellular_unbound  <- fixed(log(5.63e-4)) ; label("Extracellular-to-free-intracellular uptake rate constant kFE, taken from Doshmanziari 2023 (1/h)")  # Table 1, kFE = 5.63e-4 1/h
    lk_intracellular_unbound_intracellular_bound  <- fixed(log(1.22))    ; label("Free-to-DNA-bound intracellular binding rate constant KBF, taken from Doshmanziari 2023 (1/h)")  # Table 1, KBF = 1.22 1/h
    lv_medium <- fixed(log(100))     ; label("Extracellular culture-medium volume VE, taken from Doshmanziari 2023 (uL)")  # Table 1, VE = 100 uL
    lv_intracellular <- fixed(log(0.07))    ; label("Total intracellular volume VI, taken from Doshmanziari 2023 (uL)")  # Table 1, VI = 0.07 uL

    # PD and bound-drug decay parameters (Andrean 2025 Table 2, full-dataset MAP fit)
    lkgrow   <- log(0.0198)  ; label("MM1R cell proliferation rate constant kp (1/h)")  # Table 2, kp = 0.0198 1/h (SD 0.002, CV 10.3%)
    lpopmax <- log(262209)  ; label("Culture-well carrying capacity theta (cells)")  # Table 2, theta = 262209 (SD 13686, CV 5.2%)
    lemax    <- log(0.0435)  ; label("Maximum doxorubicin-induced cell death rate Kdmax (1/h)")  # Table 2, Kdmax = 0.0435 1/h (SD 0.0025, CV 5.7%)
    lec50    <- log(47.5)    ; label("DNA-bound doxorubicin concentration for half-maximal death rate XBHS (nM)")  # Table 2, XBHS = 47.5 nM (SD 9.83, CV 20.7%)
    lkdecay  <- log(0.0044)  ; label("First-order decay and dilution rate constant of DNA-bound doxorubicin gamma (1/h)")  # Table 2, gamma = 0.0044 1/h (SD 0.0004, CV 10.3%)
    lrbase   <- log(10370)   ; label("Initial living MM1R cell count N0 in control experiments (cells)")  # Table 2, N0 (ctrl) = 10370 (SD 2043, CV 19.7%); per-treatment N0 values (10-900 nM) also reported in Table 2
  })

  model({
    # 1. Back-transformed structural parameters
    vmax    <- exp(lvmax)
    km      <- exp(lkm)
    k_conc_dox_intracellular_unbound     <- exp(lk_conc_dox_intracellular_unbound)
    k_intracellular_unbound_intracellular_bound     <- exp(lk_intracellular_unbound_intracellular_bound)
    v_medium    <- exp(lv_medium)
    v_intracellular    <- exp(lv_intracellular)
    kgrow   <- exp(lkgrow)
    popmax <- exp(lpopmax)
    emax    <- exp(lemax)
    ec50    <- exp(lec50)
    kdecay  <- exp(lkdecay)
    rbase   <- exp(lrbase)

    # 2. Initial condition for living cells (control baseline N0; override via
    #    evid = 5 on `cells` for arm-specific Table 2 N0 or in silico protocols)
    cells(0) <- rbase

    # 3. Derived nonlinear PK efflux and saturable PD kill rates
    #    Clamp intracellular_bound at 0 to avoid NaN from fractional powers on
    #    tiny negative solver undershoot.
    xb_pos <- max(intracellular_bound, 0)
    # Eq. (2): P-glycoprotein-mediated nonlinear efflux rate kEF(XB) (1/h)
    kef <- vmax * xb_pos^1.31 / (km^2.31 + xb_pos^2.31)
    # Eq. (4): saturable Michaelis-Menten drug-induced cell death rate kd(XB) (1/h)
    kd  <- emax * xb_pos / (ec50 + xb_pos)

    # 4. Coupled 4-ODE cellular PK/PD system (Eqs. 1 and 3)
    d/dt(conc_dox)            <- kef * (v_intracellular / v_medium) * intracellular_unbound - k_conc_dox_intracellular_unbound * conc_dox
    d/dt(intracellular_unbound)  <- k_conc_dox_intracellular_unbound * (v_medium / v_intracellular) * conc_dox - kef * intracellular_unbound - k_intracellular_unbound_intracellular_bound * intracellular_unbound
    d/dt(intracellular_bound) <- k_intracellular_unbound_intracellular_bound * intracellular_unbound - kdecay * intracellular_bound
    d/dt(cells)               <- kgrow * cells * (1 - cells / popmax) - kd * cells

    # 5. Derived observable: total intracellular doxorubicin concentration XI(t) (Fig. 2 and Fig. 5)
    cint <- intracellular_unbound + intracellular_bound
  })
}
