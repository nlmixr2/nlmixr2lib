Greene_2019_tumor_resistance_qsp <- function() {
  description <- paste(
    "QSP (theoretical; no data fitted). Nondimensional two-compartment ODE",
    "model of cancer drug resistance evolution incorporating both",
    "spontaneous mutation and dose-dependent drug-induced resistance",
    "(Greene, Gevertz and Sontag 2019, Eqs. 4-5 and Appendix Eqs. A4-A5).",
    "A drug-sensitive tumor subpopulation (tumor_sensitive, S) and a",
    "slower-growing drug-resistant subpopulation (tumor_resistant, R)",
    "compete logistically for a shared normalized carrying capacity (K = 1)",
    "with time rescaled by the sensitive-cell growth rate (r = 1). Effective",
    "applied drug dose u(t) is supplied as the time-varying covariate",
    "CEFFECT, killing sensitive cells via log-kill (kkill * u * S) and",
    "inducing transition from sensitive to resistant cells at rate",
    "(kmut + kmut_drug * u) * S. Default parameters match Table 1 for a",
    "resistance-inducing drug (kmut_drug = 0.01) with nonreversible",
    "resistance (krev = 0); set kmut_drug = 0 for a phenotype-preserving",
    "drug (Figs. 2A-B, 4, A2) and krev = 4.9e-5 for the reversible",
    "phenotype-switching extension (Appendix Eqs. A4-A5, A11, Fig. A1).",
    sep = " "
  )
  reference <- paste(
    "Greene JM, Gevertz JL, Sontag ED. Mathematical Approach to",
    "Differentiate Spontaneous and Induced Evolution to Drug Resistance",
    "During Cancer Treatment. JCO Clin Cancer Inform. 2019;3:CCI.18.00087.",
    "doi:10.1200/CCI.18.00087. PMID: 30969799. PMCID: PMC6873992.",
    sep = " "
  )
  vignette <- "Greene_2019_tumor_resistance_qsp"

  # No dosing compartment: effective applied drug dose u(t) enters via CEFFECT.
  dosing <- character(0)

  paper_specific_parameters <- c("k_tumor_resistant_tumor_sensitive", "lratio_kgrow_resistant_sensitive")
  units <- list(
    time = "dimensionless (rescaled by sensitive-cell growth rate r)",
    dosing = "none (effective drug dose u(t) supplied via covariate CEFFECT)",
    concentration = "dimensionless (fraction of tumor carrying capacity K)"
  )

  covariateData <- list(
    CEFFECT = list(
      description = "Effective applied drug dose u(t) as a dimensionless control input",
      units = "(unitless)",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Paper symbol u(t) in Eqs. 1-2, 4-5, and A4-A5 (assumed directly",
        "proportional to applied drug concentration). Set CEFFECT = 0 prior",
        "to tumor detection (t < td, when V = S + R reaches Vd = 0.1) and",
        "during treatment holidays; set CEFFECT = u_on during active therapy",
        "(Table 1: u_on = 1.5, pulsed window dt_on = 1, holiday dt_off = 3;",
        "Appendix equal-AUC comparison Figs. A2-A3: u_on,c = 0.5 constant vs",
        "u_on,p = 5 with dt_on = 0.5 and dt_off = 4.5). Use LOCF step",
        "interpolation (covsInterpolation = 'locf') for piecewise-constant",
        "schedules."
      ),
      source_name = "u(t)"
    )
  )

  # Sensitive and resistant tumor subpopulations following the Martin 2018
  # precedent (Martin_2018_zorifertinib_brainmet_h12_mouse.R).
  paper_specific_compartments <- c("tumor_sensitive", "tumor_resistant")

  compartmentData <- list(
    tumor_sensitive = list(
      analyte = "drug-sensitive tumor cell population S (normalized to carrying capacity K)",
      units = "fraction",
      specimen = "not applicable",
      verified = TRUE
    ),
    tumor_resistant = list(
      analyte = "drug-resistant tumor cell population R (normalized to carrying capacity K)",
      units = "fraction",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "not applicable (theoretical QSP model; no subjects, no data fitted)",
    n_subjects = 0L,
    n_studies = 0L,
    disease_state = "solid or hematologic tumor evolving drug resistance under chemotherapy (theoretical)",
    dose_range = paste(
      "Dimensionless effective drug control u(t): Table 1 constant or pulsed",
      "u_on = 1.5 (dt_on = 1, dt_off = 3); Appendix equal-AUC u_on,c = 0.5",
      "vs u_on,p = 5 (dt_on = 0.5, dt_off = 4.5); constant-dose sweeps",
      "u in [0, 5] (Figs. 3-5, A4)."
    ),
    notes = paste(
      "Greene et al. (2019) is a theoretical mathematical-oncology study.",
      "No clinical or preclinical individual-subject data were fitted, so",
      "there is no study cohort, no inter-individual variability, and no",
      "residual-error model. All parameters are illustrative nondimensional",
      "constants from Table 1, Results (alpha_i = 1e-2, alpha_s = 0), and",
      "Appendix Eqs. A10-A11 (gamma = 49 * epsilon = 4.9e-5 calibrated to",
      "the 2% untreated MDR1-high HL60 subpopulation of Pisco et al.). The",
      "authors note that detectable volume Vd = 0.1 (~10 mm diameter)",
      "corresponds to a carrying-capacity spheroid diameter of ~12.4 cm",
      "(consistent with Chignola and Foroni 2005); treatment failure is",
      "defined at Vc = 0.9."
    )
  )

  ini({
    # ---- Initial tumor subpopulations (Table 1; Eq. 7) ---------------------
    lrbase <- fixed(log(0.01))
    label("Initial sensitive tumor population S0 as fraction of carrying capacity (fraction)") # Table 1: S0 = 0.01
    rbase_resistant <- fixed(0)
    label("Initial resistant tumor population R0 as fraction of carrying capacity (fraction)") # Table 1: R0 = 0

    # ---- Growth and resistance dynamics (Table 1; Results; Appendix) -------
    lratio_kgrow_resistant_sensitive <- fixed(log(0.2))
    label("Resistant-to-sensitive intrinsic growth rate ratio pr (unitless)") # Table 1: pr = 0.2 (0 <= pr < 1)
    lkmut <- fixed(log(1e-6))
    label("Spontaneous background mutation rate epsilon, rescaled by r (unitless)") # Table 1: epsilon = 1e-6
    # Linear scale so alpha = 0 (phenotype-preserving drug) can be set cleanly.
    kmut_drug <- fixed(0.01)
    label("Drug-induced resistance induction rate alpha, rescaled by r (unitless)") # Results (Constant Versus Pulsed Therapy Comparison): alpha_i = 1e-2 (inducing); alpha_s = 0 (preserving)
    lkkill <- fixed(log(1))
    label("Cytotoxicity of sensitive cells d, rescaled by r (unitless)") # Table 1: d = 1 (Figs. 3-5 sweep d in 0.05 to 4)
    # Linear scale so gamma = 0 (nonreversible primary model, Eqs. 4-5) is exact.
    k_tumor_resistant_tumor_sensitive <- fixed(0)
    label("Resensitization rate from resistant to sensitive gamma, rescaled by r (unitless)") # Materials and Methods (Eqs. 4-5): gamma = 0; Appendix (Eqs. A4-A5, A11, Fig. A1): gamma = 49 * epsilon = 4.9e-5
  })

  model({
    rbase <- exp(lrbase)
    ratio_kgrow_resistant_sensitive <- exp(lratio_kgrow_resistant_sensitive)
    kmut <- exp(lkmut)
    kkill <- exp(lkkill)

    # Effective applied drug dose u(t) supplied as time-varying covariate
    u <- CEFFECT

    # Initial conditions (Eq. 7, Table 1)
    tumor_sensitive(0) <- rbase
    tumor_resistant(0) <- rbase_resistant

    # Total tumor volume fraction V(t) = S(t) + R(t) (Eq. 8)
    v_total <- tumor_sensitive + tumor_resistant
    # Net sensitive-to-resistant transition rate: spontaneous + drug-induced
    k_sr <- kmut + kmut_drug * u

    # Nondimensional ODE system: Eqs. 4-5 (when krev = 0) and Appendix Eqs. A4-A5
    d/dt(tumor_sensitive) <- (1 - v_total) * tumor_sensitive +
      k_tumor_resistant_tumor_sensitive * tumor_resistant -
      k_sr * tumor_sensitive -
      kkill * u * tumor_sensitive
    d/dt(tumor_resistant) <- ratio_kgrow_resistant_sensitive * (1 - v_total) * tumor_resistant +
      k_sr * tumor_sensitive -
      k_tumor_resistant_tumor_sensitive * tumor_resistant

    # Derived tumor burden outputs (Eq. 8)
    tumor_vol <- tumor_sensitive + tumor_resistant
    frac_resistant <- tumor_resistant / tumor_vol
  })
}
