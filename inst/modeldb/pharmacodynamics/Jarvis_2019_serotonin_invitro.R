Jarvis_2019_serotonin_invitro <- function() {
  description <- paste(
    "In vitro (Xenopus laevis oocytes expressing human 5-HT3A receptors).",
    "Static three-parameter logistic (Hill-Langmuir) concentration-response",
    "model of serotonin (5-HT)-evoked peak inward current magnitude (-uA at",
    "-60 mV holding potential) with receptor-density (Imax)-dependent potency",
    "(Jarvis & Thompson 2019 Eq. 1, Eq. 2, Table 1, Figure 1a).",
    "As maximal peak current Imax (proportional to cell-surface 5-HT3A",
    "receptor density) increases across 0.050-12.1 uA, pEC50 increases linearly",
    "(pEC50 = 5.53 + 0.047 * Imax), producing a 3.7-fold reduction in agonist",
    "EC50. Residual unexplained variance follows a heteroscedastic power",
    "function RUV = alpha^2 * I_PRED^gamma fitted by extended least squares in",
    "NONMEM 7.3.0 / Excel Solver. PD-only and algebraic (no PK, no time",
    "evolution, no dosing events); applied extracellular 5-HT concentration is",
    "supplied per record via CONC_SEROTONIN_M (mol/L)."
  )
  reference <- paste(
    "Jarvis GE, Thompson AJ. Evidence for an effect of receptor density on",
    "ligand occupancy and agonist EC50. Sci Rep. 2019;9:19111.",
    "doi:10.1038/s41598-019-55361-x"
  )
  vignette <- "Jarvis_2019_serotonin_invitro"
  units <- list(
    time = "min",
    dosing = "mol/L (applied extracellular 5-HT concentration via CONC_SEROTONIN_M; static concentration-response)",
    concentration = "uA (peak inward current magnitude -uA at -60 mV; driving covariate CONC_SEROTONIN_M in mol/L)"
  )

  covariateData <- list(
    CONC_SEROTONIN_M = list(
      description = paste(
        "Applied extracellular serotonin (5-HT) concentration in the perfusion",
        "bath driving the three-parameter logistic (Hill-Langmuir)",
        "concentration-response relationship (Jarvis & Thompson 2019 Eq. 1)."
      ),
      units = "mol/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Static bath concentration supplied per observation row; there is no PK",
        "layer or time-dependent disposition. Setting CONC_SEROTONIN_M = 0",
        "yields effect = 0 (monomeric human 5-HT3A receptors show no",
        "constitutive activity). Experimental 5-HT concentrations spanned",
        "0.1-10 uM (1e-7 to 1e-5 mol/L); simulations in Fig. 6 span 0.1-30 uM."
      ),
      source_name = "[A]"
    )
  )

  population <- list(
    species = "in vitro (Xenopus laevis stage V-VI oocytes expressing human 5-HT3A receptors, UniProt P46098)",
    n_subjects = 95L,
    n_studies = 1L,
    disease_state = paste(
      "in vitro heterologous expression system; two-electrode voltage clamp",
      "(TEVC) at -60 mV holding potential in ND96 buffer (96 mM NaCl, 2 mM KCl,",
      "1 mM MgCl2, 5 mM HEPES, pH 7.5), perfused at 12 mL/min with 2 min wash",
      "between applications"
    ),
    dose_range = paste(
      "50 nL cRNA injected at 3.5-500 ng/uL (0.175-25 ng cRNA per oocyte),",
      "incubated 5 h to 7 days post-injection to span receptor expression",
      "levels; 5-HT bath concentrations 0.1-10 uM"
    ),
    regions = "UK (University of Cambridge)",
    notes = paste(
      "99 oocytes were recorded at -60 mV; 4 showed no response to 3-10 uM",
      "5-HT (mean 5.2 h post-injection) and 95 yielded full concentration-",
      "response curves (80 oocytes with 7.1 +/- 0.7 recordings, >=5 each; 15",
      "oocytes with 14-15 recordings; Table 1 and Supplementary Table 1).",
      "An independent replication cohort of 18 oocytes was recorded across 13",
      "holding potentials (-80 to +40 mV in 10 mV steps), confirming pEC50 and",
      "nH are independent of voltage and current amplitude (Fig. 2). Each",
      "oocyte was fitted individually by extended least squares (ELS) in",
      "NONMEM 7.3.0 / Excel Solver (no pooled NLME omega block); Table 1",
      "summarizes the 95 individual fits (74 unconstrained fits for alpha and",
      "gamma; 18 constrained to gamma = 2 and 3 to gamma = 0)."
    )
  )

  ini({
    # Typical maximal peak inward current magnitude (-uA) across the 95
    # responding oocytes (Jarvis & Thompson 2019 Table 1). Because cRNA dose
    # and incubation time were experimentally varied to span Imax = 0.050 to
    # 12.1 uA, no between-oocyte random effect (eta) is invented here; varying
    # lemax across log(0.050) to log(12.1) reproduces the Fig. 1a potency shift.
    lemax <- log(5.26)
    label("Typical maximal 5-HT-evoked peak inward current magnitude Imax at -60 mV (uA)") # Table 1: Imax (-uA) mean = 5.26 (SD 3.35, min 0.050, max 12.1, n = 95)

    # Zero-density intercept EC50 (mol/L) from the Fig. 1a linear regression of
    # pEC50 on Imax: y-intercept = 5.53 +/- 0.01 (EC50 = 10^-5.53 = 2.95e-6 M).
    lec50 <- log(10^(-5.53))
    label("Zero-density intercept EC50 of 5-HT at Imax approaching 0 (mol/L)") # Fig. 1a linear regression y-intercept: pEC50 = 5.53 +/- 0.01 (n = 95)

    # Linear receptor-density potency slope (Fig. 1a): pEC50 = 5.53 + 0.047 * Imax.
    # At typical Imax = 5.26 uA, pEC50 = 5.777 (Table 1 mean = 5.78, SD 0.17).
    slope_pec50_imax <- 0.047
    label("Linear slope of pEC50 versus maximal peak current Imax (1/uA)") # Fig. 1a linear regression slope = 0.047 +/- 0.002 per uA (Pearson r = 0.91, 99% CI 0.84-0.94, n = 95)

    # Hill coefficient estimated on the natural scale (Table 1; weak correlation
    # with Imax, r = 0.28, Fig. 1c; treated as constant across Imax).
    hill <- 3.94
    label("Hill coefficient nH of 5-HT concentration-response (unitless)") # Table 1: nH mean = 3.94 (SD 0.49, min 2.74, max 5.89, n = 95)

    # Heteroscedastic power residual unexplained variance (Eq. 2):
    # RUV_j = alpha^2 * I_PRED_j^gamma => SD_j = alpha * I_PRED_j^(gamma / 2).
    # Table 1 footnote states alpha is log-normally distributed (n = 74
    # unconstrained fits: log10(alpha) = -1.30 +/- 0.37, geometric mean
    # 10^-1.30 = 0.05012; arithmetic mean 0.072 +/- 0.064); gamma = 0.99 +/- 0.28.
    propSd <- 10^(-1.30)
    label("Power residual error scale alpha, geometric mean of log10 alpha; uA^(1 - gamma/2) (not stated)") # Table 1 (n = 74 unconstrained): log10(alpha) = -1.30 +/- 0.37 (geometric mean 0.05012; arithmetic mean 0.072 +/- 0.064)
    powExp <- 0.99 / 2
    label("Power residual error SD exponent gamma/2 (unitless)") # Table 1 (n = 74 unconstrained): gamma = 0.99 +/- 0.28; Eq. 2 SD = alpha * I_PRED^(gamma/2)
  })

  model({
    emax <- exp(lemax)
    ec50_zero <- exp(lec50)

    # Receptor-density-dependent agonist potency (Fig. 1a):
    # pEC50 = 5.53 + 0.047 * Imax, equivalently EC50 = 10^(-pEC50)
    ec50 <- ec50_zero * 10^(-slope_pec50_imax * emax)
    pec50 <- -log10(ec50)

    # Three-parameter logistic (Hill-Langmuir) equation (Eq. 1):
    # I_PRED = Imax / (1 + (10^(-pEC50) / [A])^nH) = Imax * [A]^nH / (EC50^nH + [A]^nH)
    effect <- emax * CONC_SEROTONIN_M^hill / (ec50^hill + CONC_SEROTONIN_M^hill)

    # Heteroscedastic power residual error (Eq. 2):
    # RUV_j = alpha^2 * I_PRED_j^gamma => SD_j = propSd * effect^powExp
    effect ~ pow(propSd, powExp)
  })
}
