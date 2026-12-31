Strukova_2023_doripenem_relebactam_mic2 <- function() {
  description <- paste0(
    "In vitro (Klebsiella pneumoniae clinical isolates 19 and 28, hollow-fiber infection model). ",
    "Three-parameter Gaussian PK/PD-index exposure-response model for emergence of ",
    "doripenem-resistant K. pneumoniae subpopulations during 5-day simulated treatments with ",
    "doripenem alone and in combination with relebactam at high starting inoculum (~10^8 CFU/mL): ",
    "Strukova 2023 Figure 4(d) fit of the 0-120 h area under the 4x-MIC resistant-mutant log10 ",
    "CFU/mL curve (AUBCM) against x = log10(DOSE/MIC), using high-inoculum modal MICs with ",
    "combination susceptibility determined by Method 2 (PK-based doripenem-to-relebactam ",
    "concentration ratio matching the simulated AUC24 ratio, MIC2). ",
    "Y = a * exp(-0.5 * ((x - x0) / b)^2) with a = 900 log10 CFU/mL*h (fixed), x0 = -0.955 and ",
    "b = 0.451 (r^2 = 0.84). The model is algebraic: the output auc_log_cfu is the predicted ",
    "0-120 h AUBCM itself. There is no PK component: exposure enters as the linear ratio ",
    "covariate DOSEMIC_DORIPENEM, which the model log10-transforms inline. Neither ",
    "between-experiment variability nor a residual error magnitude was reported (addSd is fixed ",
    "at 0). Sibling model from the same paper: Strukova_2023_doripenem_relebactam_mic1 (Method 1 ",
    "fixed 4 mg/L relebactam MIC1, Figure 4c), sharing the vignette Strukova_2023_doripenem_relebactam."
  )
  reference <- paste0(
    "Strukova EN, Golikova MV, Dovzhenko SA, Kobrin MB, Zinner SH. Pharmacodynamics of ",
    "Doripenem Alone and in Combination with Relebactam in an In Vitro Hollow-Fiber Dynamic ",
    "Model: Emergence of Resistance of Carbapenemase-Producing Klebsiella pneumoniae and the ",
    "Inoculum Effect. Antibiotics (Basel). 2023;12(12):1705. doi:10.3390/antibiotics12121705. ",
    "PMID: 38136739; PMCID: PMC10741200."
  )
  vignette <- "Strukova_2023_doripenem_relebactam"
  units <- list(
    time = "h",
    dosing = "none (doripenem DOSE/MIC exposure index is supplied as a covariate)",
    concentration = "log10 CFU/mL*h (AUBCM observation)"
  )

  depends <- c("DOSEMIC_DORIPENEM")

  covariateData <- list(
    DOSEMIC_DORIPENEM = list(
      description = "Doripenem DOSE/MIC ratio on the linear scale, formed from the simulated doripenem dose index and the high-inoculum modal MIC (doripenem alone for monotherapy; Method 2 PK-based doripenem:relebactam concentration ratio MIC2 for combination regimens)",
      units = "(not stated)",
      type = "continuous",
      reference_category = NULL,
      notes = "Strictly positive continuous ratio; model() takes log10(DOSEMIC_DORIPENEM) to form x = log10(DOSE/MIC) in Strukova 2023 Equation (1). Carried as an already-formed ratio because Strukova 2023 does not state numerical values or units for DOSE (back-calculation from Figure 4 against Table 1 HI MICs gives DOSE near 3.13, 6.27 and 12.56 for regimens 60D, 120D and 240D) and the combination MIC varies by regimen and susceptibility method (Table 1 HI MIC2: 4, 16, 4 mg/L for strain 19 and 8, 16, 4 mg/L for strain 28 at 1.5/1, 6/1 and 1/3 ratios). In Figure 4(d), observed log10(DOSE/MIC) spans approximately -1.91 to +0.20 (linear DOSE/MIC ~0.012 to 1.57).",
      source_name = "DOSE/MIC (Strukova 2023 Section 4.5, Equation 1, and Figure 4d)"
    )
  )

  paper_specific_parameters <- c(
    "gauss_center",
    "lgauss_sd"
  )

  population <- list(
    species = "in vitro (Klebsiella pneumoniae KPC-producing clinical isolates)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    organism = "Two blaKPC-positive clinical Klebsiella pneumoniae isolates: strain 19 (doripenem SI MIC 4 mg/L, HI MIC 128 mg/L; Method 2 combination HI MIC2 4, 16 and 4 mg/L at 1.5/1, 6/1 and 1/3 doripenem:relebactam ratios) and strain 28 (doripenem SI MIC 16 mg/L, HI MIC 256 mg/L; Method 2 combination HI MIC2 8, 16 and 4 mg/L at 1.5/1, 6/1 and 1/3 ratios); Table 1",
    system = "In vitro two-compartment hollow-fiber infection model (HFIM; Fresenius AV400S dialyzer bioreactor at 37 C) operated for 120 h with computer-assisted monoexponential thrice-daily (q8h, 0.5-h infusion, t1/2 = 1.2 h for both drugs) PK simulations",
    medium = "cation-supplemented Mueller-Hinton broth (CSMHB)",
    starting_inoculum = "high inoculum (HI): approximately 5 x 10^7 to 10^8 CFU/mL (~10^8 CFU/mL at start of 5-day PD simulations; susceptibility HI = 5 x 10^7 CFU/mL)",
    dose_range = "Doripenem monotherapy AUC24 60, 120 and 240 mg*h/L (regimens 60D, 120D, 240D) and doripenem/relebactam combinations 120D/80R (1.5:1), 240D/40R (6:1) and 60D/160R (1:2.7, rounded to 1:3); therapeutic 120D/80R mimics 500 mg doripenem + 250 mg relebactam q8h as 0.5-h infusions",
    disease_state = "in vitro model of high-burden carbapenemase-producing Klebsiella pneumoniae infection",
    regions = "Russia (Gause Institute of New Antibiotics, Moscow) and USA (Mount Auburn Hospital / Harvard Medical School, Cambridge, MA)",
    notes = "Pooled naive fit across 12 HI experimental conditions (2 isolates x 6 regimens: 3 monotherapy + 3 combination, each experiment performed at least in duplicate) relating 0-120 h area under the 4x-MIC doripenem-resistant mutant curve (AUBCM) to log10(DOSE/MIC) using Method 2 (PK-based concentration ratio) combination MICs at HI (Figure 4d, r^2 = 0.84; selected by Strukova 2023 as stronger than Method 1 r^2 = 0.60). Standard-inoculum panels Figure 4(a)-(b) had r^2 <= 0.31 and no fitted parameters were reported."
  )

  ini({
    # Strukova 2023 Section 4.5 Eq. (1) and Figure 4(d) caption (HI, Method 2 MIC2; r^2 = 0.84).
    # Fitted 3-parameter Gaussian: Y = a * exp(-0.5 * ((x - x0) / b)^2) with x = log10(DOSE/MIC).
    # Printed Eq. (1) omits the minus sign and the square on b; see vignette Errata.
    lemax <- fixed(log(900))
    label("Peak AUBCM over 0-120 h, Gaussian amplitude a (log10 CFU/mL*h)") # Strukova 2023 Figure 4(d) caption, a = 900 (identical round integer in panels c and d; fixed in original fit)

    gauss_center <- -0.955
    label("Peak location x0 on the log10(DOSE/MIC) scale (unitless)") # Strukova 2023 Figure 4(d) caption, x0 = -0.955

    lgauss_sd <- log(0.451)
    label("Standard deviation b of the Gaussian curve on the log10(DOSE/MIC) scale (unitless)") # Strukova 2023 Figure 4(d) caption, b = 0.451

    # Figure 4(d) reports r^2 = 0.84 only, with no SEs or residual SD, so addSd
    # is held at 0 for deterministic typical-value simulation.
    addSd <- fixed(0)
    label("Additive residual SD on AUBCM; not reported by the source (log10 CFU/mL*h)") # Strukova 2023 Figure 4(d) reports r^2 = 0.84 only
  })

  model({
    emax <- exp(lemax)
    gauss_sd <- exp(lgauss_sd)

    # Log10-transformed DOSE/MIC index; DOSEMIC_DORIPENEM must be positive.
    log10_dosemic <- log10(DOSEMIC_DORIPENEM)

    # Three-parameter Gaussian exposure-response curve (Strukova 2023 Eq. 1,
    # with the plotted minus sign and squared b denominator).
    auc_log_cfu <- emax * exp(-0.5 * ((log10_dosemic - gauss_center) / gauss_sd)^2)
    auc_log_cfu ~ add(addSd)
  })
}
