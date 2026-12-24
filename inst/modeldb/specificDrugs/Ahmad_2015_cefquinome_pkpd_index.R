Ahmad_2015_cefquinome_pkpd_index <- function() {
  description <- paste(
    "Preclinical (cattle calves; ex vivo serum, Staphylococcus aureus).",
    "Inhibitory sigmoid Emax PK/PD-index model of cefquinome from Ahmad",
    "2015 Table 5: the change in S. aureus ATCC 12598 count over a 24 h",
    "incubation in serum from calves given 1 mg/kg intravenously, as a",
    "function of AUC24h/MIC. The exposure enters as the covariate AUC_CEFQ",
    "(serum AUC over the 24 h interval, h*ug/mL), divided by the serum MIC",
    "of 0.25 ug/mL to form the index in h. The 24 h change is spread",
    "uniformly over the interval, so log_cfu changes by exactly the",
    "sigmoid value over each 24 h window starting from the nominal 10^6",
    "CFU/mL inoculum. Ahmad 2015 names the drug-free 24 h change E0 (+2.93",
    "log10 CFU/mL) and the change at maximal drug effect Emax (-5.33), the",
    "canonical roles e0 and emax used here; the equation is printed with the",
    "two symbols swapped, and the AUC24h/MIC targets of Table 5 (29.71 h",
    "for bacteriostasis, 51.97 h for a 99.9 percent and 67.51 h for a 99.99",
    "percent reduction) are reproduced only with the canonical reading. No",
    "residual error was reported, so addSd is fixed at 0. The companion",
    "Ahmad_2015_cefquinome is the mechanism-based PK/PD model of the same",
    "paper."
  )
  reference <- paste(
    "Ahmad I, Hao H, Huang L, Sanders P, Wang X, Chen D, Tao Y, Xie S,",
    "Xiuhua K, Li J, Dan W, Yuan Z. (2015). Integration of PK/PD for dose",
    "optimization of cefquinome against Staphylococcus aureus causing",
    "septicemia in cattle. Frontiers in Microbiology 6:588.",
    "doi:10.3389/fmicb.2015.00588. PMID: 26136730. PMCID: PMC4470083.",
    sep = " "
  )
  vignette <- "Ahmad_2015_cefquinome"
  units <- list(
    time = "h",
    dosing = "h*ug/mL (cefquinome serum AUC over the 24 h interval, supplied as a covariate)",
    concentration = "log10 CFU/mL (observation)"
  )

  paper_specific_compartments <- c("bact")

  compartmentData <- list(
    bact = list(
      analyte = "Staphylococcus aureus ATCC 12598, viable count",
      units = "CFU/mL",
      specimen = "serum",
      verified = TRUE
    )
  )

  covariateData <- list(
    AUC_CEFQ = list(
      description = "Cefquinome area under the serum concentration-time curve over the 24 h incubation (AUC24h)",
      units = "h*ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "Ahmad 2015 relates the 24 h change in S. aureus count in serum sampled at 0.25-24 h after a 1 mg/kg intravenous dose to the AUC24h/MIC of that serum sample (Materials and methods, 'Pharmacodynamic analysis, PK-PD integration and PK-PD modeling analysis'). The whole-animal AUC0-24h after 1 mg/kg was 8.04 h*ug/mL (Table 4). Set to 0 for drug-free serum so the prediction reduces to e0. Supplied as a piecewise-constant time-varying covariate, one value per 24 h interval.",
      source_name = "AUC24 h"
    )
  )

  population <- list(
    species = "cattle (calves)",
    n_subjects = 6L,
    n_studies = 1L,
    age_range = "6-10 months",
    weight_range = "185 +/- 10 kg (mean +/- SD)",
    disease_state = "Healthy calves supplying serum; challenge organism Staphylococcus aureus ATCC 12598 (septic-arthritis isolate), cefquinome MIC 0.25 ug/mL and MBC 0.5 ug/mL in serum",
    dose_range = "Single 1 mg/kg intravenous dose; serum samples from 0.25 to 24 h after dosing incubated ex vivo",
    regions = "China (Hubei; Huazhong Agricultural University, Wuhan)",
    notes = paste(
      "Sigmoid Emax fit in GraphPad Prism 5.01 of the 24 h change in log10 CFU/mL against AUC24h/MIC (Table 5, n = 6 calves).",
      "AUC24h/MIC targets: 29.71 h bacteriostatic, 51.97 h bactericidal (99.9 percent reduction), 67.51 h eradication (99.99 percent)."
    )
  )

  ini({
    # Printed equation (Materials and methods):
    #   E = Emax - (Emax - E0) * C^N / (C^N + EC50^N)
    # with E0 defined in the text as the change in the drug-free control
    # and Emax as the change in the drug-containing samples. Read with
    # those definitions the equation would start at Emax at zero exposure,
    # which contradicts them; with the canonical roles
    #   e0   <- paper E0   = +2.93 (effect at zero exposure)
    #   emax <- paper EMAX = -5.33 (maximal drug effect)
    # and E = e0 - (e0 - emax) * C^N / (C^N + EC50^N), solving E = 0, -3
    # and -4 returns AUC24h/MIC = 29.70, 51.97 and 67.51 h against the
    # printed 29.71, 51.97 and 67.51 h (Table 5).
    e0 <- 2.93
    label("Change in S. aureus count over 24 h in drug-free serum (log10 CFU/mL)") # Table 5, 'E0' = 2.93 Log10 CFU/ml
    emax <- -5.33
    label("Change in S. aureus count over 24 h at maximal drug effect; negative = reduction (log10 CFU/mL)") # Table 5, 'EMAX' = -5.33 Log10 CFU/ml ('EMAX-E0' = 8.26)
    lec50 <- log(36.96)
    label("AUC24h/MIC producing half the maximal effect EC50 (h)") # Table 5, 'AUC24 h/MIC EC50' = 36.96 h
    lhill <- log(2.74)
    label("Hill coefficient N of the AUC24h/MIC effect curve (unitless)") # Table 5, 'Slope (N)' = 2.74

    # Measured property of the challenge strain, not an estimate.
    mic <- fixed(0.25)
    label("Cefquinome MIC against S. aureus ATCC 12598 in serum (ug/mL)") # Table 2, MIC in serum, strain 3 (ATCC-12598) = 0.25 ug/mL

    # Design input, not an estimate.
    log10_cfu0 <- fixed(6)
    label("log10 starting S. aureus density in the ex vivo incubation (log10 CFU/mL)") # Materials and methods, ex vivo killing curves: 'final suspension of approximately 10^6 cfu/mL'

    addSd <- fixed(0)
    label("Additive residual SD on log10 CFU/mL (log10 CFU/mL)") # not reported in Ahmad 2015
  })

  model({
    ec50 <- exp(lec50)
    hill <- exp(lhill)

    # PK/PD index AUC24h/MIC (h).
    ce <- AUC_CEFQ / mic

    # Signed change in log10 CFU/mL over the current 24 h interval.
    eff_log10 <- e0 - (e0 - emax) * ce^hill / (ce^hill + ec50^hill)

    # Spread the 24 h change uniformly over the interval so log10(bact)
    # changes by exactly eff_log10 per 24 h:
    #   d(log10 B)/dt = eff_log10 / 24  =>  dB/dt = ln(10) * eff_log10 / 24 * B
    d/dt(bact) <- log(10) * (eff_log10 / 24) * bact
    bact(0) <- 10^log10_cfu0

    log_cfu <- log10(bact + 1)
    log_cfu ~ add(addSd)
  })
}
