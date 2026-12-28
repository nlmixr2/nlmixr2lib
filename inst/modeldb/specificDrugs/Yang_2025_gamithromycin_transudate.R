Yang_2025_gamithromycin_transudate <- function() {
  description <- paste0(
    "Preclinical (cattle, ex vivo transudate). ",
    "Ex vivo inhibitory sigmoid Emax PK/PD-index model for the antibacterial effect of gamithromycin ",
    "against Pasteurella multocida NM-5-7 in tissue-cage transudate from six cattle after a single 6 mg/kg ",
    "subcutaneous dose. The effect E is the change in log10 CFU/mL between inoculation and 24 h of ",
    "incubation; the driver Ce is AUC0-24h/MIC divided by 24 h. Yang 2025 writes ",
    "E = Emax - (Emax - E0) * Ce^N / (EC50^N + Ce^N) with the labels swapped relative to the ",
    "canonical roles (its 'Emax' is the drug-free control change and its 'E0' is the change at ",
    "saturating exposure), so the model is written as E = e0 + (emax - e0) * Ce^N / (Ce^N + EC50^N) ",
    "with e0 = Table 4 row 'Emax' and emax = Table 4 row 'E0'. Parameters (Table 4, Transudate column): ",
    "e0 = 0.58, emax = -4.22 log10 CFU/mL, EC50 = 1.24, N = 6.17. ",
    "There is NO PK component: Yang 2025 analysed serum, transudate and exudate concentrations ",
    "non-compartmentally (WinNonlin), so exposure enters as the externally supplied covariate ",
    "AUCMIC_GAMITHROMYCIN (AUC0-24h/MIC in h), which the model divides by 24 h. No residual error or ",
    "variance components were reported, so addSd is fixed at 0 and the model is for typical-value ",
    "simulation. Sibling models from the same paper: Yang_2025_gamithromycin_serum, ",
    "Yang_2025_gamithromycin_exudate."
  )
  reference <- paste(
    "Yang Q, Liu X, Lv Y, Li Y. (2025).",
    "Pharmacokinetics/pharmacodynamics of gamithromycin for treating Pasteurella multocida",
    "infection in cattle using a tissue cage model.",
    "PLoS One 20(5):e0323727.",
    "doi:10.1371/journal.pone.0323727. PMID: 40440424. PMCID: PMC12121915.",
    "Model equation: Methods, 'Integration of PK/PD and modeling'. Parameter estimates: Table 4, Transudate column.",
    sep = " "
  )
  vignette <- "Yang_2025_gamithromycin"

  units <- list(
    time = "h",
    dosing = "h (gamithromycin AUC0-24h/MIC index, supplied as a covariate)",
    concentration = "log10 CFU/mL (observation: signed 24 h change in bacterial count)"
  )

  depends <- c("AUCMIC_GAMITHROMYCIN")

  covariateData <- list(
    AUCMIC_GAMITHROMYCIN = list(
      description = "Gamithromycin PK/PD index: area under the concentration-time curve over 24 h divided by the MIC of the challenge isolate (AUC0-24h/MIC)",
      units = "h",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "In the ex vivo assay each transudate sample, taken at one time after dosing, was incubated with ",
        "the isolate for 24 h, so its index is 24 h times its concentration over the MIC. Figure 8B ",
        "plots the observations against AUC0-24h/MIC (0 to about 25 h); Table 4 reports EC50 and the ",
        "breakpoints after dividing that index by 24 h, so the model divides the covariate by 24. ",
        "Carried as the ratio rather than as an absolute AUC divided by a model `mic` parameter ",
        "because the reported MIC (0.03 ug/mL in serum, transudate and exudate) does not reconstruct ",
        "the paper's own index: 24 h x C / 0.03 for the S6 Table transudate concentrations sits about ",
        "1.41-fold above the matching Figure 8B points, a factor the article does not explain. Set to 0 for drug-free ",
        "control records so the sigmoid term vanishes and the predicted 24 h change reduces to e0."
      ),
      source_name = "AUC0-24h/MIC (Yang 2025 Figure 8B x-axis; Table 4 after division by 24 h)"
    )
  )

  population <- list(
    species = "cattle (ex vivo tissue-cage transudate challenged with Pasteurella multocida NM-5-7)",
    n_subjects = 6L,
    n_studies = 1L,
    weight_range = "142 +/- 18 kg (mean +/- SD)",
    organism = "Pasteurella multocida NM-5-7, a bovine isolate identified by MALDI-TOF/MS. Gamithromycin MIC 0.50 ug/mL and MBC 1.00 ug/mL in Mueller-Hinton broth; MIC 0.03 ug/mL and MBC 0.06 ug/mL in serum, transudate and exudate. The serum MIC was used for modelling",
    system = "Ex vivo time-kill assay: 10 uL of stationary-phase culture added to 1 mL transudate to about 5 x 10^5 CFU/mL, incubated at 37 C, counted at 0, 2, 5, 8 and 24 h; limit of detection 200 CFU/mL. Transudate sampled at 1 to 192 h after a single 6 mg/kg dose; the Figure 8B index values track the S6 Table subcutaneous-phase concentrations, so the subcutaneous-phase samples were used",
    disease_state = "healthy cattle fitted with subcutaneous tissue cages",
    dose_range = "6 mg/kg gamithromycin (Zactran 150 mg/mL) IV and SC, two-way crossover with a 28-day washout",
    notes = paste0(
      "Six healthy cattle (breed, sex and age not stated) carried four subcutaneous tissue cages ",
      "each; one cage was injected with carrageenan to produce exudate, the others gave transudate. ",
      "PK was analysed non-compartmentally (Tables 2 and 3; SC serum Cmax 0.43 ug/mL, AUC0-last ",
      "6.23 ug*h/mL, F 112.95%). Yang 2025 fitted the inhibitory sigmoid Emax model separately in ",
      "serum, transudate and exudate and reports the three parameter sets side by side in Table 4, ",
      "so all three are packaged."
    )
  )

  ini({
    # Yang 2025 Table 4 labels 'Emax' as the change in the drug-free
    # control and 'E0' as the change at maximum activity (Table 4
    # footnote). The canonical roles are the reverse: e0 is the effect
    # at zero exposure and emax the effect at saturating exposure. e0
    # and emax are signed log10 changes and stay on the natural scale;
    # EC50 (a dimensionless AUC0-24h/MIC/24 h) and N are positive and
    # carried as logs.
    e0 <- 0.58
    label("Change in log10 CFU/mL over 24 h in the drug-free control (log10 CFU/mL)") # Yang 2025 Table 4, Transudate, row 'Emax (log10 CFU/mL)' = 0.58
    emax <- -4.22
    label("Change in log10 CFU/mL over 24 h at saturating gamithromycin exposure; negative = kill (log10 CFU/mL)") # Yang 2025 Table 4, Transudate, row 'E0 (log10 CFU/mL)' = -4.22
    lec50 <- log(1.24)
    label("Log AUC0-24h/MIC divided by 24 h producing half the maximal effect, EC50 (unitless)") # Yang 2025 Table 4, Transudate, row 'EC 50' = 1.24
    lhill <- log(6.17)
    label("Log Hill coefficient N (unitless)") # Yang 2025 Table 4, Transudate, row 'Slop (N)' = 6.17

    # No residual error is reported for the sigmoid fits.
    addSd <- fixed(0)
    label("Additive residual SD on the 24 h change; not reported (log10 CFU/mL)") # Yang 2025 Methods, 'Integration of PK/PD and modeling': no residual error reported
  })

  model({
    ec50 <- exp(lec50)
    hill <- exp(lhill)

    # Table 4 is parameterised on AUC0-24h/MIC divided by 24 h.
    ce <- AUCMIC_GAMITHROMYCIN / 24

    # Signed change in log10 CFU/mL over 24 h of ex vivo incubation:
    # e0 at zero exposure, approaching emax at saturating exposure.
    Cc <- e0 + (emax - e0) * ce^hill / (ce^hill + ec50^hill)
    Cc ~ add(addSd)
  })
}
