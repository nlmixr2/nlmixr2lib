Zhang_2021_cefquinome_serum_aucmic <- function() {
  description <- paste0(
    "Preclinical (pig, ex vivo serum). Ex vivo inhibitory sigmoid Emax PK/PD-index model for the ",
    "antibacterial effect of cefquinome against Actinobacillus pleuropneumoniae CVCC259 in serum ",
    "collected from six piglets after a single 2 mg/kg intramuscular dose. The effect is the change in ",
    "log10 CFU/mL over a 24 h incubation of the serum sample with about 5 x 10^7 CFU/mL of A. ",
    "pleuropneumoniae; the driver is AUC24h/MIC, where AUC24h is the cefquinome concentration of the ",
    "sample multiplied by 24 h (the sample is a static exposure) and MIC = 0.016 ug/mL in serum. Zhang ",
    "2021 Materials and methods ('Ex vivo PK/PD Integration') prints I = I0 + (I0 - Imax) * Ce^N / ",
    "(Ce^N + IC50^N); the sign of the bracket is a misprint, since Table 4 lists Imax - I0 = -5.37 and ",
    "the printed bacteriostatic and bactericidal AUC24h/MIC values are reproduced only by ",
    "I = I0 + (Imax - I0) * Ce^N / (Ce^N + IC50^N). I0 (+0.93) is the drug-free 24 h change and Imax ",
    "(-4.43) the maximal reduction; this file names them with the canonical e0 and emax. Parameters ",
    "from Zhang 2021 Table 4, serum column: IC50 = 90.43 h, N = 1.00. With the printed Imax these give ",
    "AUC24h/MIC targets of 19.0, 248.5 and 1037 h for I = 0, -3 and -4 against the printed 18.94, ",
    "246.8 and 1013.23 h; the printed Imax - I0 = -5.37 reproduces all three exactly, so the gap is ",
    "rounding of Imax and I0. Exposure enters as the covariate ",
    "AUC_CEFQ (the 24 h serum AUC, h*ug/mL), which the model divides by the fixed MIC. There is no PK ",
    "component: the paper analysed the piglet PK non-compartmentally only. No variability or residual ",
    "error was reported (R^2 only), so there are no etas and addSd is fixed at 0. Sibling models: ",
    "Zhang_2021_cefquinome_tcf_aucmic (the same index in tissue cage fluid) and the seven in vitro ",
    "kill-rate windows Zhang_2021_cefquinome_killrate_0to1h, _1to3h, _3to6h, _6to9h, _0to3h, _0to6h ",
    "and _0to9h."
  )
  reference <- paste(
    "Zhang L, Xie H, Wang H, Ding H, Zhang G, Hu J. (2021).",
    "Kill Rate and Evaluation of Ex Vivo PK/PD Integration of Cefquinome",
    "Against Actinobacillus pleuropneumoniae.",
    "Frontiers in Veterinary Science 8:751957.",
    "doi:10.3389/fvets.2021.751957. PMID: 34966804. PMCID: PMC8710486.",
    "Model equation: Materials and methods, 'Ex vivo PK/PD Integration'.",
    "Parameter estimates: Table 4, serum column. Fitted curve: Figure 6A.",
    sep = " "
  )
  vignette <- "Zhang_2021_cefquinome"

  units <- list(
    time = "h",
    dosing = "h*ug/mL (cefquinome AUC24h of the serum sample, supplied as the covariate AUC_CEFQ)",
    concentration = "log10 CFU/mL (observation: change in A. pleuropneumoniae count over the 24 h incubation)"
  )

  depends <- c("AUC_CEFQ")

  covariateData <- list(
    AUC_CEFQ = list(
      description = "Cefquinome AUC over 24 h of the ex vivo serum sample: the sample's cefquinome concentration multiplied by 24 h",
      units = "h*ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "Zhang 2021 'Ex vivo PK/PD Integration': 'AUC24h was the cefquinome concentration of each sample multiplied by 24 h', because each serum sample is a static exposure for its 24 h incubation. The samples were taken 0-48 h after a single 2 mg/kg intramuscular dose (serum Cmax 5.65 ug/mL, Table 3), so AUC24h spans 0 to about 136 h*ug/mL. Set to 0 for the drug-free (pre-dose) sample, which returns e0.",
      source_name = "AUC24h (Zhang 2021 'Ex vivo PK/PD Integration'; Figure 6A x-axis after division by the MIC)"
    )
  )

  population <- list(
    species = "pig (ex vivo serum challenged with Actinobacillus pleuropneumoniae CVCC259)",
    n_subjects = 6L,
    n_studies = 1L,
    weight_range = "about 25 kg",
    sex_female_pct = 50,
    breed = "Duroc x Landrace x Yorkshire",
    organism = "Actinobacillus pleuropneumoniae strain CVCC259; cefquinome MIC 0.016 ug/mL in serum and in tissue cage fluid (0.008 ug/mL in TSB)",
    disease_state = "healthy piglets with subcutaneous tissue cages; the infection challenge is ex vivo only",
    dose_range = "single 2 mg/kg intramuscular (intragluteal) cefquinome dose; serum sampled at 0, 0.083, 0.25, 0.5, 1, 2, 4, 6, 8, 12, 24, 36 and 48 h",
    regions = "China (Henan Institute of Science and Technology, Xinxiang; South China Agricultural University, Guangzhou)",
    notes = "Ex vivo time-kill: 10 uL of about 10^9 CFU/mL culture added to 1 mL serum (about 5 x 10^7 CFU/mL), 37 C, 5% CO2, counted at 0, 1, 3, 6, 9, 12 and 24 h; the effect fitted is the change over 24 h. Serum non-compartmental PK (Table 3): Cmax 5.65 ug/mL, Tmax 0.58 h, terminal half-life 2.24 h, AUCinf 18.48 ug*h/mL."
  )

  ini({
    # Zhang 2021 'Ex vivo PK/PD Integration', corrected sign (see
    # description): I = I0 + (Imax - I0) * Ce^N / (Ce^N + IC50^N).
    # Canonical roles: e0 = I0 (drug-free change), emax = Imax (maximal
    # change). Both are signed log10 changes and stay on the natural scale.
    e0 <- 0.93
    label("Change in A. pleuropneumoniae count over 24 h in drug-free serum; I0 in Zhang 2021 (log10 CFU/mL)") # Zhang 2021 Table 4, serum, I0 = 0.93 Log10 CFU/mL
    emax <- -4.43
    label("Maximal change in A. pleuropneumoniae count over 24 h; Imax in Zhang 2021, negative = reduction (log10 CFU/mL)") # Zhang 2021 Table 4, serum, Imax = -4.43 Log10 CFU/mL (Imax - I0 printed as -5.37)
    lec50 <- log(90.43)
    label("Log AUC24h/MIC producing half the maximal change IC50 (h)") # Zhang 2021 Table 4, serum, IC50 = 90.43 h
    lhill <- log(1.00)
    label("Log Hill coefficient N of the index-effect curve (unitless)") # Zhang 2021 Table 4, serum, Slope (N) = 1.00

    # Measured strain property, the denominator of the index.
    mic <- fixed(0.016)
    label("Cefquinome MIC against A. pleuropneumoniae CVCC259 in piglet serum (ug/mL)") # Zhang 2021 Results, 'PK of Cefquinome and Ex vivo Antibacterial Activity': MICs 0.016 ug/ml in serum and TCF

    # Zhang 2021 Figure 6A reports R^2 only, no residual SD.
    addSd <- fixed(0)
    label("Additive residual SD on the 24 h change in log10 CFU/mL; not reported in Zhang 2021 (unitless)") # Zhang 2021 Figure 6A reports R^2 only
  })

  model({
    ec50 <- exp(lec50)
    hill <- exp(lhill)

    # PK/PD index AUC24h/MIC (h)
    aucmic <- AUC_CEFQ / mic

    # Change in log10 CFU/mL over the 24 h incubation: e0 without drug,
    # approaching emax at saturating exposure.
    Cc <- e0 + (emax - e0) * aucmic^hill / (ec50^hill + aucmic^hill)
    Cc ~ add(addSd)
  })
}
