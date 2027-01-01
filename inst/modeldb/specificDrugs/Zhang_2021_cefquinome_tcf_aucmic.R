Zhang_2021_cefquinome_tcf_aucmic <- function() {
  description <- paste0(
    "Preclinical (pig, ex vivo tissue cage fluid). Ex vivo inhibitory sigmoid Emax PK/PD-index model for the ",
    "antibacterial effect of cefquinome against Actinobacillus pleuropneumoniae CVCC259 in tissue ",
    "cage fluid (TCF) collected from subcutaneous neck tissue cages of six piglets after a single 2 mg/kg intramuscular dose. The effect is the change in ",
    "log10 CFU/mL over a 24 h incubation of the TCF sample with about 5 x 10^7 CFU/mL of A. ",
    "pleuropneumoniae; the driver is AUC24h/MIC, where AUC24h is the cefquinome concentration of the ",
    "sample multiplied by 24 h (the sample is a static exposure) and MIC = 0.016 ug/mL in TCF. Zhang ",
    "2021 Materials and methods ('Ex vivo PK/PD Integration') prints I = I0 + (I0 - Imax) * Ce^N / ",
    "(Ce^N + IC50^N); the sign of the bracket is a misprint, since Table 4 lists Imax - I0 = -5.08 and ",
    "the printed bacteriostatic and bactericidal AUC24h/MIC values are reproduced only by ",
    "I = I0 + (Imax - I0) * Ce^N / (Ce^N + IC50^N). I0 (+0.72) is the drug-free 24 h change and Imax ",
    "(-4.36) the maximal reduction; this file names them with the canonical e0 and emax. Parameters ",
    "from Zhang 2021 Table 4, TCF column: IC50 = 24.54 h, N = 1.02. These reproduce the printed ",
    "bacteriostatic (4.20 h) and bactericidal (65.81 h) AUC24h/MIC targets but give about 306 h, not the ",
    "printed 391.35 h, for eradication (I = -4); the vignette documents the discrepancy. ",
    "Exposure enters as the covariate ",
    "AUC_CEFQ (the 24 h TCF AUC, h*ug/mL), which the model divides by the fixed MIC. There is no PK ",
    "component: the paper analysed the piglet PK non-compartmentally only. No variability or residual ",
    "error was reported (R^2 only), so there are no etas and addSd is fixed at 0. Sibling models: ",
    "Zhang_2021_cefquinome_serum_aucmic (the same index in serum) and the seven in vitro ",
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
    "Parameter estimates: Table 4, TCF column. Fitted curve: Figure 6B.",
    sep = " "
  )
  vignette <- "Zhang_2021_cefquinome"

  units <- list(
    time = "h",
    dosing = "h*ug/mL (cefquinome AUC24h of the TCF sample, supplied as the covariate AUC_CEFQ)",
    concentration = "log10 CFU/mL (observation: change in A. pleuropneumoniae count over the 24 h incubation)"
  )

  depends <- c("AUC_CEFQ")

  covariateData <- list(
    AUC_CEFQ = list(
      description = "Cefquinome AUC over 24 h of the ex vivo tissue cage fluid sample: the sample's cefquinome concentration multiplied by 24 h",
      units = "h*ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "Zhang 2021 'Ex vivo PK/PD Integration': 'AUC24h was the cefquinome concentration of each sample multiplied by 24 h', because each TCF sample is a static exposure for its 24 h incubation. The samples were taken 0-96 h after a single 2 mg/kg intramuscular dose (TCF Cmax 1.13 ug/mL, Table 3), so AUC24h spans 0 to about 27 h*ug/mL. Set to 0 for the drug-free (pre-dose) sample, which returns e0.",
      source_name = "AUC24h (Zhang 2021 'Ex vivo PK/PD Integration'; Figure 6B x-axis after division by the MIC)"
    )
  )

  population <- list(
    species = "pig (ex vivo tissue cage fluid challenged with Actinobacillus pleuropneumoniae CVCC259)",
    n_subjects = 6L,
    n_studies = 1L,
    weight_range = "about 25 kg",
    sex_female_pct = 50,
    breed = "Duroc x Landrace x Yorkshire",
    organism = "Actinobacillus pleuropneumoniae strain CVCC259; cefquinome MIC 0.016 ug/mL in serum and in tissue cage fluid (0.008 ug/mL in TSB)",
    disease_state = "healthy piglets with subcutaneous tissue cages; the infection challenge is ex vivo only",
    dose_range = "single 2 mg/kg intramuscular (intragluteal) cefquinome dose; TCF sampled at 0, 0.25, 0.5, 1, 3, 6, 9, 12, 24, 48, 72 and 96 h",
    regions = "China (Henan Institute of Science and Technology, Xinxiang; South China Agricultural University, Guangzhou)",
    notes = "Tissue cages implanted subcutaneously on each side of the neck and left 4-5 weeks to fill with TCF. Ex vivo time-kill: 5 uL of about 10^9 CFU/mL culture added to 0.5 mL TCF (about 5 x 10^7 CFU/mL), 37 C, 5% CO2, counted at 0, 1, 3, 6, 9, 12 and 24 h; the effect fitted is the change over 24 h. TCF non-compartmental PK (Table 3): Cmax 1.13 ug/mL, Tmax 2.60 h, terminal half-life 12.22 h, AUCinf 20.82 ug*h/mL."
  )

  ini({
    # Zhang 2021 'Ex vivo PK/PD Integration', corrected sign (see
    # description): I = I0 + (Imax - I0) * Ce^N / (Ce^N + IC50^N).
    # Canonical roles: e0 = I0 (drug-free change), emax = Imax (maximal
    # change). Both are signed log10 changes and stay on the natural scale.
    e0 <- 0.72
    label("Change in A. pleuropneumoniae count over 24 h in drug-free TCF; I0 in Zhang 2021 (log10 CFU/mL)") # Zhang 2021 Table 4, TCF, I0 = 0.72 Log10 CFU/mL
    emax <- -4.36
    label("Maximal change in A. pleuropneumoniae count over 24 h; Imax in Zhang 2021, negative = reduction (log10 CFU/mL)") # Zhang 2021 Table 4, TCF, Imax = -4.36 Log10 CFU/mL (Imax - I0 printed as -5.08)
    lec50 <- log(24.54)
    label("Log AUC24h/MIC producing half the maximal change IC50 (h)") # Zhang 2021 Table 4, TCF, IC50 = 24.54 h
    lhill <- log(1.02)
    label("Log Hill coefficient N of the index-effect curve (unitless)") # Zhang 2021 Table 4, TCF, Slope (N) = 1.02

    # Measured strain property, the denominator of the index.
    mic <- fixed(0.016)
    label("Cefquinome MIC against A. pleuropneumoniae CVCC259 in piglet tissue cage fluid (ug/mL)") # Zhang 2021 Results, 'PK of Cefquinome and Ex vivo Antibacterial Activity': MICs 0.016 ug/ml in serum and TCF

    # Zhang 2021 Figure 6B reports R^2 only, no residual SD.
    addSd <- fixed(0)
    label("Additive residual SD on the 24 h change in log10 CFU/mL; not reported in Zhang 2021 (unitless)") # Zhang 2021 Figure 6B reports R^2 only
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
