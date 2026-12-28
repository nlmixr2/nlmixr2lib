Wang_2024_tulathromycin_cmaxmic <- function() {
  description <- "In vitro (Actinobacillus pleuropneumoniae strain CVCC259). Inhibitory sigmoid Emax PK/PD-index model for the antibacterial effect of tulathromycin against A. pleuropneumoniae in Wang 2024's peristaltic pump infection model (pig-lung half-life of 142 h), driven by the Cmax/MIC99 index. Same equation as the sibling Wang_2024_tulathromycin_aucmic, I = e0 - imax * Ce^N / (Ce^N + IC50^N), where I is the MAXIMUM change in the bacterial count over the 168 h after a single dose in log10 CFU/mL (NEGATIVE = reduction) and Ce is Cmax/MIC99. Wang 2024 fitted this index (R2 = 0.9826, second to AUC168h/MIC99 at 0.9867) and drew the fitted line in Figure 5 but printed no parameter values for it. The values here were read from Figure 5 by the maintainers: an unweighted least-squares fit of the equation to the eight Table 2 group means (Cmax/MIC99 against I) gives e0 = 1.037, imax = 10.95, IC50 = 3.059 and N = 0.4712, and that curve lies on the digitised Figure 5 line with a median absolute difference of 0.007 log10 CFU/mL (95th percentile 0.06) over Cmax/MIC99 0.3-35. The same fit applied to the AUC168h/MIC99 column returns the paper's printed Table 3 parameters (1.040, 12.222, 451.0 h, 0.431), which shows it is the fit Wang 2024 performed. With these values the Cmax/MIC99 needed for bacteriostatic, bactericidal and eradication effects (0, 3 and 4 log10 reductions) are 0.025, 0.98 and 2.17; the paper does not print these. The index is formed as the covariate CMAX_TULATHROMYCIN_INVITRO divided by the parameter mic, which holds the MIC99 of 1.4 ug/mL; dividing the Table 1 Cmax by 1.4 reproduces every Table 2 Cmax/MIC99 value to within 0.01. The output Cc is the predicted effect I itself, with no bacterial state. Wang 2024 reports no between-replicate variability and no residual error magnitude, so no eta parameters are present and addSd is held at zero for typical-value simulation. Sibling model from the same paper: Wang_2024_tulathromycin_aucmic (the paper's selected index, with printed parameters)."
  reference <- paste(
    "Wang H, Zhang L. (2024).",
    "Susceptibility evaluation and PK/PD integration of tulathromycin against",
    "Actinobacillus pleuropneumoniae during the mutant selection window.",
    "Frontiers in Veterinary Science 11:1407907.",
    "doi:10.3389/fvets.2024.1407907. PMID: 39051006. PMCID: PMC11267949.",
    "Parameters read from Figure 5 (fitted Cmax/MIC99 curve) by refitting the",
    "Table 2 group means; see the vignette.",
    sep = " "
  )
  vignette <- "Wang_2024_tulathromycin"
  units <- list(
    time = "h",
    dosing = "ug/mL (tulathromycin peak medium concentration after a single dose, supplied as a covariate)",
    concentration = "log10 CFU/mL (observation; the maximum change in the A. pleuropneumoniae count over the 168 h after a single dose)"
  )

  depends <- c("CMAX_TULATHROMYCIN_INVITRO")

  covariateData <- list(
    CMAX_TULATHROMYCIN_INVITRO = list(
      description = "Tulathromycin peak medium concentration after a single dose in a peristaltic pump in-vitro dynamic model, the numerator of the Cmax/MIC99 index",
      units = "ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "Wang 2024 measured the pump concentrations by HPLC-MS/MS and took Cmax non-compartmentally in WinNonlin (Table 1: 0.78 to 46.37 ug/mL for nominal 0.7 to 44.8 ug/mL). Dividing each Table 1 mean by 1.4 ug/mL reproduces the Table 2 Cmax/MIC99 column to within 0.01 (Table 2 averages the replicate ratios), e.g. 0.78 / 1.4 = 0.56. Set to 0 for the drug-free control so the sigmoid term vanishes and the prediction equals e0.",
      source_name = "Cmax (Wang 2024 Materials and methods, PK/PD analysis; Table 1; Table 2 and Figure 5 as Cmax/MIC99)"
    )
  )

  population <- list(
    species = "in vitro (Actinobacillus pleuropneumoniae strain CVCC259 culture)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    organism = "Actinobacillus pleuropneumoniae standard strain CVCC259 (China Veterinary Culture Collection Center, Qingdao). On Mueller-Hinton agar with 4% fetal bovine serum and 1% NAD: MIC 2, MIC99 1.4, MPCpr 64 and MPC 44.8 ug/mL, giving a mutant selection window of 1.4-44.8 ug/mL (selection index 32)",
    system = "Peristaltic pump infection model: a fresh-TSB storage chamber feeding a three-neck central chamber on a 37 C stirrer, draining to an elimination chamber, with a 10 mL 1000 kDa dialysis tube in the central chamber holding the culture; flow Q = kel * Vc with kel = 0.693/142 1/h to mimic the tulathromycin terminal half-life in pig lung (Benchaoui 2004). Measured half-lives 133.9-158.7 h (mean 147.8 h)",
    starting_inoculum = "logarithmic-phase culture at about 10^8 CFU/mL added to the dialysis tube",
    concentration_range = "0 (control), 0.7, 1.4, 2.8, 5.6, 11.2, 22.4 and 44.8 ug/mL (0.5 to 32 x MIC99), a single addition to the central chamber and the dialysis tube at time 0",
    sampling = "Counts and concentrations at 0, 1, 3, 6, 9, 12, 24, 36, 48, 72, 96, 120, 144 and 168 h; each dose group in triplicate",
    disease_state = "not applicable (in vitro)",
    regions = "China",
    notes = "Wang 2024 Table 2 gives one mean effect per dose group (8 points including the control). The %T > MIC99 index was also fitted (R2 = 0.8168) but neither its parameters nor its curve were published, so it is not packaged."
  )

  ini({
    # Same equation as Wang_2024_tulathromycin_aucmic,
    #   I = e0 - imax * Ce^N / (Ce^N + IC50^N), Ce = Cmax/MIC99.
    # Wang 2024 printed no parameters for this index; the values were read
    # from the fitted line of Figure 5 (see the vignette).
    e0 <- 1.037
    label("Change in A. pleuropneumoniae count at zero exposure over 168 h (log10 CFU/mL)") # Digitised by the maintainers from Wang 2024 Figure 5 (fit of the Table 2 means; curve matches the drawn line)
    limax <- log(10.95)
    label("Log span from the zero-exposure change to the change at saturating exposure (log10 CFU/mL)") # Digitised by the maintainers from Wang 2024 Figure 5 (fit of the Table 2 means; curve matches the drawn line)
    lec50 <- log(3.059)
    label("Log Cmax/MIC99 producing half the maximal span IC50 (unitless)") # Digitised by the maintainers from Wang 2024 Figure 5 (fit of the Table 2 means; curve matches the drawn line)
    lhill <- log(0.4712)
    label("Log Hill coefficient N of the index-effect curve (unitless)") # Digitised by the maintainers from Wang 2024 Figure 5 (fit of the Table 2 means; curve matches the drawn line)

    # FIXED: a measured strain property. Dividing the Table 1 Cmax by 1.4
    # reproduces the Table 2 Cmax/MIC99 column.
    mic <- fixed(1.4)
    label("Tulathromycin MIC99 against A. pleuropneumoniae CVCC259 on Mueller-Hinton agar (ug/mL)") # Wang 2024 Results, MIC, MIC99, MPCpr, and MPC: MIC99 = 1.4 ug/mL

    addSd <- fixed(0)
    label("Additive residual SD on the change in log10 CFU/mL; not reported in Wang 2024 (log10 CFU/mL)") # Wang 2024 Results, PK/PD integration, reports R2 = 0.9826 only
  })

  model({
    imax <- exp(limax)
    ec50 <- exp(lec50)
    hill <- exp(lhill)

    # PK/PD index Cmax/MIC99 (unitless)
    cmaxmic <- CMAX_TULATHROMYCIN_INVITRO / mic

    # Maximum change in log10 CFU/mL over 168 h (negative = reduction).
    Cc <- e0 - imax * cmaxmic^hill / (ec50^hill + cmaxmic^hill)
    Cc ~ add(addSd)
  })
}
