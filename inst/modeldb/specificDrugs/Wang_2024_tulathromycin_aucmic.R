Wang_2024_tulathromycin_aucmic <- function() {
  description <- "In vitro (Actinobacillus pleuropneumoniae strain CVCC259). Inhibitory sigmoid Emax PK/PD-index model for the antibacterial effect of tulathromycin against A. pleuropneumoniae in Wang 2024's peristaltic pump infection model, which reproduces the tulathromycin terminal half-life in pig lung (set to 142 h). Wang 2024 Materials and methods (PK/PD analysis) fits I = Imax - (Imax - I0) * Ce^N / (Ce^N + IC50^N), where I is the antibacterial effect, defined as the MAXIMUM change in the bacterial count over the 168 h after a single dose in log10 CFU/mL (NEGATIVE = reduction), and Ce is the PK/PD index AUC168h/MIC99. Parameters from Wang 2024 Table 3: Imax = 1.04 log10 CFU/mL (the change in the drug-free control, here e0), Imax - I0 = -12.22 log10 CFU/mL (the signed span from the control change to the change at saturating exposure, carried here as the positive amplitude imax = 12.22), IC50 = 450.92 h and Hill N = 0.43. The paper's labels and the sign of its span row do not follow the printed equation literally: the text calls Imax the maximum effect and I0 the control change, while Table 3 assigns the control change (1.04, equal to the Table 2 control) to Imax, and substituting Imax - I0 = -12.22 into the printed equation would make the count RISE with exposure. The reading used here, I = 1.04 - 12.22 * f, is fixed by three independent checks: it reproduces the paper's stated bacteriostatic, bactericidal and eradication targets (1.80, 87.42 and 198.00 h) to 0.01 h, it overlays the fitted line of Wang 2024 Figure 4, and an unweighted least-squares fit of the same equation to the Table 2 group means returns 1.040, 12.222, 451.0 h and 0.431. The index is formed as the covariate AUC_TULATHROMYCIN_INVITRO divided by the parameter mic, which holds the MIC99 of 1.4 ug/mL; dividing the Table 1 AUC168h by 1.4 reproduces every Table 2 AUC168h/MIC99 value. The output Cc is the predicted effect I itself, with no bacterial state, because I is a maximum change over the course rather than a count at a fixed time. AUC168h/MIC99 was the index the paper selected (R2 = 0.9867, versus 0.9826 for Cmax/MIC99 and 0.8168 for %T > MIC99, for which no parameters or curve were published). Wang 2024 reports no between-replicate variability and no residual error magnitude, so no eta parameters are present and addSd is held at zero for typical-value simulation. Sibling model from the same paper: Wang_2024_tulathromycin_cmaxmic."
  reference <- paste(
    "Wang H, Zhang L. (2024).",
    "Susceptibility evaluation and PK/PD integration of tulathromycin against",
    "Actinobacillus pleuropneumoniae during the mutant selection window.",
    "Frontiers in Veterinary Science 11:1407907.",
    "doi:10.3389/fvets.2024.1407907. PMID: 39051006. PMCID: PMC11267949.",
    sep = " "
  )
  vignette <- "Wang_2024_tulathromycin"
  units <- list(
    time = "h",
    dosing = "h*ug/mL (tulathromycin AUC from 0 to 168 h in the pump medium, supplied as a covariate)",
    concentration = "log10 CFU/mL (observation; the maximum change in the A. pleuropneumoniae count over the 168 h after a single dose)"
  )

  depends <- c("AUC_TULATHROMYCIN_INVITRO")

  covariateData <- list(
    AUC_TULATHROMYCIN_INVITRO = list(
      description = "Tulathromycin area under the medium concentration-time curve from 0 to 168 h after a single dose in a peristaltic pump in-vitro dynamic model, the numerator of the AUC168h/MIC99 index",
      units = "h*ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "Wang 2024 measured the pump concentrations by HPLC-MS/MS at 0-168 h after adding 0.7-44.8 ug/mL to both chambers once, and computed AUC168h non-compartmentally in WinNonlin (Table 1: 57.68 to 3489.91 h*ug/mL). Dividing each Table 1 mean by 1.4 ug/mL reproduces the Table 2 AUC168h/MIC99 column to within rounding, e.g. 57.68 / 1.4 = 41.20 h. Set to 0 for the drug-free control so the sigmoid term vanishes and the prediction equals e0.",
      source_name = "AUC168h (Wang 2024 Materials and methods, PK/PD analysis; Table 1; Table 2 as AUC168h/MIC99)"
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
    notes = "Wang 2024 Table 2 gives one mean effect per dose group (8 points including the control). The paper defines bacteriostatic, bactericidal and eradication effects as 0, 3 and 4 log10 CFU/mL reductions. The MIC rose up to 32-fold after 72 h in the middle and lower part of the mutant selection window (Figure 3), and the paper recommends avoiding AUC168h/MIC99 between 356.86 and 620.34 h."
  )

  ini({
    # Wang 2024 Materials and methods (PK/PD analysis), printed equation:
    #   I = Imax - (Imax - I0) * Ce^N / (Ce^N + IC50^N)
    # Table 3 assigns the control change to Imax (1.04, equal to the
    # Table 2 control row) and prints the span row 'Imax - I0' as -12.22.
    # The span is carried here as a positive amplitude so that
    # I = e0 - imax * f, which reproduces the paper's targets and its
    # Figure 4 line; taken literally the printed sign would make the
    # count rise with exposure. e0 is a signed change, so it stays on the
    # natural scale.
    e0 <- 1.04
    label("Change in A. pleuropneumoniae count in the drug-free control over 168 h; Imax in Wang 2024 Table 3 (log10 CFU/mL)") # Wang 2024 Table 3, Imax = 1.04 Log10 CFU/mL
    limax <- log(12.22)
    label("Log span from the control change to the change at saturating exposure; |Imax - I0| in Wang 2024 Table 3 (log10 CFU/mL)") # Wang 2024 Table 3, Imax - I0 = -12.22 Log10 CFU/mL
    lec50 <- log(450.92)
    label("Log AUC168h/MIC99 producing half the maximal span IC50 (h)") # Wang 2024 Table 3, IC50 = 450.92 h
    lhill <- log(0.43)
    label("Log Hill coefficient N of the index-effect curve (unitless)") # Wang 2024 Table 3, Slope (N) = 0.43

    # The index denominator is the MIC99 (concentration inhibiting growth
    # by 99%), not the MIC of 2 ug/mL. FIXED: a measured strain property.
    # Dividing the Table 1 AUC168h by 1.4 reproduces the Table 2 index.
    mic <- fixed(1.4)
    label("Tulathromycin MIC99 against A. pleuropneumoniae CVCC259 on Mueller-Hinton agar (ug/mL)") # Wang 2024 Results, MIC, MIC99, MPCpr, and MPC: MIC99 = 1.4 ug/mL

    # Wang 2024 reports R2 = 0.9867 for this fit and no residual SD.
    addSd <- fixed(0)
    label("Additive residual SD on the change in log10 CFU/mL; not reported in Wang 2024 (log10 CFU/mL)") # Wang 2024 Results, PK/PD integration, reports R2 only
  })

  model({
    imax <- exp(limax)
    ec50 <- exp(lec50)
    hill <- exp(lhill)

    # PK/PD index AUC168h/MIC99 (units: h)
    aucmic <- AUC_TULATHROMYCIN_INVITRO / mic

    # Maximum change in log10 CFU/mL over 168 h (negative = reduction):
    # e0 at zero exposure, e0 - imax at saturating exposure.
    Cc <- e0 - imax * aucmic^hill / (ec50^hill + aucmic^hill)
    Cc ~ add(addSd)
  })
}
