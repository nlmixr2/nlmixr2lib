Wang_2024_danofloxacin_aucmic <- function() {
  description <- "In vitro (Actinobacillus pleuropneumoniae strain CVCC259). Inhibitory sigmoid Emax PK/PD-index model for the antibacterial effect of danofloxacin against A. pleuropneumoniae in Wang 2024's peristaltic pump infection model, which reproduces the danofloxacin elimination half-life in pig lung (set to 12 h). Wang 2024 Materials and methods (PK/PD integration and analysis, Formula 3) fits I = Imax - (Imax - I0) * Ce^N / (Ce^N + IC50^N) in WinNonlin, where I is the antibacterial effect, defined as the MAXIMUM change in the bacterial count during one 24 h dosing interval in log10 CFU/mL (NEGATIVE = reduction), and Ce is the PK/PD index AUC24h/MIC99. THE PAPER'S LABELS ARE REVERSED RELATIVE TO THIS PACKAGE: Wang 2024 defines Imax as the change in the untreated control and I0 as the maximum change in the treatment groups. This file maps the paper's Imax to e0 (the effect at zero exposure) and the paper's I0 to emax (the effect at saturating exposure), so the model equation reads e0 - (e0 - emax) * f, identical in form to the printed one. Parameters from Wang 2024 Table 5: paper Imax = 0.19 (here e0), paper I0 = -10.95 (here emax), IC50 = 257.66 h, Hill N = 0.53; this curve reproduces the fitted line of Wang 2024 Figure 6. The index is formed as the per-interval covariate AUC_DANOFLOXACIN_INVITRO divided by the parameter mic, which holds the MIC99 of 0.05 ug/mL measured on Mueller-Hinton agar. The output Cc is the predicted per-interval effect I itself, with no bacterial state: I is a within-interval maximum change and the counts recover between doses (Wang 2024 Figure 4), so the per-interval values cannot be summed into a trajectory. AUC24h/MIC99 was the index the paper selected (R2 = 0.8062; Cmax/MIC99 R2 = 0.8063 and %T > MIC99 R2 = 0.6950, for which no parameters were printed). Caveat: the paper's stated AUC24h/MIC99 targets for bacteriostatic (0), bactericidal (-3) and eradication (-4 log10) effects, 9.46, 25.14 and 36.06 h, are NOT reproduced by the printed Table 5 parameters, which reach those effects at 0.12, 46.0 and 99.2 h; see the vignette. Wang 2024 reports no between-replicate variability and no residual error magnitude, so no eta parameters are present and addSd is held at zero for typical-value simulation. Sibling models from the same paper: Wang_2024_danofloxacin_killrate_0to1h, Wang_2024_danofloxacin_killrate_1to3h and Wang_2024_danofloxacin_killrate_0to3h (static sigmoid Emax kill-rate fits)."
  reference <- paste(
    "Wang H, Liao C, Ding K, Zhang L, Wang L. (2024).",
    "Evaluation the kill rate and mutant selection window of danofloxacin against",
    "Actinobacillus pleuropneumoniae in a peristaltic pump model.",
    "BMC Veterinary Research 20:241.",
    "doi:10.1186/s12917-024-04016-9. PMCID: PMC11145865.",
    sep = " "
  )
  vignette <- "Wang_2024_danofloxacin"
  units <- list(
    time = "h",
    dosing = "h*ug/mL (danofloxacin AUC over the current 24 h dosing interval, supplied as a covariate)",
    concentration = "log10 CFU/mL (observation; the maximum change in the A. pleuropneumoniae count during one 24 h dosing interval)"
  )

  depends <- c("AUC_DANOFLOXACIN_INVITRO")

  covariateData <- list(
    AUC_DANOFLOXACIN_INVITRO = list(
      description = "Danofloxacin area under the broth concentration-time curve over the current 24 h dosing interval of a peristaltic pump in-vitro dynamic model, the numerator of the AUC24h/MIC99 index",
      units = "h*ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "Wang 2024 simulated the pump concentrations with Formula 2, C = C0 * exp(-k * t), k = 0.693/12 1/h, three doses of 0.025-0.8 ug/mL at 24 h intervals added to both chambers, and computed AUC24h non-compartmentally in WinNonlin. The Table 4 AUC24h/MIC99 values are reproduced exactly by the linear trapezoidal rule on the 0, 3, 6, 9, 12 and 24 h sampling grid divided by 0.05 ug/mL (vignette), e.g. 0.3295 h*ug/mL for the first 0.025 ug/mL interval. Set to 0 for the untreated control so the sigmoid term vanishes and the prediction equals e0.",
      source_name = "AUC24h (Wang 2024 Materials and methods, PK/PD integration and analysis; Table 4 as AUC24h/MIC99)"
    )
  )

  population <- list(
    species = "in vitro (Actinobacillus pleuropneumoniae strain CVCC259 culture)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    organism = "Actinobacillus pleuropneumoniae standard strain CVCC259, serovar 1 (Chinese Veterinary Culture Collection Center, Qingdao). On Mueller-Hinton agar with 4% newborn bovine serum and 1% NAD: MIC 0.0625, MIC99 0.05 and MPC 0.4 ug/mL, giving a mutant selection window of 0.05-0.4 ug/mL",
    system = "Peristaltic pump in-vitro dynamic infection model: a fresh-medium reservoir feeding a 350 mL three-necked flask holding 300 mL TSB (central chamber) and a 10 mL 1000 kDa dialysis tube carrying the culture, draining to waste; flow Q = kel * Vc with kel = 0.693/12 1/h to mimic the danofloxacin half-life in pig lung (10.46 h, rounded to 12 h)",
    starting_inoculum = "about 10^8 CFU/mL in the dialysis tube",
    concentration_range = "0 (control), 0.025, 0.05, 0.1, 0.2, 0.4 and 0.8 ug/mL, added to both chambers every 24 h for three doses",
    sampling = "Counts at 0, 3, 6, 9, 12 and 24 h after each dose and at 48 and 72 h after the last; each dose group in triplicate",
    disease_state = "not applicable (in vitro)",
    regions = "China",
    notes = "Wang 2024 Table 4 lists 21 interval effects (7 groups x 3 doses); the two later 0.8 ug/mL intervals have no value because no bacteria were detected. The paper defines bacteriostatic, bactericidal and eradication effects as 0, 3 and 4 log10 CFU/mL reductions and recommends avoiding AUC24h/MIC99 between 31.29 and 62.59 h, where the MIC rose 8-fold (0.1 ug/mL group) and 2-fold (0.2 ug/mL group)."
  )

  ini({
    # Wang 2024 Formula 3 (PK/PD integration and analysis):
    #   I = Imax - (Imax - I0) * Ce^N / (Ce^N + IC50^N)
    # Paper labels are reversed relative to this package: the paper's
    # Imax is the control change (here e0) and its I0 the maximum change
    # in the treated groups (here emax). Both are signed log10 changes,
    # so they stay on the natural scale.
    e0 <- 0.19
    label("Change in A. pleuropneumoniae count at zero exposure; Imax in Wang 2024 (log10 CFU/mL)") # Wang 2024 Table 5, Imax = 0.19 Log10 CFU/mL
    emax <- -10.95
    label("Maximal change in A. pleuropneumoniae count at saturating exposure; I0 in Wang 2024 (log10 CFU/mL)") # Wang 2024 Table 5, I0 = -10.95 Log10 CFU/mL
    lec50 <- log(257.66)
    label("Log AUC24h/MIC99 producing half the maximal change IC50 (h)") # Wang 2024 Table 5, IC50 = 257.66 h
    lhill <- log(0.53)
    label("Log Hill coefficient N of the index-effect curve (unitless)") # Wang 2024 Table 5, Slope (N) = 0.53

    # The index denominator is the MIC99 (lowest concentration inhibiting
    # growth by at least 99%), not the MIC. FIXED: a measured strain
    # property. Dividing the trapezoidal AUC24h by 0.05 reproduces every
    # Table 4 AUC24h/MIC99 value (vignette).
    mic <- fixed(0.05)
    label("Danofloxacin MIC99 against A. pleuropneumoniae CVCC259 on Mueller-Hinton agar (ug/mL)") # Wang 2024 Results, MIC, MIC99, and MPC in MHA: MIC99 = 0.05 ug/mL

    # Wang 2024 reports R2 = 0.8062 for this fit and no residual SD.
    addSd <- fixed(0)
    label("Additive residual SD on the per-interval change in log10 CFU/mL; not reported in Wang 2024 (unitless)") # Wang 2024 Figure 6 reports R2 only
  })

  model({
    ec50 <- exp(lec50)
    hill <- exp(lhill)

    # PK/PD index AUC24h/MIC99 (units: h)
    aucmic <- AUC_DANOFLOXACIN_INVITRO / mic

    # Maximum change in log10 CFU/mL within the current 24 h interval
    # (negative = reduction): e0 at zero exposure, emax at saturating
    # exposure.
    Cc <- e0 - (e0 - emax) * aucmic^hill / (ec50^hill + aucmic^hill)
    Cc ~ add(addSd)
  })
}
