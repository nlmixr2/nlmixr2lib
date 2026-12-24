Gu_2015_cefquinome_tmic <- function() {
  description <- paste(
    "Preclinical (pig, castrated cross-bred piglets; Escherichia coli",
    "tissue-cage infection). Inhibitory sigmoid Emax PK/PD-index model of",
    "Gu 2015 relating the percentage of each 12 h dosing interval during",
    "which the tissue-cage-fluid cefquinome concentration exceeds the MIC",
    "(%T>MIC, covariate FTMIC_CEFQ) to the change in E. coli count over that",
    "interval. Cefquinome was given intramuscularly every 12 h for 3 days",
    "(six doses) at 0.2-4 mg/kg; the effect E is the signed change in",
    "log10 CFU/mL across one 12 h interval. The parameters are those of the",
    "fitted curve drawn in Gu 2015 Figure 2 (left panel): zero-exposure",
    "change e0 = -0.09, maximal change emax = -0.63 log10 CFU/mL per 12 h,",
    "Hill coefficient 1.73 (Table 4) and EC50 = 22.5 percent, which the",
    "paper does not print and is read from the drawn curve. Table 4 prints",
    "the plateau magnitudes with garbled roles ('Emax' 0.09 with the sign",
    "dropped, 'E0' -0.54 = the effect range, 'Emax - E0' 0.63 = the",
    "plateau magnitude); see the vignette for the adjudication and for",
    "the published %T>MIC targets (3.97, 17.08, 52.68 percent), which no",
    "single parameter set reproduces. The bacterial density bact (CFU/mL)",
    "is integrated as d/dt(bact) = ln(10) * (E / 12) * bact so that",
    "log10(bact) changes by exactly E across each 12 h interval. There is",
    "no PK component: Gu 2015 analysed tissue-cage-fluid concentrations",
    "non-compartmentally only, so the index is supplied as a time-varying",
    "covariate (one value per 12 h interval). The parallel fits on the",
    "other two indices are Gu_2015_cefquinome_aucmic and",
    "Gu_2015_cefquinome_cmaxmic. No between-animal variability or residual",
    "error was reported, so the model is typical-value only and addSd is",
    "held at 0."
  )
  reference <- paste(
    "Gu M, Zhang N, Zhang L, Xiong M, Yang Y, Gu X, Shen X, Ding H. (2015).",
    "Response of a clinical Escherichia coli strain to repeated cefquinome",
    "exposure in a piglet tissue-cage model.",
    "BMC Veterinary Research 11:169.",
    "doi:10.1186/s12917-015-0486-6.",
    sep = " "
  )
  vignette <- "Gu_2015_cefquinome"
  units <- list(
    time = "h",
    dosing = "none (exposure enters as the %T>MIC covariate FTMIC_CEFQ)",
    concentration = "CFU/mL (bact); log10 CFU/mL (log_cfu)"
  )

  depends <- c("FTMIC_CEFQ")
  paper_specific_compartments <- c("bact")

  compartmentData <- list(
    bact = list(
      analyte = "Escherichia coli (clinical pig isolate, serotype O29)",
      units = "CFU/mL",
      specimen = "tissue",
      verified = TRUE
    )
  )

  covariateData <- list(
    FTMIC_CEFQ = list(
      description = "Percentage of the current 12 h dosing interval during which the cefquinome concentration in tissue-cage fluid exceeds the MIC of the challenge strain (%T > MIC)",
      units = "percent",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-varying: one value per 12 h dosing interval, on the 0-100 percent scale of a 12 h interval (not the 24 h interval of the Wei 2026 founding example). Gu 2015 read it directly from the tissue-cage-fluid concentration-time profile of each cage after each of the six doses (samples 1, 3, 6, 9 and 12 h after every dose), against the MIC of the strain measured in tissue-cage fluid, 0.128 ug/mL. The values ranged from 0 to 100 percent across the 0.2-4 mg/kg regimens. Set to 0 for a drug-free interval.",
      source_name = "%T > MIC (Gu 2015 Methods 'PK/PD integration and modeling', Figure 2 left panel, Table 4)"
    )
  )

  population <- list(
    species = "pig (castrated cross-bred Duroc x Landrace x Yorkshire piglets)",
    n_subjects = 16L,
    n_studies = 1L,
    weight_range = "25-30 kg",
    sex_female_pct = 0,
    organism = paste(
      "Escherichia coli clinical pig isolate (enteroinvasive, serotype O29),",
      "selected for high pathogenicity in mice from the nine of 210 pig",
      "isolates whose agar-dilution MIC equalled the MIC90 of 0.25 ug/mL;",
      "cefquinome MIC in tissue-cage fluid 0.128 ug/mL (micro-dilution). The",
      "MIC did not change during treatment."
    ),
    disease_state = paste(
      "Subcutaneous silicone tissue cages (two per piglet, neck) implanted",
      "3-4 weeks before infection; each cage inoculated with 1 mL of 1.4 x",
      "10^8 CFU/mL E. coli and left untreated for two days, after which the",
      "tissue-cage fluid held about 10^7 CFU/mL."
    ),
    dose_range = paste(
      "Cefquinome sulfate intramuscularly at 0.2, 0.4, 0.6, 0.8, 1, 2 or 4",
      "mg/kg every 12 h for 3 days (six doses), or saline control; 8 groups",
      "of 2 piglets (4 cages)."
    ),
    regions = "China (South China Agricultural University, Guangzhou)",
    notes = paste(
      "Tissue-cage fluid sampled 1, 3, 6, 9 and 12 h after every dose for",
      "cefquinome (HPLC-MS/MS, LLOQ 5 ng/mL) and before every dose for",
      "bacterial counts (MacConkey agar, detection limit 20 CFU/mL).",
      "Steady-state AUC0-12 1.346-20.73 ug*h/mL and Cmax 0.135-2.069 ug/mL",
      "(Table 2). Total 3-day reductions -1.00 to -3.43 log10 CFU/mL",
      "(Table 3). The sigmoid fits were run in WinNonlin; Spearman R^2 0.90",
      "(%T>MIC), 0.62 (AUC0-12/MIC) and 0.61 (Cmax/MIC)."
    )
  )

  ini({
    # Gu 2015 Methods, PK/PD integration: the printed equation is
    #   E = Emax - (Emax - E0) * Ce^N / (Ce^N + EC50^N)
    # with the paper's Emax the change at zero exposure and its E0 the
    # maximal effect -- the reverse of the usual names. Canonical roles:
    #   e0   <- paper 'Emax' (effect at zero exposure)
    #   emax <- paper 'E0'   (maximal drug effect)
    # E is the signed change in log10 CFU/mL over one 12 h dosing
    # interval, so e0 and emax stay on the natural scale.
    #
    # Values are those of the curve drawn in Figure 2 (left panel). Table 4
    # prints 0.09, -0.54 and 0.63 for 'Emax', 'E0' and 'Emax - E0'; the
    # drawn curve starts at -0.09 and levels off at -0.63, so the printed
    # 0.09 is the zero-exposure magnitude without its sign, -0.54 is the
    # effect range and 0.63 is the plateau magnitude. With these three
    # magnitudes and N fixed, the drawn curve is reproduced to 0.002
    # log10 CFU/mL by EC50 = 22.5 (vignette).
    e0 <- -0.09
    label("Change in E. coli count over a 12 h interval at zero %T>MIC (log10 CFU/mL)") # Table 4 'Emax' magnitude 0.09; sign from Figure 2 left panel (curve and all %T>MIC = 0 points below zero)
    emax <- -0.63
    label("Maximal change in E. coli count over a 12 h interval (log10 CFU/mL)") # Table 4 'Emax - E0' magnitude 0.63; Figure 2 left panel plateau about -0.63
    lec50 <- log(22.5)
    label("%T>MIC producing half the maximal effect EC50 (%)") # not printed; least-squares fit to the digitised Figure 2 left-panel curve with e0, emax and N fixed at the printed magnitudes
    lhill <- log(1.73)
    label("Hill coefficient N of the %T>MIC effect curve (unitless)") # Table 4 'Slope (N)' = 1.73

    # Bacterial density at the start of treatment, a design input.
    log10_cfu0 <- fixed(7)
    label("E. coli density in tissue-cage fluid at the first dose (log10 CFU/mL)") # Results 'PK and PD parameter determination': untreated controls remained at about 10^7 CFU/mL; Figure 1 time 0 about 7.1 in every group

    addSd <- fixed(0)
    label("Additive residual SD on log_cfu (log10 CFU/mL)") # not reported (R^2 only, Figure 2)
  })

  model({
    ec50 <- exp(lec50)
    hill <- exp(lhill)

    ce <- FTMIC_CEFQ

    # Signed change in log10 CFU/mL over the current 12 h dosing interval.
    eff_log10 <- e0 - (e0 - emax) * ce^hill / (ce^hill + ec50^hill)

    # Spread the interval change uniformly over the 12 h so log10(bact)
    # changes by exactly eff_log10 between consecutive doses, the times at
    # which Gu 2015 counted bacteria.
    d/dt(bact) <- log(10) * (eff_log10 / 12) * bact
    bact(0) <- 10^log10_cfu0

    log_cfu <- log10(bact + 1)
    log_cfu ~ add(addSd)
  })
}
