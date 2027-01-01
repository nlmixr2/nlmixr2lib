Jiang_2022_cefquinome_2014rqg_cfu8 <- function() {
  description <- paste0(
    "Ex vivo (Staphylococcus aureus 2014RQG-33.15 in milk from lactating Holstein dairy cows). ",
    "Inhibitory sigmoid Emax PK/PD-index model for the antibacterial effect of cefquinome ",
    "against the bovine-mastitis clinical isolate S. aureus 2014RQG-33.15 at an initial inoculum of 10^8 CFU/mL, from an ex vivo ",
    "time-kill design in which the bacteria were incubated for 24 h in milk collected from cows ",
    "given three intramammary infusions of 75 mg cefquinome per gland 12 h apart. ",
    "Jiang 2022 parameterises the effect as E = E0 - Emax * Ce^N / (EC50^N + Ce^N), where E is ",
    "the SIGNED change in log10 CFU/mL after 24 h of incubation relative to the initial inoculum ",
    "(positive = net growth, negative = net kill), E0 is that change in drug-free control milk, ",
    "Emax is the (positive) difference between the control growth and the greatest kill, and Ce ",
    "is the PK/PD index AUC0-24/MIC. The file uses the canonical signed-increment convention, ",
    "emax = -(Jiang 2022 Emax), and writes the algebraically identical ",
    "E = e0 + emax * Ce^N / (Ce^N + EC50^N). ",
    "Parameters from Jiang 2022 Table 2, column 2014RQG-33.15, 10^8 CFU/mL: e0 = 1.41 log10 CFU/mL, ",
    "Emax = 9.13 log10 CFU/mL (packaged as emax = -9.13), EC50 = 5405 h, ",
    "Hill N = 1.15 (R^2 = 0.89, Figure 4F). CAUTION: this is one of three Table 2 columns whose printed estimates do NOT reproduce the breakpoints printed beneath them. Solving the packaged curve for E = 0, -3 and -4 returns AUC0-24/MIC = 1232, 5095 and 7486 h against the Table 2 values 2138, 5337 and 6886 h (-42%, -5% and +9%). The printed estimates are packaged unchanged; see the vignette for the analysis. ",
    "There is NO PK component: Jiang 2022 analysed the milk concentrations non-compartmentally in ",
    "WinNonlin (Table 1) and published no structural PK model, so exposure enters as the externally ",
    "supplied covariate AUCMIC_CEFQ, carried as the already-formed AUC0-24/MIC ratio. ",
    "Jiang 2022 reports neither between-sample variability nor a residual error magnitude for the ",
    "fit, so there are no eta parameters and addSd is FIXED at 0; the model is intended for ",
    "typical-value simulation. Sibling models from the same paper: Jiang_2022_cefquinome_atcc29213_cfu6, Jiang_2022_cefquinome_atcc29213_cfu8, Jiang_2022_cefquinome_b4048rh_cfu6, Jiang_2022_cefquinome_b4048rh_cfu8, Jiang_2022_cefquinome_2014rqg_cfu6."
  )
  reference <- paste(
    "Jiang L, Xiao X, Yan K, Deng T, Wang Z. (2022).",
    "Ex vivo pharmacokinetics and pharmacodynamics modeling and optimal regimens evaluation",
    "of cefquinome against bovine mastitis caused by Staphylococcus aureus.",
    "Frontiers in Veterinary Science 9:837882.",
    "doi:10.3389/fvets.2022.837882. PMID: 35350432. PMCID: PMC8957881.",
    "Model equation: Materials and Methods, 'Ex vivo PK/PD Time-Killing Curve and PK/PD Analysis'.",
    "Parameter estimates: Table 2, column 2014RQG-33.15, 10^8 CFU/mL. Fitted curve: Figure 4F.",
    sep = " "
  )
  vignette <- "Jiang_2022_cefquinome"

  units <- list(
    time = "h",
    dosing = "h (cefquinome AUC0-24/MIC index, supplied as a covariate)",
    concentration = "log10 CFU/mL (observation: signed 24 h change in bacterial count)"
  )

  depends <- c("AUCMIC_CEFQ")

  covariateData <- list(
    AUCMIC_CEFQ = list(
      description = "Cefquinome PK/PD index: area under the milk concentration-time curve over 24 h divided by the MIC of the challenge strain (AUC0-24/MIC)",
      units = "h",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Jiang 2022 calculated AUC0-24/MIC 'for each sample' of milk collected 0 to 84 h after ",
        "the third intramammary infusion; in an ex vivo design each milk sample holds a static ",
        "cefquinome concentration over the 24 h incubation, so the index is conventionally 24 h ",
        "times the sample concentration divided by the MIC. Jiang 2022 does not state whether the ",
        "denominator was the broth MIC (1 ug/mL for 2014RQG-33.15) or the milk MIC ",
        "(2 ug/mL; Supplementary Table S3), so the index is carried as the ratio the ",
        "authors formed rather than as an absolute AUC divided by a model `mic` parameter. ",
        "Figure 4 spans roughly 0 to 5 x 10^4 h for ATCC 29213, 0 to 6 x 10^3 h for B4048RH-31.4 ",
        "and 0 to 9 x 10^4 h for 2014RQG-33.15. Set to 0 for drug-free control milk so the ",
        "sigmoid term vanishes and the predicted 24 h change reduces to e0. See the vignette ",
        "Assumptions and deviations section."
      ),
      source_name = "AUC0-24/MIC (Jiang 2022 Materials and Methods 'Ce'; Figure 4 x-axis; Table 2)"
    )
  )

  population <- list(
    species = "ex vivo (Staphylococcus aureus 2014RQG-33.15 in milk from lactating Holstein dairy cows)",
    n_subjects = 3L,
    n_studies = 1L,
    weight_range = "700-800 kg (cows supplying the milk)",
    organism = "Staphylococcus aureus 2014RQG-33.15; cefquinome MIC 1 ug/mL in Mueller-Hinton broth and 2 ug/mL in milk (Jiang 2022 Results 'MIC Results' and Supplementary Table S3). The two clinical isolates were screened from 63 S. aureus isolates from clinical bovine mastitis in Jiangsu, China",
    system = "Ex vivo static time-kill assay: inactivated skimmed milk collected 0 to 84 h after the third of three intramammary infusions of cefquinome (Cobactan LC, 75 mg per gland every 12 h) was inoculated with S. aureus at 10^8 CFU/mL and incubated at 37 C for 24 h; counts by tenfold serial dilution on Mueller-Hinton agar (detection limit 10 CFU/mL). The sigmoid Emax model was fitted to AUC0-24/MIC versus the 24 h change in log10 CFU/mL in WinNonlin",
    disease_state = "healthy lactating cows supplying the milk; ex vivo challenge with a bovine-mastitis pathogen. Jiang 2022 uses the 10^6 and 10^8 CFU/mL inocula to represent slight and severe mastitis",
    dose_range = "75 mg cefquinome per gland by intramammary infusion every 12 h for three doses",
    regions = "China (Jiangsu)",
    notes = "Three healthy Holstein dairy cows (12 glands) milked twice daily supplied the milk for both the non-compartmental PK (Table 1: after the third infusion Cmax 1.55 +/- 0.21, AUC0-24 26.12 +/- 2.42 in the paper's printed units, terminal half-life 10.6 +/- 4.01 h) and the ex vivo PD. Jiang 2022 fitted the sigmoid Emax model separately for each of three strains at each of two inocula and reports the six parameter sets side by side in Table 2, so all six are packaged as separate models"
  )

  ini({
    # =================================================================
    # Jiang 2022 Table 2, column 2014RQG-33.15, 10^8 CFU/mL
    # Inhibitory sigmoid Emax PK/PD-index model (Figure 4F)
    # =================================================================
    # Equation as printed (Materials and Methods, 'Ex vivo PK/PD
    # Time-Killing Curve and PK/PD Analysis'):
    #   E = E0 - Emax * Ce^N / (EC50^N + Ce^N)
    # Emax is printed as a positive magnitude (control growth minus the
    # greatest kill). The canonical `emax` is a signed increment added
    # to the baseline, so emax = -(Jiang 2022 Emax) and model() writes
    #   E = e0 + emax * Ce^N / (Ce^N + EC50^N)
    # No value is altered other than the sign. e0 and emax are signed
    # log10 changes and stay on the natural scale; EC50 and N are
    # positive and carried as logs.
    e0 <- 1.41
    label("Change in log10 CFU/mL over 24 h in drug-free control milk E0 (log10 CFU/mL)") # Jiang 2022 Table 2, column 2014RQG-33.15, 10^8 CFU/mL, row 'E0' = 1.41
    emax <- -9.13
    label("Maximal change in the 24 h log10 CFU/mL response produced by cefquinome; negative = kill (log10 CFU/mL)") # Jiang 2022 Table 2, column 2014RQG-33.15, 10^8 CFU/mL, row 'Emax' = 9.13 (printed positive; sign flipped to the signed-increment convention)
    lec50 <- log(5405)
    label("Log AUC0-24/MIC producing half the maximal effect EC50 (h)") # Jiang 2022 Table 2, column 2014RQG-33.15, 10^8 CFU/mL, row 'EC50' = 5405
    lhill <- log(1.15)
    label("Log Hill coefficient N, steepness of the AUC0-24/MIC-effect curve (unitless)") # Jiang 2022 Table 2, column 2014RQG-33.15, 10^8 CFU/mL, row 'N' = 1.15

    # =================================================================
    # Residual error
    # =================================================================
    # Jiang 2022 reports only R^2 (Figure 4F, R^2 = 0.89) for
    # this fit, with no residual SD and no standard errors, so the
    # residual SD is held at zero for typical-value simulation.
    addSd <- fixed(0)
    label("Additive residual SD on the 24 h change; 0; not reported in Jiang 2022 (log10 CFU/mL)") # Jiang 2022 Figure 4F reports R^2 only
  })

  model({
    ec50 <- exp(lec50)
    hill <- exp(lhill)

    # PK/PD index driving the sigmoid, supplied as an already-formed
    # ratio (see the covariateData notes).
    ce <- AUCMIC_CEFQ

    # Jiang 2022 inhibitory sigmoid Emax equation with a signed emax.
    # Cc is the SIGNED change in log10 CFU/mL after 24 h of incubation
    # in milk relative to the initial inoculum (positive = net growth,
    # negative = net kill); it equals e0 at zero exposure and approaches
    # e0 + emax at saturating exposure.
    Cc <- e0 + emax * ce^hill / (ce^hill + ec50^hill)
    Cc ~ add(addSd)
  })
}
