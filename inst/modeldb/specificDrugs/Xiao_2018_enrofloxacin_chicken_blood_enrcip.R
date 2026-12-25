Xiao_2018_enrofloxacin_chicken_blood_enrcip <- function() {
  description <- paste0(
    "Preclinical (chicken, broiler chicks). Sigmoid Emax PK/PD-index model for the in vivo ",
    "antibacterial effect of oral enrofloxacin against Escherichia coli O78 in an ",
    "intramuscular-challenge systemic colibacillosis model in seven-day-old chicks. This file ",
    "carries the BLOOD fit driven by the AUC0-24/MIC of the COMBINED serum concentration of ",
    "enrofloxacin and its active metabolite ciprofloxacin, (AUC_ENRO + AUC_CIPROFLOXACIN) / ",
    "mic (Table 5). Xiao 2018 fitted E = E0 + Emax * Ce^N / (EC50^N + Ce^N) in WinNonlin 6.1, ",
    "where E is the change in blood E. coli load (log10 CFU/mL) after three daily doses ",
    "relative to before treatment and Ce is the index. Emax is encoded as the ABSOLUTE ",
    "maximal effect (the level E approaches at saturating exposure), E = e0 + (emax - e0) * ",
    "Ce^N / (EC50^N + Ce^N): the published curves of Figures 3 and 4 level off at the ",
    "tabulated Emax values (-5.8, -4.7 and -4.4), the abstract reports Emax 'ranging from ",
    "-4.4 to -5.8 Log10 cfu/mL', and the lung 4-log targets of Tables 4 and 5 are unreachable ",
    "if Emax were added to E0 (plateau -2.11). The tabulated EC50 and N do not reproduce the ",
    "paper's own 1-, 3- and 4-log kill targets or the drawn curves exactly; the values are ",
    "Table 5 verbatim and the discrepancies are quantified in the vignette. There is NO PK ",
    "component: Xiao 2018 analysed serum enrofloxacin and ciprofloxacin non-compartmentally ",
    "(Tables 2 and 3) and published no structural PK model, so exposure enters as covariates. ",
    "No residual SD or between-animal variability is reported, so there are no etas and addSd ",
    "is FIXED at 0 (typical-value simulation only). Sibling models: ",
    "Xiao_2018_enrofloxacin_chicken_blood_enr, Xiao_2018_enrofloxacin_chicken_liver_enr, ",
    "Xiao_2018_enrofloxacin_chicken_lung_enr, Xiao_2018_enrofloxacin_chicken_liver_enrcip, ",
    "Xiao_2018_enrofloxacin_chicken_lung_enrcip."
  )
  reference <- paste(
    "Xiao X, Jiang L, Lan W, Jiang Y, Wang Z. (2018).",
    "In vivo pharmacokinetic/pharmacodynamic modeling of enrofloxacin against",
    "Escherichia coli in broiler chickens. BMC Veterinary Research 14:374.",
    "doi:10.1186/s12917-018-1698-3. PMCID: PMC6267815.",
    "Model equation: Methods, 'Pharmacokinetics and Pharamcodynamics integration and modeling'.",
    "Parameter estimates and kill targets: Table 5, Blood column.",
    "Non-compartmental PK: Tables 2 and 3. AUC0-24/MIC per dose: Results, 'In vivo PK/PD analysis'.",
    "MIC: Table 1. Fitted curve and data: Figure 4.",
    sep = " "
  )
  vignette <- "Xiao_2018_enrofloxacin_chicken"

  units <- list(
    time = "h",
    dosing = "h*ug/mL (serum AUC0-24, supplied as covariates)",
    concentration = "log10 CFU/mL (observation; the signed change in blood E. coli load after the 3-day treatment course)"
  )

  depends <- c("AUC_ENRO", "AUC_CIPROFLOXACIN")

  covariateData <- list(
    AUC_ENRO = list(
      description = "Enrofloxacin serum area under the concentration-time curve from 0 to 24 h after a single oral dose (AUC0-24), the first summand of the numerator of the AUC0-24/MIC PK/PD index",
      units = "h*ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Used here as the SERUM (not intestinal-content) enrofloxacin AUC0-24 after a single oral ",
        "dose to E. coli O78-infected chicks. Xiao 2018 measured it non-compartmentally at 1, 10 ",
        "and 20 mg/kg (Table 2: 1.64, 17.95 and 30.07 ug*h/mL) and obtained the other ",
        "efficacy-study doses from the linear dose-AUC relationship (r^2 = 0.9868; least-squares ",
        "refit AUC0-24 = 1.1456 + 1.4911 * dose); that refit divided by mic = 0.5 ug/mL ",
        "reproduces all eight enrofloxacin AUC0-24/MIC values in the Results (5.27 to 61.93 h) to ",
        "0.01. Set to 0 for the untreated control so the sigmoid term vanishes and the predicted ",
        "change equals e0."
      ),
      source_name = "AUC0-24 (Xiao 2018 Table 2; Results, 'In vivo PK/PD analysis')"
    ),
    AUC_CIPROFLOXACIN = list(
      description = "Ciprofloxacin (active metabolite of enrofloxacin) serum area under the concentration-time curve from 0 to 24 h after a single oral enrofloxacin dose (AUC0-24), the second summand of the numerator of the combined AUC0-24/MIC PK/PD index",
      units = "h*ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Serum AUC0-24 of ciprofloxacin formed from enrofloxacin after a single oral enrofloxacin ",
        "dose. Xiao 2018 Table 3 reports 0.61, 1.42 and 4.93 ug*h/mL at 1, 10 and 20 mg/kg ",
        "enrofloxacin; the least-squares line (r^2 = 0.9035, as printed) divided by mic ",
        "reproduces the Results ciprofloxacin AUC0-24/MIC column (0.36 to 6.80 h) at 1-15 mg/kg. ",
        "The Results print 13.24 h at 20 mg/kg, but Figure 4 places that group at a combined ",
        "index of 71.0 = 61.93 + 9.10, the regression value; see the vignette. Set to 0 for the ",
        "untreated control."
      ),
      source_name = "AUC0-24 (Xiao 2018 Table 3; Results, 'In vivo PK/PD analysis')"
    )
  )

  population <- list(
    species = "chicken (broiler chicks), infected with Escherichia coli O78",
    n_subjects = 54L,
    n_studies = 1L,
    age_range = "7 days at challenge (one-day-old on arrival, 6-day acclimation)",
    weight_range = "35.2-45.6 g on arrival",
    sex_female_pct = 50,
    organism = "Escherichia coli O78 clinical isolate from a broiler with colibacillosis. MIC 0.5 ug/mL for both enrofloxacin and ciprofloxacin in Mueller-Hinton broth (0.5 ug/mL for enrofloxacin in serum); MBC 0.5 (enrofloxacin) and 1 (ciprofloxacin) ug/mL; enrofloxacin MPC 3.2 ug/mL (Table 1). The broth MIC is the index denominator",
    system = "Systemic colibacillosis by intramuscular injection of 0.5 mL of an approximately 10^7 CFU/mL E. coli O78 culture into the chest muscle. Loads 24 h after challenge: 7.2 +/- 0.92 log10 CFU/mL (blood), 6.4 +/- 0.14 log10 CFU/g (liver) and 6.1 +/- 0.17 log10 CFU/g (lung); mortality 10%",
    disease_state = "experimental systemic Escherichia coli O78 infection (colibacillosis)",
    dose_range = "0 (control), 1, 2, 5, 7.5, 10, 12.5, 15 and 20 mg/kg enrofloxacin per day for 3 successive days (oral gavage); blood, liver and lung cultured 24 h after the last dose",
    regions = "China (Yangzhou University)",
    notes = "324 broilers in total (mixed sex 50:50): 280 infected birds for single-dose oral pharmacokinetics at 1, 10 and 20 mg/kg (10 birds per time point, serum to 24 h, HPLC-fluorescence, non-compartmental analysis in WinNonlin 6.1) and 54 infected birds in nine groups of six for the efficacy study the models were fitted to. Xiao 2018 fitted the same sigmoid Emax structure to the blood, liver and lung loads against two indices (enrofloxacin alone, Table 4; enrofloxacin plus ciprofloxacin, Table 5), packaged as six model files."
  )

  ini({
    # =================================================================
    # Xiao 2018 Table 5, Blood column
    # =================================================================
    # Printed equation (Methods, 'Pharmacokinetics and Pharamcodynamics
    # integration and modeling'): E = E0 + Emax * Ce^N / (EC50^N + Ce^N).
    # Emax is negative in the table and is the level the fitted curves of
    # Figure 4 approach at high exposure, so it is encoded as the absolute
    # maximal effect: E = e0 + (emax - e0) * Ce^N / (EC50^N + Ce^N).
    # e0 and emax are signed log10 changes and stay on the natural scale.
    e0 <- 1.78
    label("Change in blood E. coli load without drug E0 (log10 CFU/mL)") # Xiao 2018 Table 5, Blood column, 'E0 (Log 10 cfu/mL)' = 1.78
    emax <- -5.8
    label("Maximal change in blood E. coli load at saturating exposure Emax; negative = reduction (log10 CFU/mL)") # Xiao 2018 Table 5, Blood column, 'Emax (Log 10 cfu/mL)' = -5.8
    lec50 <- log(18.28)
    label("Log AUC0-24/MIC producing half the maximal change EC50 (h)") # Xiao 2018 Table 5, Blood column, EC50 = 18.28
    lhill <- log(4.19)
    label("Log Hill coefficient N of the index-effect curve (unitless)") # Xiao 2018 Table 5, Blood column, 'Slope (N)' = 4.19

    # =================================================================
    # Minimum inhibitory concentration (index denominator)
    # =================================================================
    # FIXED: a measured strain property. Enrofloxacin and ciprofloxacin
    # share the value; dividing the Table 2 dose-AUC regression by 0.5
    # reproduces the Results AUC0-24/MIC column.
    mic <- fixed(0.5)
    label("Enrofloxacin and ciprofloxacin MIC against E. coli O78 in MH broth (ug/mL)") # Xiao 2018 Table 1, MIC = 0.5 ug/mL for ENR (broth) and CIP (broth)

    # =================================================================
    # Residual error
    # =================================================================
    # Figure 4 gives R^2 = 0.89 for this fit and no residual SD or
    # standard errors.
    addSd <- fixed(0)
    label("Additive residual SD on the change in log10 CFU/mL; 0; not reported in Xiao 2018 (unitless)") # Xiao 2018 Figure 4 reports R^2 only
  })

  model({
    ec50 <- exp(lec50)
    hill <- exp(lhill)

    # Combined PK/PD index: AUC0-24 of the summed enrofloxacin and
    # ciprofloxacin serum concentrations over the MIC (h). Both drugs have
    # the same MIC against E. coli O78 (Table 1), so one mic serves both.
    aucmic <- (AUC_ENRO + AUC_CIPROFLOXACIN) / mic

    # Signed change in blood log10 CFU/mL over the treatment course
    # (negative = reduction): e0 at zero exposure, approaching emax at
    # saturating exposure.
    Cc <- e0 + (emax - e0) * aucmic^hill / (ec50^hill + aucmic^hill)
    Cc ~ add(addSd)
  })
}
