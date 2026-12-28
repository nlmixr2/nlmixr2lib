Xiao_2016_tiamulin_chicken <- function() {
  description <- "Preclinical (chicken, Sanhuang, cyclophosphamide-neutropenic, Mycoplasma gallisepticum-infected). Sigmoid Emax PK/PD-index model for the in vivo anti-mycoplasma effect of tiamulin against Mycoplasma gallisepticum strain S6 in a neutropenic-chicken intratracheal infection model, driven by the AUC24h/MIC index. E is the SIGNED change in respiratory-tissue mycoplasma load (log10 ccu equivalents/mL, from real-time PCR against a culture standard curve) between the start of treatment and 24 h after the third of three once-daily intramuscular doses (negative = reduction). Parameters from Xiao 2016 Table 2: E0 = 0.14 log10 ccu equivalents/mL (untreated control), Emax = 2.38 log10 ccu equivalents/mL (the maximal kill, a positive amplitude), EC50 = 211.19 h, Hill N = 3.68; MIC = 0.03 ug/mL. The printed equation reads E = E0 + Emax * Ce^N / (EC50^N + Ce^N), but with the printed positive Emax that form cannot produce the fitted curve of Figure 5, which falls from about +0.14 to about -2.24. The as-fitted form is E = E0 - Emax * Ce^N / (EC50^N + Ce^N): it returns E = 0.00, -1.00 and -2.00 at the paper's own Table 2 targets of AUC24h/MIC = 98.98, 206.56 and 382.58 h, whereas the printed form returns +0.28, +1.28 and +2.28. There is NO PK component: exposure enters as the externally supplied covariate AUC_TIAMULIN divided by the parameter mic, because Xiao 2016 analysed serum concentrations non-compartmentally in WinNonlin (Table 1) and obtained the AUC24h of every efficacy dose from the linear dose-AUC regression of Figure 3 (AUC24h = 0.2289 * dose - 0.2378, dose in mg/kg). The model predicts the change in load directly, the quantity the paper fitted. Xiao 2016 reports neither between-subject variability nor a residual error magnitude, so no eta parameters are present and addSd is FIXED at 0 for deterministic typical-value simulation."
  reference <- paste(
    "Xiao X, Sun J, Yang T, Fang X, Cheng J, Xiong YQ, Liu YH. (2016).",
    "Pharmacokinetic/pharmacodynamic profiles of tiamulin in an experimental",
    "intratracheal infection model of Mycoplasma gallisepticum.",
    "Frontiers in Veterinary Science 3:75.",
    "doi:10.3389/fvets.2016.00075. PMCID: PMC5012102.",
    "Model equation: Materials and Methods, 'Pharmacokinetics and",
    "Pharmacodynamics Analysis'. Parameter estimates and index targets:",
    "Table 2. Non-compartmental serum PK: Table 1. Dose-AUC regression:",
    "Figure 3. MIC: Results, 'Susceptibility Testing'.",
    sep = " "
  )
  vignette <- "Xiao_2016_tiamulin_chicken"
  units <- list(
    time = "h",
    dosing = "ug*h/mL (tiamulin serum AUC24h, supplied as a covariate)",
    concentration = "log10 ccu equivalents/mL (observation; the signed change in mycoplasma load over the 3-day treatment course)"
  )

  depends <- c("AUC_TIAMULIN")

  covariateData <- list(
    AUC_TIAMULIN = list(
      description = "Tiamulin area under the serum concentration-time curve over 24 h after one intramuscular dose, used as the numerator of the AUC24h/MIC PK/PD index driving the in vivo effect",
      units = "ug*h/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "Xiao 2016 measured AUC24h non-compartmentally after single intramuscular doses of 5, 40 and 80 mg/kg (Table 1: 1.07, 8.61 and 18.21 ug*h/mL) and obtained the value for each of the ten efficacy doses (0-80 mg/kg once daily for 3 days) from the linear regression of Figure 3, AUC24h = 0.2289 * dose - 0.2378 (R^2 = 0.999). The x positions of the Figure 5 data columns equal that regression divided by the 0.03 ug/mL MIC. Time-invariant: one single-dose daily exposure per dose group. Set to 0 for the untreated control so the sigmoid term vanishes and the predicted change equals e0. Because the paper published no structural PK model, this covariate is the model's only route for drug exposure.",
      source_name = "AUC24h (Xiao 2016 Table 1, Figure 3, and the AUC24h/MIC index of Table 2 and Figure 5)"
    )
  )

  population <- list(
    species = "chicken (Sanhuang, cyclophosphamide-induced neutropenia)",
    n_subjects = 50L,
    n_studies = 1L,
    age_range = "1 day old at arrival; 8 days old at the start of treatment",
    weight_range = "35-45 g at one day of age",
    organism = "Mycoplasma gallisepticum standard virulent strain S6 (Chinese Veterinary Microorganism Culture Collection Center, Beijing); tiamulin MIC = 0.03 ug/mL by broth microdilution",
    system = "Neutropenic-chicken intratracheal infection model: cyclophosphamide 60 mg/kg intramuscularly for 3 days (leukocytes < 1000/mm^3 for 8 days), then 0.2 mL of about 10^8 ccu M. gallisepticum intratracheally for 3 days; mean load at the start of treatment 2.2 x 10^6 ccu equivalents/mL. Load quantified by real-time PCR of trachea, air-sac and lung homogenate against an in vitro culture standard curve",
    disease_state = "Experimental M. gallisepticum respiratory infection (airsacculitis in 95% of inoculated birds) in neutropenic chickens",
    dose_range = "Efficacy: 0 (0.85% saline), 5, 10, 20, 30, 40, 50, 60, 70 or 80 mg/kg tiamulin intramuscularly once daily for 3 days (5 chickens per dose; 4-7 evaluable per dose in Figure 4). PK: single intramuscular doses of 5, 40 and 80 mg/kg",
    design = "Serum PK by destructive sampling (10 chickens per time point per dose) analysed non-compartmentally; PD as a single cross-sectional load per bird 24 h after the third dose, expressed relative to the load at the start of treatment",
    sampling = "PK: serum at 5, 10 and 30 min and 1, 2, 4, 6, 8, 12 and 24 h after the single dose. PD: respiratory tissues collected 24 h after the last of three daily doses (72 h after the first)",
    regions = "China (South China Agricultural University, Guangzhou)",
    notes = "350 chickens were used in total; n_subjects counts the efficacy cohort the sigmoid was fitted to (10 dose groups x 5). Ethics approval 2014-08 (South China Agricultural University). The fit reports R^2 = 0.8979. Limb twitching for about 10 min was seen at 60-80 mg/kg. The paper recommends 45 mg/kg once daily for 3 days."
  )

  ini({
    # =================================================================
    # Xiao 2016 Table 2 (sigmoid Emax fit against AUC24h/MIC)
    # =================================================================
    # Xiao 2016 Materials and Methods ("Pharmacokinetics and
    # Pharmacodynamics Analysis") prints
    #
    #   E = E0 + Emax * Ce^N / (EC50^N + Ce^N)
    #
    # with E0 "the change in log10 ccu equivalents/mL in the control
    # sample" and Emax "the difference in log10 ccu equivalents/mL of the
    # greatest amount of kill". E is plotted in Figure 5 as a SIGNED
    # change (negative = reduction): the fitted curve starts at about
    # +0.14 and levels off at about -2.24 = 0.14 - 2.38. With the
    # printed positive Emax, only E = E0 - Emax * (...) produces that
    # curve, and it returns exactly 0, -1 and -2 log10 at the Table 2
    # targets of 98.98, 206.56 and 382.58 h (the printed '+' form gives
    # +0.28, +1.28, +2.28). The minus form is encoded; see the vignette.
    e0 <- 0.14
    label("Change in mycoplasma load in the untreated control over the treatment course E0; ccu equivalents by real-time PCR (log10 ccu/mL)") # Xiao 2016 Table 2, E0 = 0.14 (SD 0.13)
    lemax <- log(2.38)
    label("Log maximal reduction in mycoplasma load Emax; positive amplitude (log10 ccu/mL)") # Xiao 2016 Table 2, Emax = 2.38 (SD 0.24)
    lec50 <- log(211.19)
    label("Log AUC24h/MIC producing 50% of the maximal effect EC50 (h)") # Xiao 2016 Table 2, EC50 = 211.19 h (SD 20.3)
    lhill <- log(3.68)
    label("Log Hill coefficient N defining the steepness of the index-effect curve (unitless)") # Xiao 2016 Table 2, Slope (N) = 3.68 (SD 1.2)

    # =================================================================
    # Minimum inhibitory concentration
    # =================================================================
    # FIXED: a measured property of the challenge strain, not an
    # estimated parameter. Change it to apply the model to an isolate of
    # different susceptibility. The Figure 5 x positions equal the
    # Figure 3 regression AUC divided by 0.03.
    mic <- fixed(0.03)
    label("Tiamulin MIC against M. gallisepticum S6; broth microdilution (ug/mL)") # Xiao 2016 Results, Susceptibility Testing: MIC = 0.03 ug/mL

    # =================================================================
    # Residual error
    # =================================================================
    # Xiao 2016 reports only R^2 = 0.8979 for the sigmoid fit and no
    # residual standard deviation, so the residual SD is held at zero
    # for deterministic typical-value simulation.
    addSd <- fixed(0)
    label("Additive residual SD on the change in load; not reported in Xiao 2016 (log10 ccu/mL)") # Xiao 2016 reports R^2 only, no residual SD
  })

  model({
    emax <- exp(lemax)
    ec50 <- exp(lec50)
    hill <- exp(lhill)

    # PK/PD index: tiamulin serum AUC24h divided by the MIC of the
    # challenge strain (Xiao 2016 Materials and Methods). Units: h.
    aucmic <- AUC_TIAMULIN / mic

    # Sigmoid Emax in the as-fitted sign (see ini()). Cc is the SIGNED
    # change in mycoplasma load over the 3-day course in log10 ccu
    # equivalents/mL; it equals e0 at zero exposure and approaches
    # e0 - emax at saturating exposure.
    Cc <- e0 - emax * aucmic^hill / (ec50^hill + aucmic^hill)
    Cc ~ add(addSd)
  })
}
