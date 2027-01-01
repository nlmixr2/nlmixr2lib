Groen_1995_carboplatin <- function() {
  description <- paste0(
    "Static landmark exposure-response model for carboplatin-induced ",
    "thrombocytopenia during 6 weeks of ambulatory continuous carboplatin ",
    "infusion with concomitant thoracic radiotherapy in locally inoperable ",
    "stage III non-small-cell lung cancer (Groen 1995, the n = 12 patients of ",
    "the last three dose levels whose platinum was measured). The nadir ",
    "platelet count expressed as a signed percent change from baseline is a ",
    "modified-Hill (sigmoid Emax) function of the 6-week cumulative AUC of ",
    "ULTRAFILTERABLE (free) platinum: the paper's E = 100 / (1 + (AUC/AUC50)^-H) ",
    "for the percentage REDUCTION in platelets, carried here as the signed ",
    "nadir_platelet_pct_change = -100 * AUC^H / (AUC50^H + AUC^H) so a fall is ",
    "negative per the register sign convention. Emax is fixed at a 100% ",
    "decrease (the paper's definition), AUC50 = 4.22 mg*min/mL (s.e. 0.39) and ",
    "the Hill constant H = 2.95 (s.e. 0.91); the fit had r = 0.77. There is NO ",
    "PK layer and no ODE: Groen 1995 computed the ultrafilterable-platinum AUC ",
    "by the trapezoidal rule and published no compartmental model, so exposure ",
    "enters as the externally supplied covariate AUC_UPT. The fit is a ",
    "deterministic least-squares regression with no reported IIV or residual ",
    "error, so the model is for typical-value simulation (addSd fixed at 0)."
  )
  reference <- paste(
    "Groen HJM, van der Leest AHD, de Vries EGE, Uges DRA, Szabo BG, Mulder NH.",
    "Continuous carboplatin infusion during 6 weeks' radiotherapy in locally",
    "inoperable non-small-cell lung cancer: a phase I and pharmacokinetic study.",
    "Br J Cancer. 1995;72(4):992-997. doi:10.1038/bjc.1995.448. PMID 7547255;",
    "PMCID PMC2034056.",
    "Model equation and parameter estimates: Results, pages 993-994; Figure 2.",
    "Modified Hill form after Egorin MJ et al., Semin Oncol. 1994;21(5 suppl 12):7-19.",
    sep = " "
  )
  vignette <- "Groen_1995_carboplatin"

  units <- list(
    time = "n/a (static landmark exposure-response model; no time dimension)",
    dosing = "n/a (no dose events; exposure enters as the AUC_UPT covariate column)",
    concentration = paste0(
      "AUC_UPT in mg*min/mL (= g*min/L); nadir_platelet_pct_change is a signed ",
      "percent change from baseline (%), negative for a fall"
    )
  )

  depends <- c("AUC_UPT")

  covariateData <- list(
    AUC_UPT = list(
      description = paste0(
        "Cumulative area under the plasma concentration-time curve of ",
        "ultrafilterable (free) platinum over the 6-week carboplatin infusion."
      ),
      units = "mg*min/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Groen 1995 measured total (TPt) and ultrafilterable (UPt) plasma ",
        "platinum by Zeeman-corrected atomic absorption spectrophotometry in ",
        "the last three dose levels and computed the AUC by the trapezoidal ",
        "rule over the 6-week infusion. The exposure-response model (Figure 2, ",
        "n = 12, r = 0.77) uses the AUC of UPt. The paper prints the unit ",
        "'g min-1 l-1' in the text and on the Figure 2 x-axis; dimensionally ",
        "this is g*min/L = mg*min/mL, the standard carboplatin (Calvert) AUC ",
        "unit. Mean (s.d.) 6-week UPt AUC at 15 / 20 / 25 mg/m2/day was ",
        "4.6 (1.2) / 5.6 (0.9) / 6.9 (1.5) mg*min/mL (Results, page 994). ",
        "UPt is not pure carboplatin: the Discussion notes a growing portion ",
        "is platinum bound to small protein catabolites that still pass the ",
        "~30 kDa ultrafiltration membrane. Set to 0 for a drug-free record so ",
        "the sigmoid vanishes and nadir_platelet_pct_change is 0."
      ),
      source_name = "AUC for UPt (Groen 1995 Results; Figure 2 x-axis)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 12L,
    n_studies = 1L,
    n_observations = paste0(
      "12 patients (the last three dose levels, where total and ",
      "ultrafilterable platinum were measured) contributed the ",
      "exposure-response pairs; the full phase I cohort was 21"
    ),
    age_range = "35-71 years (whole cohort; median 60)",
    weight_range = "55-105 kg (whole cohort; median 80)",
    sex_female_pct = 10,
    race_ethnicity = "Not reported; single-centre Dutch cohort (University Hospital Groningen)",
    disease_state = paste0(
      "Previously untreated, locally inoperable (unresectable) stage III ",
      "non-small-cell lung cancer. Whole cohort (n = 21, Table I): squamous 15, ",
      "adenocarcinoma 3, large cell 3; tumour stage T3 6, T4 9, N2 14, N3 2; ",
      "ECOG performance score 0 in 3, 1 in 16, 2 in 2. Response: 1 complete, ",
      "10 partial, 6 stable, 4 progressive."
    ),
    dose_range = paste0(
      "Continuous ambulatory carboplatin infusion 15, 20 or 25 mg/m2/day over ",
      "6 weeks (the measured dose levels) during concomitant 60 Gy thoracic ",
      "radiotherapy (2 Gy/day, 5 days/week); dose-limiting thrombocytopenia at ",
      "25 mg/m2/day"
    ),
    regions = "Netherlands (University Hospital Groningen)",
    notes = paste0(
      "Phase I dose-escalation study. The modified Hill exposure-response ",
      "model relates the percentage reduction in platelets to the AUC of ",
      "ultrafilterable platinum (Figure 2). The first three patients received ",
      "radiotherapy only; carboplatin was added from the fourth patient. ",
      "The maximum tolerated dose was 25 mg/m2/day and the recommended phase ",
      "II/III dose 20 mg/m2/day."
    )
  )

  ini({
    # ==================================================================
    # Groen 1995 Results (pages 993-994), modified Hill equation after
    # Egorin 1994:
    #   E = (Emax)(AUC)^H / ((AUC50)^H + (AUC)^H) = 100 / (1 + (AUC/AUC50)^-H)
    # where E is the percentage DECREASE in platelets, Emax the maximum
    # elicitable effect of a 100% decrease, AUC50 the AUC giving 50% of
    # Emax and H the Hill constant. Printed fit (page 994):
    #   E = 100 / (1 + (AUC/4.22)^-2.95)   (r = 0.77)
    #   AUC50 (s.e.) = 4.22 (0.39);  Hill constant (s.e.) = 2.95 (0.91).
    #
    # The registered output nadir_platelet_pct_change is a SIGNED change
    # (negative for a fall), so the packaged curve is -E; Emax therefore
    # enters as -100 (a 100% fall). All three values were read from the
    # scanned page images (the on-disk OCR text is unreliable for digits).
    #
    # The paper fitted a deterministic least-squares regression and
    # reports standard errors but no between-subject random effect, so
    # neither AUC50 nor H carries an eta. Emax is FIXED by the paper's
    # definition (a 100% maximum decrease), so it is wrapped in fixed();
    # AUC50 and H were estimated on their natural scale and stay bare.
    # ==================================================================
    emax <- fixed(-100)
    label("Maximum nadir platelet percent change (signed); Groen defined Emax as a 100% decrease, so -100 (%)") # Groen 1995 page 993-994: 'Emax represents the maximum elicitable effect of 100% decrease in platelets'
    auc50 <- 4.22
    label("Ultrafilterable-platinum AUC giving half the maximum platelet effect AUC50 (mg*min/mL)") # Groen 1995 page 994: 'AUC50 (s.e.) = 4.22 (0.39)'
    hill <- 2.95
    label("Hill constant H, sigmoidicity of the AUC-platelet-reduction curve (unitless)") # Groen 1995 page 994: 'Hill constant (s.e.) = 2.95 (0.91)'

    # ==================================================================
    # Residual error. Groen 1995 reports r = 0.77 for the regression but
    # no residual SD and no IIV, so the additive residual is held at 0
    # for typical-value simulation (mirrors Dorey_2017_florfenicol_*).
    # ==================================================================
    addSd_nadir_platelet_pct_change <- fixed(0)
    label("Additive residual SD on the nadir platelet percent change; 0; no residual reported in Groen 1995 (%)") # Groen 1995: deterministic least-squares fit, no residual error reported
  })

  model({
    # Exposure driver: the 6-week cumulative AUC of ultrafilterable
    # platinum, supplied as the AUC_UPT covariate column (mg*min/mL).
    auc <- AUC_UPT

    # Modified Hill (sigmoid Emax) exposure-response, Groen 1995 Figure 2.
    # Written with emax = -100 so the output is the SIGNED nadir platelet
    # percent change: 0 at zero exposure and approaching -100 (a complete
    # fall) at saturating exposure. Equivalent to the paper's printed
    # E = 100 / (1 + (AUC/AUC50)^-H) for the percentage reduction, negated.
    nadir_platelet_pct_change <- emax * auc^hill / (auc50^hill + auc^hill)
    nadir_platelet_pct_change ~ add(addSd_nadir_platelet_pct_change)
  })
}
