FernandezTeruel_2022_lurbinectedin_neutropenia_grade4_auctot <- function() {
  description <- paste(
    "Emax logistic exposure-safety model for grade 4 neutropenia (NCI-CTCAE",
    "v4, from routine blood counts) against TOTAL lurbinectedin exposure in",
    "adults with cancer receiving single-agent lurbinectedin every 3 weeks",
    "at 0.02-6.9 mg/m^2 (Fernandez-Teruel 2022, pooled phase I-III, n =",
    "692). logit(P) = -10 + 9.28 * AUCtot / (65.4 + AUCtot), with AUCtot the",
    "cycle-1 total lurbinectedin AUC in ug*h/L. The paper's alternative to",
    "the preferred unbound-exposure model",
    "FernandezTeruel_2022_lurbinectedin_neutropenia_grade4 (higher objective",
    "function value). Table 1 prints these estimates under the AUCu heading;",
    "they are attributed to AUCtot here because the other row reproduces the",
    "AUCu figures (see the vignette). There is no PK layer: AUCtot is",
    "supplied as data, as 1000 * Dose / CL from",
    "FernandezTeruel_2022_lurbinectedin."
  )
  reference <- paste(
    "Fernandez-Teruel C, Fudio S, Lubomirov R. Integrated exposure-response",
    "analysis of efficacy and safety of lurbinectedin to support the dose",
    "regimen in small-cell lung cancer. Cancer Chemother Pharmacol.",
    "2022;89(5):585-594. doi:10.1007/s00280-021-04366-3. PMID 34739582.",
    "PMCID PMC9054899. Model form from Eq. 8; estimates from Table 1 (rows",
    "attributed per Figures 3a and 4)."
  )
  vignette <- "FernandezTeruel_2022_lurbinectedin"
  units <- list(
    time = "n/a (static landmark exposure-response model; no time dimension)",
    dosing = "n/a (no dose events; exposure enters as the AUC_LURBINECTEDIN covariate column)",
    concentration = "prob_neutropenia_grade4 (probability of grade 4 neutropenia, 0-1)"
  )

  covariateData <- list(
    AUC_LURBINECTEDIN = list(
      description = "Cycle-1 total (bound + unbound) lurbinectedin plasma AUC from time zero to infinity",
      units = "ug*h/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "AUCtot = Dose / CL from the PopPK empirical Bayes clearance;",
        "reproduce with modellib('FernandezTeruel_2022_lurbinectedin') as",
        "1000 * Dose (mg) / CL (L/h). Study B-005 (3.2 mg/m^2) median (range)",
        "493 (176-1083) ug*h/L."
      ),
      source_name = "AUCtot"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 692L,
    n_studies = 10L,
    disease_state = "Advanced solid tumours and haematological malignancies, single-agent lurbinectedin",
    dose_range = "0.02-6.9 mg/m^2 or flat doses up to 7 mg, every 3 weeks",
    regions = "Europe and North America (PharmaMar-sponsored phase I-III trials)",
    notes = "Same exposure-safety pool as FernandezTeruel_2022_lurbinectedin_neutropenia_grade4."
  )

  ini({
    logite0 <- fixed(-10)
    label("Logit of the grade 4 neutropenia probability at zero exposure (unitless logit)") # Results: base 'fixed to a low value (-10)' (stated for the AUCu model; the AUCtot model is described as equivalent)
    emax <- 9.28
    label("Maximal logit increase with total exposure (unitless logit)") # Table 1 row printed under 'model based on AUCu': Emax = 9.28 (RSE 3.23%); attributed to AUCtot, see vignette
    lec50 <- log(65.4)
    label("Total AUC producing half the maximal logit increase (ug*h/L)") # Table 1 row printed under 'model based on AUCu': EC50 = 65.4 (RSE 35.0%); attributed to AUCtot, see vignette

    addSd_prob_neutropenia_grade4 <- fixed(0.001)
    label("Placeholder additive residual SD on the grade 4 neutropenia probability; the source likelihood is Bernoulli (no source residual)") # not from source; see vignette Assumptions and deviations
  })

  model({
    ec50 <- exp(lec50)
    # Eq. 8 with AUC = AUCtot
    logit_neutropenia_grade4 <- logite0 + emax * AUC_LURBINECTEDIN /
      (ec50 + AUC_LURBINECTEDIN)
    prob_neutropenia_grade4 <- expit(logit_neutropenia_grade4)
    prob_neutropenia_grade4 ~ add(addSd_prob_neutropenia_grade4)
  })
}
