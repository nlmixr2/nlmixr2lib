FernandezTeruel_2022_lurbinectedin_neutropenia_grade4 <- function() {
  description <- paste(
    "Emax logistic exposure-safety model for grade 4 neutropenia (NCI-CTCAE",
    "v4, from routine blood counts) in adults with cancer receiving",
    "single-agent lurbinectedin every 3 weeks at 0.02-6.9 mg/m^2",
    "(Fernandez-Teruel 2022, pooled phase I-III, n = 692). logit(P) = -10 +",
    "11.4 * AUCu / (561 + AUCu), with AUCu the cycle-1 unbound lurbinectedin",
    "AUC in ng*h/L; this is the paper's final (preferred) neutropenia model.",
    "Table 1 prints Emax 9.28 / EC50 65.4 against AUCu and 11.4 / 561",
    "against AUCtot; Figures 3a and 4 and the 20% threshold at AUCu 1714",
    "ng*h/L are reproduced only by 11.4 / 561 on AUCu, so the two Table 1",
    "rows are read as swapped (see the vignette). There is no PK layer:",
    "AUCu is supplied as data. The AUCtot model is",
    "FernandezTeruel_2022_lurbinectedin_neutropenia_grade4_auctot."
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
    dosing = "n/a (no dose events; exposure enters as the AUC_LURBINECTEDIN_UNBOUND covariate column)",
    concentration = "prob_neutropenia_grade4 (probability of grade 4 neutropenia, 0-1)"
  )

  covariateData <- list(
    AUC_LURBINECTEDIN_UNBOUND = list(
      description = "Cycle-1 unbound lurbinectedin plasma AUC from time zero to infinity",
      units = "ng*h/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Derived from the PopPK empirical Bayes clearance and Eq. 1; reproduce",
        "with modellib('FernandezTeruel_2022_lurbinectedin') as 1000 * fu *",
        "1000 * Dose / CL. Figure 3a 95% prediction interval across 0.02-6.9",
        "mg/m^2 approximately 700-3400 ng*h/L."
      ),
      source_name = "AUCu"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 692L,
    n_studies = 10L,
    disease_state = "Advanced solid tumours and haematological malignancies, single-agent lurbinectedin",
    dose_range = "0.02-6.9 mg/m^2 or flat doses up to 7 mg, every 3 weeks",
    regions = "Europe and North America (PharmaMar-sponsored phase I-III trials)",
    notes = paste(
      "Exposure-safety pool of single-agent phase I-III studies (Abstract",
      "n = 692; Methods n = 644 for the q3wk solid-tumour subset). Cycle-1",
      "exposure; grade 4 neutropenia by NCI-CTCAE v4 from routine blood",
      "counts."
    )
  )

  ini({
    logite0 <- fixed(-10)
    label("Logit of the grade 4 neutropenia probability at zero exposure (unitless)") # Results: 'the base parameter was fixed to a low value (-10)'; Eq. 8
    emax <- 11.4
    label("Maximal logit increase with unbound exposure (unitless)") # Table 1 row printed under 'model based on AUCtot': Emax = 11.4 (RSE 4.18%); attributed to AUCu per Figures 3a and 4
    lec50 <- log(561)
    label("Unbound AUC producing half the maximal logit increase (ng*h/L)") # Table 1 row printed under 'model based on AUCtot': EC50 = 561 (RSE 17.6%); attributed to AUCu per Figures 3a and 4

    addSd_prob_neutropenia_grade4 <- fixed(0.001)
    label("Placeholder additive residual SD on the grade 4 neutropenia probability; the source likelihood is Bernoulli with no residual (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    ec50 <- exp(lec50)
    # Eq. 8
    logit_neutropenia_grade4 <- logite0 + emax * AUC_LURBINECTEDIN_UNBOUND /
      (ec50 + AUC_LURBINECTEDIN_UNBOUND)
    prob_neutropenia_grade4 <- expit(logit_neutropenia_grade4)
    prob_neutropenia_grade4 ~ add(addSd_prob_neutropenia_grade4)
  })
}
