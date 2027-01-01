Wang_2020_lanadelumab_attackfree <- function() {
  description <- "Sigmoid Emax exposure-response model for the number of attack-free days after the first open-label lanadelumab 300 mg dose in patients with hereditary angioedema who rolled over from HELP into the HELP open-label extension (Wang 2020), driven by the lanadelumab AUC accrued from that dose until the first attack. Typical-value model: the paper reports no between-subject or residual variability."
  reference <- paste(
    "Wang Y, Marier JF, Kassir N, Chang C, Martin P.",
    "Pharmacokinetics, pharmacodynamics, and exposure-response of lanadelumab",
    "for hereditary angioedema.",
    "Clin Transl Sci. 2020;13(6):1208-1216. doi:10.1111/cts.12806.",
    "Equation 2 and Supplementary Table S22.",
    sep = " "
  )
  vignette <- "Wang_2020_lanadelumab"
  units <- list(
    time = "day",
    dosing = "n/a (lanadelumab acts through the AUC_LANADELUMAB_EVT covariate)",
    concentration = "ug*day/mL (AUC_LANADELUMAB_EVT)",
    hae_attackfree_days = "days from the first open-label dose to the first HAE attack"
  )

  covariateData <- list(
    AUC_LANADELUMAB_EVT = list(
      description = "Lanadelumab plasma AUC from the first open-label dose until the first HAE attack (AUC0-HAE)",
      units = "ug*day/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Sigmoid Emax driver (Equation 2; Supplementary Table S22 'EAUC50' = 562.1 ug*day/mL).",
        "In the source it was derived from the individual PopPK predictions of",
        "modellib('Wang_2020_lanadelumab') and includes the carry-over from the HELP dosing,",
        "since rollover patients received their first open-label dose on HELP day 182. The",
        "window ends at the outcome itself, so the covariate is not known before the attack;",
        "the model describes the association and cannot be used to simulate the attack time",
        "forward. Observed values reached 1874 ug*day/mL (Figure 5 caption)."
      ),
      source_name = "AUC0-HAE"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 109L,
    n_studies = 1L,
    age_range = "12-73 years",
    age_median = "43 years",
    weight_range = "36.7-150 kg",
    weight_median = "75.5 kg",
    sex_female_pct = 68.8,
    race_ethnicity = "White 90.8%, Black or African American 7.3% (Supplementary Table S3)",
    disease_state = "Type I or II hereditary angioedema; rollover patients from HELP",
    dose_range = "One lanadelumab 300 mg SC dose, then no further dose until the first attack",
    regions = "Multinational (HELP OLE; not itemised)",
    notes = paste(
      "HELP OLE (DX-2930-04; NCT02741596) rollover patients: 109 enrolled (76 from the HELP",
      "lanadelumab arms and 33 from placebo; Supplementary Tables S2-S4). The paper does not",
      "state how many rollover patients contributed to the Table S22 fit. The number of",
      "attack-free days was modelled as continuous data."
    )
  )

  paper_specific_compartments <- c("hae_attackfree_days")

  ini({
    e0 <- 14.0
    label("Attack-free days at zero lanadelumab AUC, E0 (day)") # Table S22 'E0 (Number of Days)' = 14.0
    emax <- 104.2
    label("Maximum increase in attack-free days, Emax (day)") # Table S22 'Emax (Number of Days)' = 104.2
    lec50 <- log(562.1)
    label("AUC0-HAE giving half of Emax, EAUC50 (ug*day/mL)") # Table S22 'EAUC50 (ug*day/mL)' = 562.1
    hill <- 2.95
    label("Hill coefficient of the AUC0-HAE sigmoid (unitless)") # Table S22 'Hill' = 2.95

    # No residual variability is reported for this model.
    addSd <- fixed(0)
    label("Additive residual error on attack-free days, not reported (day)") # Not reported; fixed to 0
  })

  model({
    ec50 <- exp(lec50)

    # Equation 2
    hae_attackfree_days <- e0 +
      emax *
        AUC_LANADELUMAB_EVT^hill /
        (ec50^hill + AUC_LANADELUMAB_EVT^hill)
    hae_attackfree_days ~ add(addSd)
  })
}
