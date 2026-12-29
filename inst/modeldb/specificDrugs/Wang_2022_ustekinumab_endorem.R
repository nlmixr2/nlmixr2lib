Wang_2022_ustekinumab_endorem <- function() {
  description <- paste(
    "Landmark inhibitory-Emax exposure-response outcome model for week-24",
    "endoscopic remission (SES-CD <= 2) as a function of week-8 fecal",
    "calprotectin concentration in adults with moderate-to-severe Crohn's",
    "disease treated with ustekinumab (Wang 2022). No PK layer or ODE; fecal",
    "calprotectin enters as the SCORE_CALPRO covariate column."
  )
  reference <- paste(
    "Wang Z, Verstockt B, Sabino J, Vermeire S, Ferrante M, Declerck P,",
    "Dreesen E. Population pharmacokinetic-pharmacodynamic model-based",
    "exploration of alternative ustekinumab dosage regimens for patients with",
    "Crohn's disease. Br J Clin Pharmacol. 2022;88(1):323-335.",
    "doi:10.1111/bcp.14971.",
    "Fecal calprotectin trajectories can be simulated with",
    "modellib('Wang_2022_ustekinumab')."
  )
  vignette <- "Wang_2022_ustekinumab"
  units <- list(
    time = "n/a (static landmark outcome model; no time dimension)",
    dosing = "n/a (no dose events; fecal calprotectin enters as the SCORE_CALPRO covariate column)",
    concentration = "prob_endorem (probability of endoscopic remission at week 24, 0-1)"
  )

  covariateData <- list(
    SCORE_CALPRO = list(
      description = "Fecal calprotectin concentration (observed at week 8 for model estimation; steady-state trough fCal used for clinical-trial simulations)",
      units = "ug/g",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Fecal calprotectin in ug/g stool (numerically identical to mg/kg stool).",
        "Assay LLOQ = 30 ug/g, ULOQ = 1800 ug/g (Section 2.2). Enters Equation 5",
        "(p. 330) directly in the inhibitory Emax denominator without centering.",
        "In Wang 2022 Section 3.4, week-8 observed fCal predicted week-24",
        "endoscopic remission; in Section 3.5 simulations, steady-state fCal",
        "simulated from modellib('Wang_2022_ustekinumab') was used."
      ),
      source_name = "fCal"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 80L,
    n_studies = 1L,
    age_median = "37.5 years (IQR 28.3-49.1; 83-patient PK cohort)",
    weight_median = "64.5 kg (IQR 55.9-80.7; 83-patient PK cohort)",
    sex_female_pct = 67.5,
    disease_state = "Moderate-to-severe Crohn's disease (94.0% anti-TNF experienced, 67.5% vedolizumab experienced; baseline median SES-CD 12 [IQR 8-18]); 6 patients (7.2% of 83) achieved week-24 endoscopic remission (SES-CD <= 2)",
    dose_range = "Weight-tiered IV induction (~6 mg/kg) at week 0 followed by 90 mg SC q8w maintenance",
    regions = "Belgium (University Hospitals Leuven)",
    notes = paste(
      "From the 83-patient PK cohort, 3 patients were excluded from the PD and",
      "outcome analyses (2 lacking week-24 endoscopy, 1 reinduction at week 20;",
      "Table 1 footnote a). Parameters from Wang 2022 Table 2 ('Population",
      "outcome model for endoscopic remission', p. 329) and Equation 5 (p. 330)."
    )
  )

  ini({
    # Table 2 'Population outcome model for endoscopic remission', Final model (p. 329)
    le0 <- log(0.199); label("Maximum probability of endoscopic remission at week 24 at zero fecal calprotectin (fraction)")  # Table 2 'P01max (%)' = 19.9% (RSE 52.3%, bootstrap 95% CI 5.5-61.2%)
    imax <- fixed(1); label("Maximum fractional inhibitory effect of fecal calprotectin on endoscopic remission probability (fraction)")  # Table 2 'Imax (%)' = 100 FIX (= 1 as a fraction)
    lec50 <- log(214); label("Fecal calprotectin concentration achieving half-maximal inhibition of endoscopic remission probability (ug/g)")  # Table 2 'IC50 (ug/g)' = 214 (RSE 79.4%, bootstrap 95% CI 30-852)

    # The source maximizes a Bernoulli likelihood on binary endoscopic remission;
    # this placeholder residual lets nlmixr2 accept the model for simulation.
    addSd_prob_endorem <- fixed(0.001); label("Placeholder additive residual SD on prob_endorem; not from source (fraction)")  # not from source; see vignette Assumptions and deviations
  })

  model({
    # Equation 5 (p. 330): P_endoscopic_remission = P01max - P01max * Imax * (fCal / (IC50 + fCal))
    e0 <- exp(le0)
    ec50 <- exp(lec50)
    prob_endorem <- e0 - e0 * imax * (SCORE_CALPRO / (ec50 + SCORE_CALPRO))
    prob_endorem ~ add(addSd_prob_endorem)
  })
}
