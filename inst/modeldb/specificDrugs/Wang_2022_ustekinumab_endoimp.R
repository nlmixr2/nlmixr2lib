Wang_2022_ustekinumab_endoimp <- function() {
  description <- paste(
    "Landmark inhibitory-Emax exposure-response outcome model for week-24",
    "endoscopic response (>50% decrease in SES-CD from baseline) as a function",
    "of week-8 fecal calprotectin concentration in adults with moderate-to-severe",
    "Crohn's disease treated with ustekinumab (Wang 2022). No PK layer or ODE;",
    "fecal calprotectin enters as the SCORE_CALPRO covariate column."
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
    concentration = "prob_endoimp (probability of endoscopic response at week 24, 0-1)"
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
        "endoscopic response; in Section 3.5 simulations, steady-state fCal",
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
    disease_state = "Moderate-to-severe Crohn's disease (94.0% anti-TNF experienced, 67.5% vedolizumab experienced; baseline median SES-CD 12 [IQR 8-18]); 17 patients (20.5% of 83) achieved week-24 endoscopic response (>50% decrease in SES-CD)",
    dose_range = "Weight-tiered IV induction (~6 mg/kg) at week 0 followed by 90 mg SC q8w maintenance",
    regions = "Belgium (University Hospitals Leuven)",
    notes = paste(
      "From the 83-patient PK cohort, 3 patients were excluded from the PD and",
      "outcome analyses (2 lacking week-24 endoscopy, 1 reinduction at week 20;",
      "Table 1 footnote a). Parameters from Wang 2022 Table 2 ('Population",
      "outcome model for endoscopic response', p. 329) and Equation 5 (p. 330)."
    )
  )

  ini({
    # Table 2 'Population outcome model for endoscopic response', Final model (p. 329)
    le0 <- log(0.358); label("Maximum probability of endoscopic response at week 24 at zero fecal calprotectin (fraction)")  # Table 2 'P01max (%)' = 35.8% (RSE 30.2%, bootstrap 95% CI 19.3-72.8%)
    imax <- fixed(1); label("Maximum fractional inhibitory effect of fecal calprotectin on endoscopic response probability (fraction)")  # Table 2 'Imax (%)' = 100 FIX (= 1 as a fraction)
    lec50 <- log(694); label("Fecal calprotectin concentration achieving half-maximal inhibition of endoscopic response probability (ug/g)")  # Table 2 'IC50 (ug/g)' = 694 (RSE 76.5%, bootstrap 95% CI 120-4072)

    # The source maximizes a Bernoulli likelihood on binary endoscopic response;
    # this placeholder residual lets nlmixr2 accept the model for simulation.
    addSd_prob_endoimp <- fixed(0.001); label("Placeholder additive residual SD on prob_endoimp; not from source (fraction)")  # not from source; see vignette Assumptions and deviations
  })

  model({
    # Equation 5 (p. 330): P_endoscopic_response = P01max - P01max * Imax * (fCal / (IC50 + fCal))
    e0 <- exp(le0)
    ec50 <- exp(lec50)
    prob_endoimp <- e0 - e0 * imax * (SCORE_CALPRO / (ec50 + SCORE_CALPRO))
    prob_endoimp ~ add(addSd_prob_endoimp)
  })
}
