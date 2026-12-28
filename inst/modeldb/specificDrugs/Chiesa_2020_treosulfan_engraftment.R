Chiesa_2020_treosulfan_engraftment <- function() {
  description <- paste(
    "Univariable Cox proportional-hazards exposure-response model for the",
    "time to low myeloid donor engraftment (CD15+ donor chimerism of 20% or",
    "less) after allogeneic haematopoietic stem cell transplant in children",
    "conditioned with treosulfan-fludarabine (Chiesa 2020), with cumulative",
    "treosulfan AUC(0-inf) over the three conditioning doses as the only",
    "covariate (hazard ratio 0.61 per 1 g*h/L, i.e. per 1,000 mg*h/L; a",
    "trend, P = 0.072). No other covariate reached P < 0.05, so no",
    "multivariable engraftment model was fitted.",
    "Because the fit is a semiparametric Cox regression, the baseline hazard",
    "is unspecified by construction and is not reported; the model returns",
    "the RELATIVE hazard hr against a patient with zero cumulative AUC, not",
    "an absolute survivor function.",
    "The cumulative AUC is an input covariate computed as the sum of the",
    "three doses divided by individual clearance from",
    "modellib('Chiesa_2020_treosulfan'). Algebraic and deterministic: no ODE",
    "state, no IIV, no residual error."
  )
  reference <- "Chiesa R, Standing JF, Winter R, Nademi Z, Chu J, Pinner D, Kloprogge F, McLellen S, Amrolia PJ, Rao K, Lucchini G, Silva J, Ciocarlie O, Lazareva A, Gennery AR, Doncheva B, Cant AJ, Hambleton S, Flood T, Rogerson E, Devine K, Prunty H, Heales S, Veys P, Slatter M. Proposed Therapeutic Range of Treosulfan in Reduced Toxicity Pediatric Allogeneic Hematopoietic Stem Cell Transplant Conditioning: Results From a Prospective Trial. Clin Pharmacol Ther. 2020;108(2):264-273. doi:10.1002/cpt.1715. Hazard ratio from Table 3 (univariable, engraftment column) and the Results section 'PD modeling and dosing simulations'."
  vignette <- "Chiesa_2020_treosulfan"
  units <- list(
    time = "day",
    dosing = "n/a (exposure-response model; treosulfan exposure enters as the AUC_TREOSULFAN_COURSE covariate, not as a dose record)",
    concentration = "hr (hazard of low engraftment relative to the reference patient, unitless); not a drug concentration"
  )

  covariateData <- list(
    AUC_TREOSULFAN_COURSE = list(
      description = "Cumulative treosulfan plasma AUC(0-inf) over the whole three-dose conditioning course",
      units = "mg*h/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Chiesa 2020 Methods: the sum of all three doses divided by the individual clearance estimate. Generate it with modellib('Chiesa_2020_treosulfan'). Supplied in mg*h/L; Table 3 states the Cox coefficient per g*h/L, so model() divides by 1000.",
      source_name = "cumulative AUC(0-inf)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 87L,
    n_studies = 1L,
    age_range = "2-200 months (median 19)",
    weight_range = "4.3-55.5 kg (median 10)",
    disease_state = "Children receiving treosulfan-fludarabine conditioning before allogeneic haematopoietic stem cell transplantation, 91% for primary immune deficiency. At last follow-up myeloid (CD15+) donor engraftment was 95% or more in 52, 21-94% in 21 and 20% or less in 12 children (3 of them 5% or less); 1 of 85 transplanted patients had primary engraftment failure.",
    dose_range = "Treosulfan 10, 12 or 14 g/m^2 per dose by age band, 2 h IV infusion once daily for 3 days (30, 36 or 42 g/m^2 total).",
    regions = "United Kingdom (multicentre)",
    notes = "Cox proportional-hazards regression in R, time to graft failure defined as myeloid chimerism of 20% or less. Engraftment was monitored by short tandem repeat analysis of peripheral blood (Supplementary Methods 1.1)."
  )

  ini({
    # Table 3 univariable Cox model, engraftment column:
    #   h(t) = h0(t) * exp(cov_auc_haz * AUC / 1000)
    # The coefficient is the natural log of the printed hazard ratio; it is
    # negative, so higher treosulfan exposure lowers the hazard of poor
    # engraftment. No baseline hazard is encoded (semiparametric Cox).
    cov_auc_haz <- log(0.61); label("Log hazard ratio for low myeloid engraftment per 1 g*h/L (1,000 mg*h/L) increase in cumulative treosulfan AUC(0-inf) (1/(g*h/L))") # Table 3 univariable engraftment: HR 0.61 (95% CI 0.36, 1.04), P = 0.072
  })

  model({
    lhr <- cov_auc_haz * AUC_TREOSULFAN_COURSE / 1000
    hr <- exp(lhr)
  })
}
