Chiesa_2020_treosulfan_mortality <- function() {
  description <- paste(
    "Multivariable Cox proportional-hazards exposure-response model for",
    "all-cause mortality after allogeneic haematopoietic stem cell transplant",
    "in children conditioned with treosulfan-fludarabine (Chiesa 2020).",
    "Covariates: cumulative treosulfan AUC(0-inf) over the three conditioning",
    "doses (hazard ratio 1.32 per 1 g*h/L, i.e. per 1,000 mg*h/L) and an",
    "HLA-mismatched (family or unrelated) donor (hazard ratio 3.35).",
    "Because the fit is a semiparametric Cox regression, the baseline hazard",
    "is unspecified by construction and is not reported; the model returns",
    "the RELATIVE hazard hr against a patient with zero cumulative AUC and an",
    "HLA-matched donor, not an absolute survivor function. Multiply hr by a",
    "user-supplied baseline hazard h0(t) to obtain a subject hazard.",
    "The cumulative AUC is an input covariate computed as the sum of the",
    "three doses divided by individual clearance from",
    "modellib('Chiesa_2020_treosulfan'). Algebraic and deterministic: no ODE",
    "state, no IIV, no residual error."
  )
  reference <- "Chiesa R, Standing JF, Winter R, Nademi Z, Chu J, Pinner D, Kloprogge F, McLellen S, Amrolia PJ, Rao K, Lucchini G, Silva J, Ciocarlie O, Lazareva A, Gennery AR, Doncheva B, Cant AJ, Hambleton S, Flood T, Rogerson E, Devine K, Prunty H, Heales S, Veys P, Slatter M. Proposed Therapeutic Range of Treosulfan in Reduced Toxicity Pediatric Allogeneic Hematopoietic Stem Cell Transplant Conditioning: Results From a Prospective Trial. Clin Pharmacol Ther. 2020;108(2):264-273. doi:10.1002/cpt.1715. Hazard ratios from Table 3 'Multivariable analysis'; the univariable hazard ratios are in the upper part of Table 3."
  vignette <- "Chiesa_2020_treosulfan"
  units <- list(
    time = "day",
    dosing = "n/a (exposure-response model; treosulfan exposure enters as the AUC_TREOSULFAN_COURSE covariate, not as a dose record)",
    concentration = "hr (hazard of death relative to the reference patient, unitless); not a drug concentration"
  )

  covariateData <- list(
    AUC_TREOSULFAN_COURSE = list(
      description = "Cumulative treosulfan plasma AUC(0-inf) over the whole three-dose conditioning course",
      units = "mg*h/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Chiesa 2020 Methods: the sum of all three doses divided by the individual clearance estimate. Generate it with modellib('Chiesa_2020_treosulfan'). Supplied in mg*h/L, the unit used throughout the paper; Table 3 states the Cox coefficient per g*h/L (the abstract: 'for each increase in treosulfan AUC(0-inf) of 1,000 mg hour/L'), so model() divides by 1000.",
      source_name = "cumulative AUC(0-inf)"
    ),
    HSCT_HLA_MISMATCH = list(
      description = "HLA-mismatched haematopoietic stem cell donor (1 = mismatched family or mismatched unrelated donor, 0 = HLA-matched donor)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (HLA-matched donor: matched sibling, matched family or matched unrelated)",
      notes = "Chiesa 2020 Table 3 row 'Donor - MMFD/MMUD'. Supplementary Methods 1.1: 'mismatch was defined as anything < 9 out of 10 HLA identical'. In the univariable analysis donor type was a three-level factor (reference matched unrelated donor; MFD/MSD; MMFD/MMUD); only the MMFD/MMUD contrast was carried into the multivariable model, so its reference is read as all HLA-matched donors. 17 of 85 transplanted patients had a mismatched donor (MMUD 15, MMFD 2; Table 1).",
      source_name = "Donor - MMFD/MMUD"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 87L,
    n_studies = 1L,
    age_range = "2-200 months (median 19)",
    weight_range = "4.3-55.5 kg (median 10)",
    disease_state = "Children receiving treosulfan-fludarabine conditioning before allogeneic haematopoietic stem cell transplantation, 91% for primary immune deficiency. 11 of 87 died during follow-up (adenovirus 3, EBV lymphoproliferative disease 2, sepsis 2, multiorgan failure 2, transplant-associated microangiopathy / veno-occlusive disease 1, progressive encephalopathy 1).",
    dose_range = "Treosulfan 10, 12 or 14 g/m^2 per dose by age band, 2 h IV infusion once daily for 3 days (30, 36 or 42 g/m^2 total).",
    regions = "United Kingdom (multicentre)",
    notes = "Cox proportional-hazards regression in R, time to death, follow-up at least 1 year (median 16 months). Univariable screening of cumulative AUC, age, CD34+ dose, stem cell source, T-cell depletion, donor type and diagnosis; covariates with P < 0.05 (AUC and mismatched donor) entered the multivariable model. Transplant-related mortality was 39% above and 3% below a cumulative AUC of 6,000 mg*h/L."
  )

  ini({
    # Table 3 'Multivariable analysis' (Cox proportional hazards):
    #   h(t) = h0(t) * exp(cov_auc_haz * AUC / 1000
    #                      + cov_hsct_hla_mismatch_haz * HSCT_HLA_MISMATCH)
    # Coefficients are the natural logs of the printed hazard ratios.
    # No baseline hazard is encoded: a Cox regression leaves h0(t)
    # unspecified, so it is not an unreported parameter. Figure 3b gives
    # Kaplan-Meier curves above / below 6,000 mg*h/L only, which cannot
    # identify h0(t) for this two-covariate model.
    cov_auc_haz <- log(1.32); label("Log hazard ratio for death per 1 g*h/L (1,000 mg*h/L) increase in cumulative treosulfan AUC(0-inf) (1/(g*h/L))") # Table 3 multivariable: HR 1.32 (95% CI 1.07, 1.64), P = 0.0093
    cov_hsct_hla_mismatch_haz <- log(3.35); label("Log hazard ratio for death with an HLA-mismatched family or unrelated donor vs an HLA-matched donor (unitless)") # Table 3 multivariable 'Donor - MMFD/MMUD': HR 3.35 (95% CI 0.74, 15.23), P = 0.12
  })

  model({
    lhr <- cov_auc_haz * AUC_TREOSULFAN_COURSE / 1000 + cov_hsct_hla_mismatch_haz * HSCT_HLA_MISMATCH
    hr <- exp(lhr)
  })
}
