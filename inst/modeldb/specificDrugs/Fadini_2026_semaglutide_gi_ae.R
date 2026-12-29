Fadini_2026_semaglutide_gi_ae <- function() {
  description <- paste0(
    "Descriptive logistic exposure-response curve for the proportion of ",
    "patients reporting a gastrointestinal side effect (nausea, vomiting, ",
    "GI complaints, diarrhoea, constipation, dyspepsia or abdominal pain) ",
    "against the estimated average steady-state plasma concentration of ",
    "oral semaglutide in real-world adults with type 2 diabetes (Fadini ",
    "2026, single-centre retrospective cohort, 3/7/14 mg once daily). ",
    "Fadini 2026 fitted a four-parameter logistic curve to the visit-level ",
    "data pooled over all patients, with bottom and top constrained to 0 ",
    "and 1 (Methods 'Statistical Analyses'), giving ",
    "p = 1 / (1 + exp(-slope * (eCavg - EC50))) with EC50 = 36.4 nmol/L ",
    "(Results 'Exposure and Occurrence of GI Side Effects', Figure 2D). ",
    "The curve is logistic in eCavg itself, not in log(eCavg), so it does ",
    "not start at 0: p = 0.145 at eCavg = 0. The slope was not printed; ",
    "it was obtained by the maintainers from the curve of Figure 2D ",
    "(0.0487 per nmol/L). A free two-parameter fit of the same curve ",
    "returns EC50 = 36.3 nmol/L, which confirms the logistic form against ",
    "the printed 36.4. The EC50 lies beyond the observed exposure range ",
    "(up to about 24 nmol/L), so the upper half of the curve is ",
    "extrapolation. There is no PK layer and no ODE: exposure enters as ",
    "the covariate CAV (nmol/L), computed by Fadini 2026 from dose and ",
    "covariates with the Overgaard 2021 formula reproduced in the ",
    "vignette. The paper's inferential GI analysis (a fixed-effects ",
    "logistic regression with patient as a factor) is not reconstructable ",
    "and is not this curve."
  )
  reference <- paste(
    "Fadini GP, Morieri ML, Boscaro C, Bonora BM, Cignarella A.",
    "Estimated Oral Semaglutide Exposure Has Distinct Relationships With",
    "Glycaemic Response, Weight Loss and Gastrointestinal Tolerability.",
    "Diabetes Obes Metab. 2026. doi:10.1111/dom.70840.",
    "The exposure formula Fadini 2026 used to compute CAV is from",
    "Overgaard RV, et al. Cell Rep Med. 2021;2(9):100387",
    "(doi:10.1016/j.xcrm.2021.100387), which is not part of this file.",
    sep = " "
  )
  vignette <- "Fadini_2026_semaglutide"
  units <- list(
    time = "n/a (exposure-response curve pooled over visits; the model carries no time term)",
    dosing = "n/a (no dose events; exposure enters as the covariate CAV in nmol/L)",
    concentration = "prob_gi_ae (probability, 0-1, that a GI side effect is reported at a visit)"
  )

  covariateData <- list(
    CAV = list(
      description = paste(
        "Estimated average steady-state plasma concentration of oral",
        "semaglutide at the prescribed once-daily dose (eCavg)."
      ),
      units = "nmol/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Fadini 2026 computed this per visit, without measuring",
        "semaglutide, as 1.2233 * dose (mg) * 0.814^male * 1.1^Asian *",
        "1.13^(upper GI tract disorder) * (body weight / 85 kg)^-0.636",
        "(Methods 'Definition of Exposure', from Overgaard 2021). The",
        "vignette implements the formula. Observed range in the cohort",
        "roughly 2-24 nmol/L (Figure 1B). At CAV = 0 the curve gives",
        "0.145, its intercept, not a placebo rate; the cohort had no",
        "untreated arm."
      ),
      source_name = "eCavg"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 256L,
    n_studies = 1L,
    age_mean = "65.6 years (SD 11.7)",
    weight_mean = "84.6 kg (SD 16.8)",
    sex_female_pct = 31.6,
    race_ethnicity = "Asian 6.3% (16/256); other groups not reported",
    disease_state = "type 2 diabetes, GLP-1 receptor agonist naive, baseline HbA1c 8.0% (SD 1.3), BMI 29.3 kg/m^2 (SD 5.4), diabetes duration 12.6 years (SD 8.8)",
    dose_range = "oral semaglutide 3, 7 or 14 mg once daily as prescribed; at the end of the on-drug period 51.2% were on 14 mg, 46.1% on 7 mg and 2.7% on 3 mg",
    regions = "Italy (diabetes outpatient clinic, University Hospital of Padua)",
    co_medication = "metformin 85.9%, SGLT2 inhibitors 37.9%, insulin 14.8%, sulphonylureas 8.2%, pioglitazone 3.5%",
    follow_up = "median 19 months (IQR 12-31); 18.8% discontinued; 41.8% reported a GI side effect at least once",
    notes = "Retrospective real-world cohort (Fadini 2026 Table 1). Plasma semaglutide was never measured; exposure was estimated from covariates. GI side effects were mapped from chart terms to MedDRA terms and analysed as a binary outcome at each visit."
  )

  ini({
    # Fadini 2026 Methods: "a four-parameter logistic curve was fitted to
    # the aggregated data to visualise the exposure-response relationship,
    # with the bottom and top constrained to 0 and 1." With bottom and
    # top fixed, two parameters remain: the midpoint and the steepness.
    # The curve of Figure 2D is not 0 at eCavg = 0, so the sigmoid is in
    # eCavg on its linear scale (the GraphPad 'log(agonist) vs response'
    # equation applied to untransformed X), not the Hill form
    # eCavg^h / (EC50^h + eCavg^h), which would pass through 0.
    lec50 <- log(36.4) ; label("Estimated average semaglutide concentration at which half of patients report a GI side effect (nmol/L)")  # Results 'Exposure and Occurrence of GI Side Effects': EC50 36.4 nmol/L; Figure 2D
    lslope <- log(0.0487) ; label("Steepness of the logistic curve in eCavg (1/(nmol/L))")  # Not printed. Read by the maintainers from the Figure 2D curve: least-squares fit of the traced curve with EC50 fixed at 36.4 gives 0.0487 per nmol/L (p = 0.145 at 0 and 0.349 at 23.6 nmol/L, matching the plotted ends); a free fit gives slope 0.0488 and EC50 36.3. Equivalent GraphPad HillSlope on the log10 scale 0.0487 / log(10) = 0.0211

    # The curve was fitted to aggregated proportions with no reported
    # error model; fixed at 0 so the model is a typical-value prediction.
    addSd <- fixed(0) ; label("Additive residual error on the GI side-effect probability; not reported, set to 0 (unitless)")
  })

  model({
    ec50 <- exp(lec50)
    slope <- exp(lslope)
    prob_gi_ae <- expit(slope * (CAV - ec50))
    prob_gi_ae ~ add(addSd)
  })
}
