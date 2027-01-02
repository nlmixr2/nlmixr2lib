Hijazi_2018_blinatumomab_spd <- function() {
  description <- paste(
    "Static exposure-response sigmoidal inhibitory Emax model relating the",
    "cumulative serum blinatumomab AUC over a 4-week treatment period",
    "(AUCcum, covariate AUC_BLINATUMOMAB_CUM in h*ug/L) to the fold-change",
    "from screening in tumour size (sum of the products of the perpendicular",
    "diameters, SPD) at the end of that treatment, in adults with relapsed or",
    "refractory non-Hodgkin lymphoma given continuous intravenous blinatumomab",
    "0.5-90 ug/m^2/day (Hijazi 2018). The model is",
    "spd_fold = e0 - emax * AUC^hill / (ec50^hill + AUC^hill), with",
    "E0 = 1.20-fold (a 20% increase without treatment), Emax = 1.15,",
    "EC50 = 1,000 h*ug/L and gamma = 1.50, fitted in Phoenix WinNonlin 6.2.1",
    "to n = 68 patients; it predicts a 0.5-fold SPD at an AUCcum of",
    "1,340 h*ug/L. There is no structural pharmacokinetic component: AUCcum",
    "is noncompartmental (cumulative dose / clearance), so it enters as a",
    "per-subject covariate rather than through dose events. No",
    "inter-individual variability and no residual error are reported, so the",
    "model returns the deterministic curve. Companion model",
    "Hijazi_2018_blinatumomab_bcell carries the paper's first, independently",
    "fitted exposure-response model (B-cell depletion rate).",
    sep = " "
  )

  reference <- paste(
    "Hijazi Y, Klinger M, Kratzer A, Wu B, Baeuerle PA, Kufer P, Wolf A,",
    "Nagorsen D, Zhu M. Pharmacokinetic and Pharmacodynamic Relationship of",
    "Blinatumomab in Patients with Non-Hodgkin Lymphoma.",
    "Curr Clin Pharmacol. 2018;13(1):55-64.",
    "doi:10.2174/1574884713666180518102514. PMID 29773068. PMCID PMC6327122.",
    "Model form in Methods section 2.5.3 'Change in Tumor Size'; estimates in",
    "Table 1 and Results section 3.4.2 'Exposure-SPD Relationship'; fitted",
    "curve in Figure 3b. Companion model from the same paper:",
    "modellib('Hijazi_2018_blinatumomab_bcell').",
    sep = " "
  )

  vignette <- "Hijazi_2018_blinatumomab"

  units <- list(
    time = "h",
    dosing = "not applicable (static exposure-response model; blinatumomab exposure enters through the covariate AUC_BLINATUMOMAB_CUM rather than through rxode2 dose events)",
    concentration = "unitless (the modelled observation spd_fold is the ratio of end-of-treatment to screening tumour SPD, NOT a drug concentration; the driving covariate AUC_BLINATUMOMAB_CUM is in h*ug/L)"
  )

  covariateData <- list(
    AUC_BLINATUMOMAB_CUM = list(
      description = "Individual cumulative serum blinatumomab AUC over one 4-week treatment period (AUCcum = cumulative dose / clearance), the exposure metric that drives the sigmoidal inhibitory Emax term.",
      units = "h*ug/L",
      type = "continuous",
      reference_category = NULL,
      source_name = "AUCcum",
      notes = paste(
        "Noncompartmental: Hijazi 2018 Methods section 2.5.1 'The cumulative area under the concentration-versus-time curve (AUCcum) was calculated as dosecum/CL, where dosecum was the cumulative dose for an individual patient over a given 4-week treatment', with the individual CL = Ro / Css (Ro the infusion rate, Css the average steady-state concentration). It is a cumulative exposure over the whole treatment period, not an AUC over one dosing interval, which is why the column name carries the _CUM suffix.",
        "AUCcum therefore carries both the dose level and the treatment duration actually received (patients who stopped early accrue less). For a flat continuous infusion of duration T days, AUCcum (h*ug/L) = Css (pg/mL) x 24 x T / 1000, the paper's own identity time (day) = (AUCcum x 1000) / (Css x 24) in Results section 3.4.2.",
        "Figure 3b spans AUCcum of roughly 4-6,000 h*ug/L; the model is not supported outside that range. A single-paper column, defined by this entry."
      )
    )
  )

  population <- list(
    species = "human",
    n_subjects = 68L,
    n_studies = 1L,
    age_range = "20-80 years (median 65) in the 76 treated patients; not reported separately for the 68-patient analysis set",
    weight_range = "not reported",
    sex_female_pct = 25,
    disease_state = "Relapsed or refractory non-Hodgkin lymphoma (follicular lymphoma n = 28, mantle cell lymphoma n = 24, diffuse large B-cell lymphoma n = 14, other n = 10 of the 76 treated patients); baseline SPD 2.3-261 cm^2, mean 45.5 (SD 49.5) cm^2 in 71 evaluable patients",
    dose_range = "Blinatumomab by continuous intravenous infusion for 4 weeks at 0.5, 1.5, 5, 15, 30, 60 or 90 ug/m^2/day, flat or stepwise (5-60, 15-60, 5-15-60 ug/m^2/day); Supplemental Table 1",
    regions = "not reported (multicentre phase 1 study NCT00274742, enrolment February 2004 to August 2011)",
    endpoint = "Fold-change in tumour SPD (six largest dominant lymph nodes and nodal masses by CT, Cheson criteria) from screening to the end of the initial 4-week treatment, or to the measurement closest to treatment end for patients who withdrew early.",
    notes = paste(
      "Of 76 treated patients, 5 were excluded for early discontinuation (71 evaluable); one further patient (stepwise 5-15-60 ug/m^2/day, AUCcum 585 h*ug/L, SPD fold-change 3.2) was excluded as an outlier, and 68 had AUCcum data for the model (Results section 3.4.2, Table 1).",
      "Only the initial 4-week treatment was analysed; the authors note some patients reached their best response only after 8 weeks or during follow-up, so the model may understate the response to longer treatment.",
      "The same paper found that Css did not fit a PD model against SPD (high variability, confounded with step dosing) and instead proposed a target Css of >= 1,830 pg/mL from Figure 3a; that threshold is descriptive and is not part of this model."
    )
  )

  paper_specific_compartments <- c("spd_fold")

  ini({
    # Sigmoidal inhibitory Emax model with baseline, Hijazi 2018 Methods
    # section 2.5.3: E = Eo - (Emax x C^gamma) / (EC50^gamma + C^gamma),
    # C = AUCcum. Estimates from Table 1 (CV% = precision of the estimate).
    e0 <- 1.20
    label("SPD fold-change from screening without blinatumomab (unitless)") # Table 1 'Eo 1.20-fold (20% increase)', CV 13%

    emax <- 1.15
    label("Maximum decrease in SPD fold-change relative to e0 (unitless)") # Table 1 'Emax 1.15', CV 32%; Eo - Emax = 0.05-fold

    lec50 <- log(1000)
    label("AUCcum giving half of the maximum decrease (h*ug/L)") # Table 1 'EC50 1,000 h x ug/L', CV 45%

    hill <- 1.50
    label("Sigmoidicity factor gamma (unitless)") # Table 1 'gamma 1.50', CV 60%

    # No inter-individual variability and no residual-error magnitude are
    # reported (the WinNonlin fit used unstated weighting factors and
    # publishes point estimates only), so the residual SD is held at zero and
    # the model returns the deterministic curve.
    addSd <- fixed(0)
    label("Additive residual error on the SPD fold-change; not reported in source (unitless)")
  })

  model({
    ec50 <- exp(lec50)

    # AUC_BLINATUMOMAB_CUM and ec50 are both h*ug/L, so the Hill term is
    # dimensionless and spd_fold is a unitless ratio (1 = unchanged,
    # 0.5 = the 50% decrease of a Cheson partial response).
    spd_fold <- e0 -
      emax * AUC_BLINATUMOMAB_CUM^hill /
        (ec50^hill + AUC_BLINATUMOMAB_CUM^hill)

    spd_fold ~ add(addSd)
  })
}
