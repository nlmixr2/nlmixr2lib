Seo_2026_efpeglenatide_nv_obesity <- function() {
  description <- "Repeated time-to-event (RTTE) model for efpeglenatide-induced nausea or vomiting in non-diabetic adults with obesity (Seo 2026 primary 'obesity model'). The log hazard is the sum of a constant baseline hazard, a non-drug (placebo / study) effect that starts at 1 and decays exponentially with time since the first dose, and a log-linear concentration effect slope * log(Cc + intercept) whose slope is attenuated by tolerance that develops as an Emax function of cumulative efpeglenatide AUC. The Choi 2025 two-compartment PK model with dual (bolus + transit-chain) subcutaneous absorption is embedded with its parameters fixed, exactly as the sequential PK-AE analysis fixed the individual PK. Exposes the hazard, the cumulative hazard and the event-free survival probability. Sister model fitted to the pooled obesity + type 2 diabetes data with an Emax drug effect: modellib('Seo_2026_efpeglenatide_nv_total')."
  reference <- paste(
    "Seo J, Choi S, Park S, Kim NY, Kim H, Lim H-S.",
    "Exposure-driven tolerance modeling of efpeglenatide-induced nausea or vomiting",
    "using repeated time-to-event analysis: implications for dose-escalation strategies.",
    "Front Pharmacol. 2026;17:1846164. doi:10.3389/fphar.2026.1846164.",
    "PK layer: Choi S, Seo J, Park S, Kim NY, Kim H, Lim H-S. Population pharmacokinetics",
    "of efpeglenatide in individuals with obesity and with type 2 diabetes.",
    "Front Pharmacol. 2025;16:1715585. doi:10.3389/fphar.2025.1715585.",
    sep = " "
  )
  vignette <- "Seo_2026_efpeglenatide_nv"
  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "ng/mL (Cc); the hazard is in events/h and sur is a probability"
  )

  compartmentData <- list(
    depot = list(analyte = "efpeglenatide", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "efpeglenatide", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "efpeglenatide", units = "mg", specimen = "plasma", verified = TRUE),
    auc_central = list(
      analyte = "cumulative efpeglenatide plasma AUC from the first dose",
      units = "ng*h/mL",
      specimen = "plasma",
      verified = TRUE
    ),
    cumhaz = list(
      analyte = "cumulative hazard of nausea or vomiting",
      units = "(unitless)",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description = "Baseline body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Acts only on the embedded Choi 2025 PK model: power exponents -0.927 on ka and 0.964 on CL/F, normalised to 92 kg. Seo 2026 screened BMI, age, sex and other covariates on the RTTE parameters and retained none, so weight affects the nausea/vomiting hazard only through exposure.",
      source_name = "WT"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age. Screened on all RTTE base-model parameters (Methods 'Covariates'; Supplementary Material S5 power model) and not retained.",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Results: including covariates lowered the OFV but did not improve the VPC, so none was kept in the final RTTE model."
    ),
    SEXF = list(
      description = "Sex. Screened on all RTTE base-model parameters (Supplementary Material S5 linear binary model) and not retained.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Not retained in the final RTTE model (Results)."
    ),
    BMI = list(
      description = "Baseline body mass index. Screened on all RTTE base-model parameters and not retained.",
      units = "kg/m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Not retained in the final RTTE model (Results)."
    ),
    HBA1C = list(
      description = "Glycated haemoglobin. Screened on all RTTE base-model parameters and not retained.",
      units = "%",
      type = "continuous",
      reference_category = NULL,
      notes = "Not retained in the final RTTE model (Methods 'Covariates')."
    ),
    TBILI = list(
      description = "Bilirubin. Screened on all RTTE base-model parameters and not retained.",
      units = "umol/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Not retained in the final RTTE model (Methods 'Covariates'). The paper says only 'bilirubin', taken here as total bilirubin; the units the analysis used are not stated (register units shown)."
    ),
    CREAT = list(
      description = "Serum creatinine. Screened on all RTTE base-model parameters and not retained.",
      units = "(not stated in the source)",
      type = "continuous",
      reference_category = NULL,
      notes = "Not retained in the final RTTE model (Methods 'Covariates'); the units the analysis used are not stated."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 265L, # Seo 2026 Table 1: HM-EXC-205, 205 efpeglenatide + 60 placebo
    n_studies = 1L, # HM-EXC-205 only (Table 1 'primary basis for the obesity model')
    n_events = 414L, # Seo 2026 Table 4: study 205 nausea/vomiting events (396 treatment + 18 placebo)
    disease_state = "Non-diabetic adults with obesity (BMI >= 30 kg/m^2, or >= 27 kg/m^2 with an obesity-related comorbidity; BMI > 42 kg/m^2 excluded; HbA1c <= 6.5%; diabetes explicitly excluded)", # Table 1, HM-EXC-205
    dose_range = "Subcutaneous efpeglenatide 4 or 6 mg once weekly (20 doses) or 6 or 8 mg every two weeks (9 doses), with a 4 mg two-week titration step in some biweekly arms; placebo", # Table 2, study 205
    follow_up = "183 (+/- 3) days", # Table 2, study 205
    notes = "Phase 2 study HM-EXC-205. 130/265 participants (49.1%) had at least one nausea or vomiting event: 118/205 (57.6%) on efpeglenatide and 12/60 (20%) on placebo (Table 4). Individual Choi 2025 empirical-Bayes PK parameters were fixed during the RTTE fit; participants on active treatment without a measurable PK sample were excluded. Event times relative to the first dose; date-only events (mainly HM-EXC-202) were treated as interval-censored over 24 h; simultaneous nausea and vomiting were separated by 0.1 h."
  )

  # Implementation notes (full justification in the vignette 'Assumptions
  # and deviations'):
  #
  # * Hazard (Seo 2026 Eqs. 1-3 and Supplementary Material S4 Eqs. 1, 2, 4):
  #     log h(t) = log(theta0) + exp(-ktol * t)
  #                + tol(t) * Slope * log(Cp + Intercept),
  #     tol(t)   = 1 - TOLmax * AUC(t) / (TC50 + AUC(t)).
  #   The non-drug term enters the LOG hazard with a maximum of 1 at t = 0
  #   (Methods: 'The maximum value for the non-drug effect was set at 1').
  #   `t` is the time since the first dose: an event table for this model
  #   must start at the first dose (or the first placebo dose) at time 0.
  # * The paper's 'ktol' is the decay rate of the NON-DRUG effect, not a
  #   tolerance rate; it is carried here as the canonical decay rate
  #   `lkdecay`. Tolerance is driven by cumulative AUC (`auc_central`).
  # * Natural logarithm, as NONMEM's LOG(). For a placebo subject (Cc = 0)
  #   the printed Eq. 3 still contributes Slope * log(Intercept) =
  #   0.627 * log(0.634) = -0.286 to the log hazard; this is kept as
  #   printed (no control stream is published to show otherwise).
  # * Choi 2025 PK is embedded verbatim except that DIS_DIAB is dropped: this
  #   model was fitted to non-diabetic participants only, so CL/F is the
  #   obesity value. All PK parameters, IIV and residual error are fixed()
  #   because the sequential PK-AE analysis fixed them; see
  #   modellib('Choi_2025_efpeglenatide') for their annotation.

  paper_specific_parameters <- c("lcc_offset", "logitf_depot_direct")

  ini({
    # ---- Embedded Choi 2025 PK model (Choi 2025 Table 3), fixed.
    lka <- fixed(log(0.006)); label("Absorption rate constant from depot to central, at 92 kg (1/h)") # Choi 2025 Table 3 ka = 0.006 1/h
    lcl <- fixed(log(0.032)); label("Apparent clearance CL/F in non-diabetic obesity, at 92 kg (L/h)") # Choi 2025 Table 3 'CL/F in obesity' = 0.032 L/h
    lvc <- fixed(log(2.80)); label("Apparent central volume of distribution Vc/F (L)") # Choi 2025 Table 3 Vc/F = 2.80 L
    lvp <- fixed(log(3.96)); label("Apparent peripheral volume of distribution Vp/F (L)") # Choi 2025 Table 3 Vp/F = 3.96 L
    lq <- fixed(log(0.073)); label("Apparent inter-compartmental clearance Q/F (L/h)") # Choi 2025 Table 3 Q/F = 0.073 L/h
    logitf_depot_direct <- fixed(-1.11); label("Logit of the dose fraction absorbed via the first-order bolus pathway (unitless)") # Choi 2025 Table 3 BIOF = -1.11 (BIOA1 = 0.248)
    lmtt <- fixed(log(2.680)); label("Mean transit time of the delayed-absorption transit chain (h)") # Choi 2025 Table 3 MTT = 2.680 h
    lntr <- fixed(log(5.520)); label("Number of transit compartments N; continuous (unitless)") # Choi 2025 Table 3 N = 5.520
    cov_wt_ka <- fixed(-0.927); label("Power exponent of (WT / 92 kg) on ka (unitless)") # Choi 2025 Table 3 = -0.927
    cov_wt_cl <- fixed(0.964); label("Power exponent of (WT / 92 kg) on CL/F (unitless)") # Choi 2025 Table 3 = 0.964

    # ---- RTTE nausea/vomiting hazard, Seo 2026 Table 5 'Obesity model'.
    lhaz_base <- log(0.000153); label("Baseline hazard of nausea or vomiting, theta0 (1/h)") # Table 5 obesity theta0 = 0.000153 hr-1 (bootstrap median 0.000169, 95% CI 0.0000640-0.000351)
    lkdecay <- log(0.0208); label("First-order decay rate of the non-drug effect on the log hazard, paper's theta_ktol (1/h)") # Table 5 obesity theta_ktol = 0.0208 hr-1 (bootstrap 0.0191, 0.00219-0.0263); t1/2 1.39 days per Table 6
    lslope <- log(0.627); label("Slope of the log-linear concentration effect on the log hazard, per natural-log unit of (Cc + intercept) (unitless)") # Table 5 obesity theta_Slope = 0.627 (bootstrap 0.592, 0.302-0.825)
    lcc_offset <- log(0.634); label("Concentration offset ('Intercept') added to Cc inside the log of the log-linear effect (ng/mL)") # Table 5 obesity theta_Intercept = 0.634 ng/mL (bootstrap 0.398, 0.000702-3.147)
    tolmax_slope <- 0.996; label("Maximum fractional tolerance on the slope, TOLmax_slope (unitless)") # Table 5 obesity theta_TOLmax_slope = 0.996 (bootstrap 0.996, 0.996-0.996)
    lauc50 <- log(109872); label("Cumulative AUC producing 50% of the maximum tolerance, TC50 (ng*h/mL)") # Table 5 obesity theta_TC50 = 109,872 hr*ng/mL (bootstrap 109,872, 109,872-109,872)

    # ---- Embedded Choi 2025 IIV (Choi 2025 Table 3, %CV -> log(1 + CV^2)), fixed.
    etalka ~ fixed(0.045312) # Choi 2025 Table 3 ka IIV 21.53% CV
    etalcl ~ fixed(0.051592) # Choi 2025 Table 3 CL/F IIV 23.01% CV
    etalvc ~ fixed(0.382964) # Choi 2025 Table 3 Vc/F IIV 68.31% CV
    etalvp ~ fixed(0.060484) # Choi 2025 Table 3 Vp/F IIV 24.97% CV
    etalmtt ~ fixed(0.193996) # Choi 2025 Table 3 MTT IIV 46.27% CV
    etalogitf_depot_direct ~ fixed(0.370157) # Choi 2025 Table 3 BIOA1 IIV 66.93% CV

    propSd <- fixed(0.15); label("Proportional residual error SD of the embedded PK model (fraction)") # Choi 2025 Table 3 eps prop = 0.15
  })

  model({
    # ---- Embedded Choi 2025 PK (obesity CL/F; see the implementation notes)
    ka <- exp(lka + etalka) * (WT / 92)^cov_wt_ka
    cl <- exp(lcl + etalcl) * (WT / 92)^cov_wt_cl
    vc <- exp(lvc + etalvc)
    vp <- exp(lvp + etalvp)
    q <- exp(lq)
    mtt <- exp(lmtt + etalmtt)
    ntr <- exp(lntr)
    f_depot_direct <- expit(logitf_depot_direct + etalogitf_depot_direct)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(depot) <- transit(ntr, mtt, 1 - f_depot_direct) - ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    f(depot) <- f_depot_direct

    # mg / L x 1000 = ng/mL
    Cc <- central / vc * 1000

    # ---- Cumulative AUC from the first dose (Seo 2026 Figure 1, A(5))
    d/dt(auc_central) <- Cc

    # ---- RTTE hazard (Seo 2026 Eqs. 1-3; Supplementary Material S4)
    haz_base <- exp(lhaz_base)
    kdecay <- exp(lkdecay)
    slope <- exp(lslope)
    cc_offset <- exp(lcc_offset)
    auc50 <- exp(lauc50)

    f_nd <- exp(-kdecay * t)
    tol <- 1 - tolmax_slope * auc_central / (auc50 + auc_central)
    f_d <- tol * slope * log(Cc + cc_offset)

    hazard <- haz_base * exp(f_nd + f_d)
    d/dt(cumhaz) <- hazard
    cumhaz(0) <- 0
    sur <- exp(-cumhaz)

    Cc ~ prop(propSd)
  })
}
