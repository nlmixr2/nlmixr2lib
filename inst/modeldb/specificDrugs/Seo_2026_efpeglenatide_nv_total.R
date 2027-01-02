Seo_2026_efpeglenatide_nv_total <- function() {
  description <- "Repeated time-to-event (RTTE) model for efpeglenatide-induced nausea or vomiting in the pooled population of adults with type 2 diabetes or non-diabetic obesity (Seo 2026 exploratory 'total model'). The log hazard is the sum of a constant baseline hazard, a non-drug (placebo / study) effect that starts at 1 and decays exponentially with time since the first dose, and an Emax concentration effect Emax * tol1 * Cc / (EC50 * tol2 + Cc) in which cumulative-AUC-driven tolerance lowers Emax (tol1) and raises EC50 (tol2) with a shared AUC50. The Choi 2025 two-compartment PK model with dual (bolus + transit-chain) subcutaneous absorption and its disease-status effect on CL/F is embedded with its parameters fixed, as the sequential PK-AE analysis fixed the individual PK. Exposes the hazard, the cumulative hazard and the event-free survival probability. Primary sister model for non-diabetic obesity (log-linear drug effect): modellib('Seo_2026_efpeglenatide_nv_obesity')."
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
    ),
    DIS_DIAB = list(
      description = "Type 2 diabetes disease status",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (non-diabetic obesity, study HM-EXC-205)",
      notes = "Acts only on the embedded Choi 2025 PK model: CL/F is 1.375-fold higher in type 2 diabetes (0.044 vs 0.032 L/h). 1 = participant with type 2 diabetes (studies HM-EXC-102, -201, -202, -203, -204; obesity status not determined); 0 = non-diabetic participant with obesity (HM-EXC-205) per Seo 2026 Table 1. No direct disease-status effect on the hazard was retained.",
      source_name = "T2DM and obesity status"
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
    n_subjects = 678L, # Seo 2026 Table 1 Total: 498 efpeglenatide + 180 placebo
    n_studies = 6L, # Seo 2026 Table 1: HM-EXC-102 (phase 1), -201, -202, -203, -204, -205 (phase 2)
    n_events = 672L, # Seo 2026 Table 4 Total: 628 treatment + 44 placebo events
    disease_state = "Adults with type 2 diabetes (studies HM-EXC-102 to -204, 413 participants, obesity status not determined) or non-diabetic obesity (HM-EXC-205, 265 participants)", # Table 1
    dose_range = "Subcutaneous efpeglenatide single doses 2-100 ug/kg, and multiple doses 0.3-16 mg once weekly, every two weeks or every four weeks, with titration in three studies; placebo", # Methods 'Clinical trial data sources' and Table 2
    follow_up = "59 to 183 days by study (protocol-defined)", # Table 2
    notes = "One phase 1 and five phase 2 studies. 247/678 participants (36.4%) had at least one nausea or vomiting event: 219/498 on efpeglenatide and 28/180 on placebo (Table 4). Liraglutide comparator arms were not analysed. Interpreted by the authors as an exploratory model of the pooled data, not as a model of a pure type 2 diabetes population. Individual Choi 2025 empirical-Bayes PK parameters were fixed during the RTTE fit; participants on active treatment without a measurable PK sample were excluded. Event times relative to the first dose; date-only events (mainly HM-EXC-202) were treated as interval-censored over 24 h; simultaneous nausea and vomiting were separated by 0.1 h."
  )

  # Implementation notes (full justification in the vignette 'Assumptions
  # and deviations'):
  #
  # * Hazard (Seo 2026 Eqs. 1, 2, 4 and Supplementary Material S4 Eqs. 1, 3, 5):
  #     log h(t) = log(theta0) + exp(-ktol * t)
  #                + Emax * tol1(t) * Cp / (EC50 * tol2(t) + Cp),
  #     tol1(t)  = 1 - TOLmax1 * AUC(t) / (TC50 + AUC(t)),
  #     tol2(t)  = 1 + TOLmax2 * AUC(t) / (TC50 + AUC(t)).
  #   At full tolerance Emax falls to 5.22 * (1 - 0.829) = 0.893 and EC50
  #   rises to 81.0 * (1 + 0.996) = 161.7 ng/mL, the values Results quote.
  #   The non-drug term enters the LOG hazard with a maximum of 1 at t = 0
  #   (Methods: 'The maximum value for the non-drug effect was set at 1').
  #   `t` is the time since the first dose: an event table for this model
  #   must start at the first dose (or the first placebo dose) at time 0.
  # * The paper's 'ktol' is the decay rate of the NON-DRUG effect, not a
  #   tolerance rate; it is carried here as the canonical decay rate
  #   `lkdecay`. Tolerance is driven by cumulative AUC (`auc_central`).
  # * Choi 2025 PK is embedded verbatim, including the type 2 diabetes
  #   effect on CL/F. All PK parameters, IIV and residual error are fixed()
  #   because the sequential PK-AE analysis fixed them; see
  #   modellib('Choi_2025_efpeglenatide') for their annotation.

  paper_specific_parameters <- c("logitf_depot_direct")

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
    cov_diab_cl <- fixed(1.375); label("Multiplier on CL/F for type 2 diabetes; 1.375^DIS_DIAB (unitless)") # Choi 2025 Table 3: CL/F 0.044 L/h in T2DM vs 0.032 L/h in obesity

    # ---- RTTE nausea/vomiting hazard, Seo 2026 Table 5 'Total model'.
    lhaz_base <- log(0.0000702); label("Baseline hazard of nausea or vomiting, theta0 (1/h)") # Table 5 total theta0 = 0.0000702 hr-1 (bootstrap median 0.0000674, 95% CI 0.0000381-0.000122)
    lkdecay <- log(0.0117); label("First-order decay rate of the non-drug effect on the log hazard, paper's theta_ktol (1/h)") # Table 5 total theta_ktol = 0.0117 hr-1 (bootstrap 0.00901, 0.00404-0.0147); t1/2 2.47 days per Table 6
    lemax <- log(5.22); label("Maximum drug effect on the log hazard before tolerance, Emax (unitless)") # Table 5 total theta_Emax = 5.22 (bootstrap 3.622, 2.672-8.472)
    lec50 <- log(81.0); label("Concentration producing half of Emax before tolerance, EC50 (ng/mL)") # Table 5 total theta_EC50 = 81.0 ng/mL (bootstrap 0.102, 0.00083-307.315)
    tolmax_emax <- 0.829; label("Maximum fractional tolerance reduction of Emax, TOLmax1 (unitless)") # Table 5 total theta_TOLmax1 = 0.829 (bootstrap 0.824, 0.616-0.996)
    tolmax_ec50 <- 0.996; label("Maximum fractional tolerance increase of EC50, TOLmax2 (unitless)") # Table 5 total theta_TOLmax2 = 0.996 (bootstrap 0.996, 0.996-0.996)
    lauc50 <- log(109872); label("Cumulative AUC producing 50% of the maximum tolerance, shared TC50 (ng*h/mL)") # Table 5 total theta_TC50 = 109,872 hr*ng/mL (bootstrap 109,872, 109,872-109,872)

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
    # ---- Embedded Choi 2025 PK
    ka <- exp(lka + etalka) * (WT / 92)^cov_wt_ka
    cl <- exp(lcl + etalcl) * (WT / 92)^cov_wt_cl * cov_diab_cl^DIS_DIAB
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

    # ---- RTTE hazard (Seo 2026 Eqs. 1, 2, 4; Supplementary Material S4)
    haz_base <- exp(lhaz_base)
    kdecay <- exp(lkdecay)
    emax <- exp(lemax)
    ec50 <- exp(lec50)
    auc50 <- exp(lauc50)

    f_nd <- exp(-kdecay * t)
    tol_frac <- auc_central / (auc50 + auc_central)
    tol1 <- 1 - tolmax_emax * tol_frac
    tol2 <- 1 + tolmax_ec50 * tol_frac
    f_d <- emax * tol1 * Cc / (ec50 * tol2 + Cc)

    hazard <- haz_base * exp(f_nd + f_d)
    d/dt(cumhaz) <- hazard
    cumhaz(0) <- 0
    sur <- exp(-cumhaz)

    Cc ~ prop(propSd)
  })
}
