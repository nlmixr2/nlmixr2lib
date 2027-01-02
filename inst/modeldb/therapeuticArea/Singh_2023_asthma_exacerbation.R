Singh_2023_asthma_exacerbation <- function() {
  description <- paste(
    "Parametric time-to-event model for the time to the first moderate or",
    "severe asthma exacerbation in adults with moderate-to-severe asthma on",
    "regular maintenance inhaled corticosteroid (ICS) or ICS/long-acting",
    "beta-agonist therapy, pooled from nine phase III/IV trials (16,282",
    "patients, 1816 first events, up to 1 year). The hazard is constant in",
    "time apart from a seasonal sine wave: a base hazard of 0.188 per year",
    "for a never-smoking man on fluticasone propionate (FP) with baseline",
    "ACQ-5 2, BMI 27.6 kg/m^2 and FEV1 73 percent predicted, multiplied by",
    "fractional-change factors (1 + theta) for former and current smoking,",
    "female sex, baseline ACQ-5, BMI and percent-predicted FEV1, and for",
    "treatment with fluticasone propionate/salmeterol (FP/SAL, -30.8",
    "percent) or budesonide/formoterol (BUD/FOR, +32.1 percent) relative to",
    "FP, and by exp(0.304 * sin(2 * pi * (calendar time + 0.27))) with",
    "calendar time in fractional years, which peaks in late December. The",
    "model exposes the hazard (1/year), the cumulative hazard `cumhaz` and",
    "the exacerbation-free probability `sur`. The model was developed by",
    "Oosterholt et al. 2023 (doi:10.1111/bcp.15801) and reprinted in Singh",
    "2023 Table 1, which is the source of every value here; the sister",
    "ACQ-5 turnover model is Singh_2023_asthma_acq5. Time in years.",
    sep = " "
  )
  reference <- paste(
    "Singh D, Oosterholt S, Pavord I, Garcia G, Abhijith PG, Della Pasqua O.",
    "Understanding the Clinical Implications of Individual Patient",
    "Characteristics and Treatment Choice on the Risk of Exacerbation in",
    "Asthma Patients with Moderate-Severe Symptoms.",
    "Adv Ther. 2023;40(10):4606-4625. doi:10.1007/s12325-023-02590-2.",
    "Table 1 and its footnote equation reprint, with permission, the final",
    "model first published in: Oosterholt S, Pavord ID, Brusselle G,",
    "Yorgancioglu A, Pitrez PM, Abhijith PG, Teli C, Della Pasqua O.",
    "Modelling ASthma TrEatment Responses (MASTER): Effect of individual",
    "patient characteristics on the risk of exacerbation in moderate or",
    "severe asthma: A time-to-event analysis of randomized clinical trials.",
    "Br J Clin Pharmacol. 2023. doi:10.1111/bcp.15801.",
    sep = " "
  )
  vignette <- "Singh_2023_asthma"

  units <- list(
    time = "year",
    dosing = "(no dose events; each treatment is a regular twice-daily maintenance inhaler regimen identified by its arm indicator)",
    concentration = "(no concentration; the outputs are a hazard in 1/year, a unitless cumulative hazard and a unitless exacerbation-free probability)"
  )

  compartmentData <- list(
    cumhaz = list(
      analyte = "none",
      units = "(unitless cumulative hazard of the first moderate or severe exacerbation)",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    ACQ5_BL = list(
      description = "Baseline 5-item Asthma Control Questionnaire score (mean of five items, 0-6; higher = worse control).",
      units = "(score)",
      type = "continuous",
      notes = paste(
        "Linear fractional effect on the hazard, (1 + 0.207 * (ACQ5_BL - 2)) (Table 1, 'fractional increase in hazard per unit ACQ-5').",
        "Reference as the source reports it: 2 points (centring value of the Table 1 footnote equation)."
      ),
      source_name = "ACQ-5 baseline"
    ),
    SEXF = list(
      description = "Biological sex, 1 = female, 0 = male.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Hazard factor (1 + 0.327 * SEXF) (Table 1, 'fractional increase in hazard relative to male').",
      source_name = "FEMALE"
    ),
    BMI = list(
      description = "Baseline body mass index.",
      units = "kg/m^2",
      type = "continuous",
      notes = paste(
        "Linear fractional effect on the hazard, (1 + 0.0279 * (BMI - 27.6)) (Table 1).",
        "Reference as the source reports it: 27.6 kg/m^2 (centring value of the Table 1 footnote equation)."
      ),
      source_name = "BMI"
    ),
    FEV1_PCTPRED = list(
      description = "Baseline forced expiratory volume in 1 second as percent of predicted.",
      units = "%",
      type = "continuous",
      notes = paste(
        "Linear fractional effect on the hazard, (1 - 0.00834 * (FEV1_PCTPRED - 73)) (Table 1, 'fractional change in hazard per % change in FEV1').",
        "Reference as the source reports it: 73 percent predicted (centring value of the Table 1 footnote equation)."
      ),
      source_name = "FEV1P"
    ),
    SMOKE_FORMER = list(
      description = "1 = former smoker at baseline, 0 otherwise.",
      units = "(binary)",
      type = "binary",
      reference_category = "0; never smoked when SMOKE_CURRENT is also 0",
      notes = "Hazard factor (1 + 0.268 * SMOKE_FORMER) (Table 1, 'relative to never smoked'). Mutually exclusive with SMOKE_CURRENT.",
      source_name = "previous smoker"
    ),
    SMOKE_CURRENT = list(
      description = "1 = current smoker at baseline, 0 otherwise.",
      units = "(binary)",
      type = "binary",
      reference_category = "0; never smoked when SMOKE_FORMER is also 0",
      notes = "Hazard factor (1 + 0.51 * SMOKE_CURRENT) (Table 1, 'relative to never smoked'). The register's paired reference for SMOKE_CURRENT is former smoker (with SMOKE_NEVER); in this model it is paired with SMOKE_FORMER and the reference is never smoked.",
      source_name = "current smoker"
    ),
    TRT_FLUTICASONE_SALMETEROL = list(
      description = "1 = regular maintenance fluticasone propionate/salmeterol (FP/SAL), 0 otherwise.",
      units = "(binary)",
      type = "binary",
      reference_category = "0; FP monotherapy when TRT_BUDESONIDE_FORMOTEROL is also 0",
      notes = "Hazard factor (1 - 0.308 * TRT_FLUTICASONE_SALMETEROL) (Table 1, 'relative to FP'). Doses 100/50, 250/50 or 500/50 ug twice daily; ICS dose is not a covariate.",
      source_name = "FP/SAL"
    ),
    TRT_BUDESONIDE_FORMOTEROL = list(
      description = "1 = regular fixed maintenance budesonide/formoterol (BUD/FOR, not maintenance-and-reliever), 0 otherwise.",
      units = "(binary)",
      type = "binary",
      reference_category = "0; FP monotherapy when TRT_FLUTICASONE_SALMETEROL is also 0",
      notes = "Hazard factor (1 + 0.321 * TRT_BUDESONIDE_FORMOTEROL) (Table 1, 'relative to FP'). The arm may change within a subject (the paper's treatment-switch scenarios); the hazard uses the value in force.",
      source_name = "BUD/FOR"
    ),
    TCAL_START = list(
      description = "Time of the calendar year at model time 0, as a fraction of a year since 1 January (0 = 1 January, 0.5 = early July).",
      units = "year",
      type = "continuous",
      notes = paste(
        "Calendar time at model time t is TCAL_START + t (years). The seasonal factor exp(0.304 * sin(2 * pi * (TCAL_START + t + 0.27))) peaks at calendar time -0.02 year (about 24 December) and is lowest in late June.",
        "Reference as the source reports it: n/a -- argument of a 1-year periodic function."
      ),
      source_name = "calendar time"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 16282L,
    n_studies = 9L,
    age_range = "adults (individual ages not tabulated for the pooled population)",
    sex_female_pct = 66.1,
    disease_state = "Moderate-to-severe asthma on regular fixed-dose ICS or ICS/LABA maintenance therapy.",
    dose_range = paste(
      "FP 100, 250 or 500 ug twice daily (n = 7490); FP/SAL 100/50, 250/50",
      "or 500/50 ug twice daily (n = 8049); BUD/FOR 100/6 to 400/12 ug",
      "twice daily (n = 743); up to 1 year."
    ),
    regions = "multinational",
    notes = paste(
      "Studies ADA109055, ADA109057, HZA113091, HZA115150, SAM40027,",
      "SAM40056, SAM40065, SAM40086 and SAS115359 (Singh 2023 Data Source",
      "and Table S2); 1816 first moderate or severe exacerbations (systemic",
      "corticosteroids for at least 3 days, hospitalisation, or an emergency",
      "visit requiring systemic corticosteroids). Female percent from the",
      "Table S1 sex counts (10,758 of 16,282). Baseline ACQ-5 was available",
      "for 1825 patients and percent-predicted FEV1 for about 6000 (Table",
      "S1). No variance components: a parametric time-to-event model."
    )
  )

  paper_specific_parameters <- c("haz_seasonal_amp", "haz_seasonal_phase")

  ini({
    # Singh 2023 Table 1. The reference patient is a never-smoking man on FP
    # with ACQ-5 2, BMI 27.6 kg/m^2 and FEV1 73 percent predicted (the
    # centring values of the footnote equation). Time unit: year (the phase
    # shift is printed in years and the base hazard reproduces the 1-year
    # exacerbation probabilities of Figure 2 on a per-year scale).
    lhaz_rate <- log(0.188); label("Base hazard of the first exacerbation for the reference patient on FP (1/year)") # Table 1: Base hazard (thetaBASE) 0.188 (SE 0.0045, RSE 2.4%)

    cov_acq5_bl_haz <- 0.207; label("Fractional increase in hazard per ACQ-5 point above a baseline of 2 (unitless)") # Table 1: fHAZ ACQ-5 0.207 (RSE 30.4%)
    cov_sexf_haz <- 0.327; label("Fractional increase in hazard for women relative to men (unitless)") # Table 1: fHAZ female 0.327 (RSE 25.4%)
    cov_bmi_haz <- 0.0279; label("Fractional increase in hazard per kg/m^2 of BMI above 27.6 (m^2/kg)") # Table 1: fHAZ BMI 0.0279 (RSE 25.2%)
    cov_fev1_pctpred_haz <- -0.00834; label("Fractional change in hazard per percent-predicted FEV1 above 73 (1/%)") # Table 1: fHAZ FEV1 -0.00834 (RSE 24.0%)
    cov_smoke_current_haz <- 0.51; label("Fractional increase in hazard for current smokers relative to never smokers (unitless)") # Table 1: fHAZ current smoker 0.51 (RSE 23.7%)
    cov_smoke_former_haz <- 0.268; label("Fractional increase in hazard for former smokers relative to never smokers (unitless)") # Table 1: fHAZ former smoker 0.268 (RSE 26.7%)
    cov_trt_budesonide_formoterol_haz <- 0.321; label("Fractional increase in hazard on BUD/FOR relative to FP (unitless)") # Table 1: fHAZ BUD/FOR 0.321 (RSE 33.0%)
    cov_trt_fluticasone_salmeterol_haz <- -0.308; label("Fractional change in hazard on FP/SAL relative to FP (unitless)") # Table 1: fHAZ FP/SAL -0.308 (RSE 11.3%)

    haz_seasonal_amp <- 0.304; label("Amplitude of the seasonal sine wave on the log hazard (unitless)") # Table 1: fHAZ amplitude 0.304 (RSE 0.2%)
    haz_seasonal_phase <- 0.27; label("Phase shift of the seasonal sine wave (year)") # Table 1: Phase shift (years) 0.27 (RSE 0.2%)

    # A time-to-event model has no residual error; this placeholder on the
    # survival probability lets nlmixr2 accept the model for simulation. It is
    # not from the source.
    addSd <- fixed(0.001); label("Placeholder additive residual on the exacerbation-free probability sur; not from the source (unitless)")
  })

  model({
    # Table 1 footnote equation: every effect is a fractional-change factor
    # (1 + theta * x) on the base hazard.
    f_cov <- (1 + cov_smoke_former_haz * SMOKE_FORMER) *
      (1 + cov_smoke_current_haz * SMOKE_CURRENT) *
      (1 + cov_bmi_haz * (BMI - 27.6)) *
      (1 + cov_fev1_pctpred_haz * (FEV1_PCTPRED - 73)) *
      (1 + cov_acq5_bl_haz * (ACQ5_BL - 2)) *
      (1 + cov_sexf_haz * SEXF)
    f_trt <- (1 + cov_trt_budesonide_formoterol_haz * TRT_BUDESONIDE_FORMOTEROL) *
      (1 + cov_trt_fluticasone_salmeterol_haz * TRT_FLUTICASONE_SALMETEROL)

    # Seasonal factor exp(theta_amp * sin(calendar time + theta_phase)). The
    # printed equation omits the 2*pi; with calendar time and the phase in
    # years a 1-year period needs it, and it puts the peak in late December
    # ('this risk is bigger in winter', Abstract).
    tcal <- TCAL_START + t
    f_season <- exp(haz_seasonal_amp * sin(2 * pi * (tcal + haz_seasonal_phase)))

    hazard <- exp(lhaz_rate) * f_cov * f_trt * f_season
    d/dt(cumhaz) <- hazard
    cumhaz(0) <- 0
    sur <- exp(-cumhaz)

    sur ~ add(addSd)
  })
}
