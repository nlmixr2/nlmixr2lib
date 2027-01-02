DeVos_2025_TB_mbl <- function() {
  description <- "Semi-mechanistic mycobacterial-load (MBL) time-to-positivity model for adults with rifampicin-resistant pulmonary tuberculosis (RR-TB) in the Free State province, South Africa (De Vos 2025), the Svensson 2017 bedaquiline MBL model re-calibrated to the EXIT-RIF RR-TB cohort (n = 496) to serve as the data-generating and analysis model for the SMARTT trial of whole-genome-sequencing (WGS)-guided individualised treatment. Three linked components on two time scales: (i) the bacterial load in the patient (mbl, bacteria per sputum inoculum) declines mono-exponentially from a baseline set by the patient's baseline MGIT time-to-positivity, with a half-life that carries a Box-Cox-transformed between-subject random effect, a fixed standard-of-care factor (1 - 0.5) and a 28% shortening while the patient receives WGS-guided individualised treatment (TRT = 1); (ii) the probability that a sputum sample holds viable bacteria is an Emax function of the inoculated load, with a per-sample log-normal inter-occasion random effect on the load; (iii) the bacteria inoculated into the MGIT tube grow logistically on the tube's own time scale and the hazard of a positive signal is proportional to the number of bacteria in the tube. The tube-time integral is solved in closed form, so the model exposes per sample the presence probability, the probability of a positive MGIT signal within the 42-day culture limit, and the median time-to-positivity of a sample with bacteria present; the probability of a positive culture is the endpoint, from which a sample's culture result is a Bernoulli draw. The WGS effect (-28% on the half-life) is the effect size the authors assumed for the sample-size calculation, not an estimate."
  reference <- paste(
    "De Vos E, Van Rie A, Abrams S. (2025).",
    "Improving the efficiency of drug resistant tuberculosis treatment trials:",
    "a time-to-event alternative marker for bacteriological response and",
    "adaptive minimization for randomization.",
    "BMC Med Res Methodol 25:265. doi:10.1186/s12874-025-02697-w.",
    "Structural model: Svensson EM, Karlsson MO. (2017). Modelling of",
    "mycobacterial load reveals bedaquiline's exposure-response relationship",
    "in patients with drug-resistant TB. J Antimicrob Chemother",
    "72(12):3398-3405. doi:10.1093/jac/dkx317;",
    "see modellib('Svensson_2017_bedaquiline').",
    sep = " "
  )
  vignette <- "DeVos_2025_TB_mbl"
  units <- list(
    time = "day",
    dosing = "(none; no dosing compartment -- treatment enters through the TRT covariate)",
    concentration = "bacteria per sputum inoculum (mbl)"
  )

  # The bacterial load mbl = mbl0 * exp(-cum_kel) is computed from the
  # integrated decline rate so it stays positive at the very small loads
  # reached after months of treatment, and so a time-varying TRT gives a
  # piecewise-exponential decline.
  paper_specific_compartments <- c("cum_kel", "prob_mgit_pos")
  paper_specific_parameters <- c("lscale_haz", "tcens_mgit")

  compartmentData <- list(
    cum_kel = list(
      analyte = "Integrated first-order decline rate of the Mycobacterium tuberculosis load in the patient",
      units = "(unitless)",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    TTP_MGIT_BASE = list(
      description = "Baseline (pre-treatment) time-to-positivity of the patient's sputum in MGIT liquid culture, in days. Time-fixed.",
      units = "days",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect on the baseline bacterial load: `mbl0 = exp(lmbl0) * (TTP_MGIT_BASE / 18.3)^cov_ttp_mbl0` with exponent -4.13 (De Vos 2025 Table 1 gamma*). The paper defines the reference as the population median baseline TTP of the EXIT-RIF cohort but does not print it. 18.3 days is the closed-form median time-to-positivity that the calibrated MGIT sub-model predicts for an inoculum of exp(lmbl0) = 933.58 bacteria, i.e. the reference at which a patient with the median baseline TTP is predicted to have the median baseline TTP; the article derives and checks it. It is not the 6.8-day C208 reference of Svensson 2017. Set TTP_MGIT_BASE = 18.3 for a typical patient.",
      source_name = "TTP_0,i"
    ),
    TRT = list(
      description = "WGS-guided individualised RR-TB treatment indicator: 1 while the patient receives treatment individualised on the whole-genome-sequencing result (SMARTT experimental arm), 0 under the standard-of-care regimen. May be time-varying.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (standard-of-care RR-TB regimen).",
      notes = "Multiplies the half-life by (1 + cov_trt_hl * TRT) = 0.72 (De Vos 2025 Table 1 beta_WGS = -0.28, the assumed 28% reduction in MBL half-life). Every SMARTT patient starts the standard regimen at diagnosis and switches to individualised treatment when the WGS result is available: within 2 weeks for half of the patients, otherwise on a day drawn uniformly between 15 and 28 (Methods 'Step 2'). Encode the experimental arm with TRT = 0 before the switch and 1 after; the integrated decline (cum_kel) then gives the piecewise-exponential load. Setting TRT = 1 from time 0 gives the paper's printed closed form. Both arms carry the fixed standard-of-care factor (1 + cov_soc_hl).",
      source_name = "WGS_i"
    ),
    OCC = list(
      description = "Sputum-sample occasion index for the inter-occasion variability on the load inoculated from each sample (1, 2, ...; one level per sampling visit).",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = "Carries `etaiov_mbl ~ 2.89 | OCC` (De Vos 2025 Table 1 sigma_S^2, the variance of z_ij in w_ij = exp(z_ij)). Give each sampling visit its own level; rxode2 expands the IOV eta only when a subject has at least two OCC levels.",
      source_name = "j (sample index in w_ij)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 496L,
    n_studies = 1L,
    age_range = "adults (EXIT-RIF / SMARTT eligibility; age distribution not reported)",
    sex_female_pct = 50,
    disease_state = "Adults with pulmonary rifampicin-resistant tuberculosis in the Free State province, South Africa. Calibration cohort: 496 participants of the prospective observational EXIT-RIF RR-TB cohort, with an expected 50% history of TB treatment, 78% HIV co-infection and 50% female (Methods 'Step 1: calibration of the model').",
    dose_range = "Standard-of-care RR-TB regimen per South African programme guidelines; the experimental arm switches to a WGS-guided individualised regimen once the sequencing result is available (day 14 to 28). No drug exposure enters the model.",
    regions = "South Africa (Free State province).",
    notes = "The structural model, the half-life IIV and Box-Cox shape, Pmax, MBL50, the sputum-sampling IOV and the MGIT growth rate kg are carried from Svensson 2017 (C208 bedaquiline trial, n = 189). MBL0, the baseline-TTP exponent gamma and the hazard scaling hscale were re-estimated on the EXIT-RIF baseline TTP distribution; Bmax was rescaled by the same factor f as MBL0 (MBL0* = f * MBL0, Bmax* = f * Bmax; f = 933.58 / 2140 = 0.436). The half-life mHL = 2.03 weeks is the calibrated value used in the paper (Table 1). The SOC factor beta_SOC = -0.5 is fixed for identifiability and beta_WGS = -0.28 is the assumed treatment effect for the SMARTT power calculation (NCT05017324)."
  )

  ini({
    # --- (i) Bacterial load in the patient (De Vos 2025 Table 1, 'used in this study' column) ---
    lrbase_mbl <- log(933.58); label("Baseline bacterial load MBL0 at the reference baseline TTP; bacteria per inoculum (organisms)") # Table 1 MBL0* 933.58 (s.e. 1.29), re-estimated on EXIT-RIF
    cov_ttp_rbase_mbl <- -4.13; label("Power exponent of baseline TTP on MBL0 (unitless)") # Table 1 gamma* -4.13 (s.e. 0.03), re-estimated on EXIT-RIF
    lthalf_mbl <- log(2.03 * 7); label("Reference half-life of the bacterial-load decline mHL (day)") # Table 1 mHL 2.03 weeks = 14.21 days; the model's treatment time is in days (Methods final MBL equation)
    cov_soc_thalf_mbl <- fixed(-0.5); label("Standard-of-care fractional effect on the half-life beta_SOC (unitless)") # Table 1 beta_SOC -0.50; Methods: constrained to 0.5 in magnitude for identifiability of beta_WGS
    cov_trt_thalf_mbl <- -0.28; label("Fractional effect of WGS-guided individualised treatment on the half-life beta_WGS (unitless)") # Table 1 beta_WGS -0.28; Results: the assumed 28% half-life reduction, a design value, not an estimate
    boxcox_lhl <- 0.66; label("Box-Cox shape parameter of the IIV on the half-life BXP (unitless)") # Table 1 BXP 0.66 (Svensson 2017 value)
    # --- (ii) Probability of bacterial presence (Table 1, Svensson 2017 values) ---
    pmax_pos <- fixed(0.97); label("Maximal probability of bacterial presence in a sample Pmax (unitless)") # Table 1 Pmax 0.97 (Svensson 2017 Table 2: 0.969 FIX)
    ec50_culture_pos <- fixed(0.5); label("Inoculated load giving half of Pmax MBL50; bacteria per inoculum (organisms)") # Table 1 MBL50 0.50 (Svensson 2017 Table 2: 0.5 FIX)
    # --- (iii) Growth in the MGIT tube (Table 1) ---
    lkgrow_mgit <- log(1.38e-6); label("Logistic growth rate constant in the MGIT tube kG (1/(day*organisms))") # Table 1 kG 1.38e-6 1/(day x bacteria), not re-estimated
    lbmax_mgit <- log(207733.7); label("Maximum bacterial carrying capacity of the MGIT tube Bmax (organisms)") # Table 1 Bmax* 207733.7 (s.e. 286.72) = f x 4.76e5
    lscale_haz <- log(1.558e-6); label("Hazard of a positive MGIT signal per bacterium in the tube hscale (1/(day*organisms))") # Table 1 hscale* 1.558e-6 (s.e. 2.92e-9), re-estimated on EXIT-RIF
    tcens_mgit <- fixed(42); label("MGIT culture limit: a sample with no signal by this tube time is negative (day)") # Supplement A: right-censored if not positive after 42 days (Methods Step 2 simulated up to 50 days)
    # --- Random effects ---
    etalthalf_mbl ~ 0.33 # Table 1 sigma_I^2 0.33 (variance of eta_i; Box-Cox transformed in model())
    etaiov_mbl ~ 2.89 | OCC # Table 1 sigma_S*^2 2.89 (variance of z_ij, w_ij = exp(z_ij)); Svensson 2017 Table 2 prints 3.71
    # Placeholder so the probability output can be declared as an endpoint;
    # the source likelihood is a censored time-to-event and has no residual error.
    addSd_prob_mgit_pos <- fixed(0.001); label("Placeholder additive residual on the positive-MGIT probability; not from the source (fraction)")
  })

  model({
    # (i) Bacterial load in the patient (De Vos 2025 Methods, final MBL
    # equation): HL_i = mHL * (1 + beta_SOC) * (1 + beta_WGS * WGS_i) * exp(psi_i)
    # with the Box-Cox eta psi_i = (exp(eta_i)^BXP - 1) / BXP.
    phi_lhl <- (exp(etalthalf_mbl)^boxcox_lhl - 1) / boxcox_lhl
    thalf_mbl <- exp(lthalf_mbl) * (1 + cov_soc_thalf_mbl) * (1 + cov_trt_thalf_mbl * TRT) * exp(phi_lhl)
    kel_mbl <- log(2) / thalf_mbl
    # A_i = MBL0 * (TTP_0,i / TTP_0,p)^gamma; 18.3 days is the derived
    # reference (see covariateData$TTP_MGIT_BASE$notes).
    rbase_mbl <- exp(lrbase_mbl) * (TTP_MGIT_BASE / 18.3)^cov_ttp_rbase_mbl
    d/dt(cum_kel) <- kel_mbl
    cum_kel(0) <- 0
    mbl <- rbase_mbl * exp(-cum_kel)

    # Load inoculated from one sputum sample, MBL * w_ij with
    # w_ij = exp(z_ij); the same draw enters the presence probability and the
    # MGIT inoculum B(0) (Svensson 2017 Eq. 2-3).
    b_inoc <- mbl * exp(etaiov_mbl)

    # (ii) Probability of bacterial presence in the sample (Emax form).
    prob_culture_pos <- pmax_pos * b_inoc / (b_inoc + ec50_culture_pos)

    # (iii) MGIT tube on its own time scale tau (days since inoculation):
    # dB/dtau = kG * B * (Bmax - B), B(0) = b_inoc, hazard = hscale * B.
    # The cumulative hazard integrates in closed form to
    #   H(tau) = (hscale / kG) * log(1 + b_inoc * (exp(kG * Bmax * tau) - 1) / Bmax).
    kgrow_mgit <- exp(lkgrow_mgit)
    bmax_mgit <- exp(lbmax_mgit)
    scale_haz <- exp(lscale_haz)
    cumhaz_mgit_cens <- (scale_haz / kgrow_mgit) *
      log(1 + b_inoc * (exp(kgrow_mgit * bmax_mgit * tcens_mgit) - 1) / bmax_mgit)
    # Probability that the sample gives a positive signal within the culture
    # limit: bacteria present AND the event occurs before tcens_mgit.
    prob_mgit_pos <- prob_culture_pos * (1 - exp(-cumhaz_mgit_cens))
    # Median time-to-positivity of a sample with bacteria present (tau at
    # H = log(2)); can exceed the culture limit at very low loads.
    ttp_med_mgit <- log(1 + bmax_mgit * (exp(log(2) * kgrow_mgit / scale_haz) - 1) / b_inoc) /
      (kgrow_mgit * bmax_mgit)

    # The culture result of a sample is Bernoulli(prob_mgit_pos); draw it
    # from the simulated probability (see the article).
    prob_mgit_pos ~ add(addSd_prob_mgit_pos)
  })
}
