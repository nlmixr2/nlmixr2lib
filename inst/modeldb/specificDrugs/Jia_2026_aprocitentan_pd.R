Jia_2026_aprocitentan_pd <- function() {
  description <- paste0(
    "Direct-effect pharmacodynamic / circadian-rhythm model of 24-hour systolic and ",
    "diastolic blood pressure during aprocitentan (a dual endothelin receptor antagonist) ",
    "treatment of resistant hypertension, extrapolated to elderly Chinese patients (Jia 2026). ",
    "Two outputs, sbp and dbp (mmHg), each the sum of a circadian baseline and a drug effect: ",
    "E(t) = Ecircadian(t) + Edrug(t). The circadian baseline is a triple-harmonic Fourier ",
    "(cosinor) function of the wall-clock hour, Ecircadian(t) = E0 + sum_i Ai * ",
    "cos(2*pi/Ti * (TCLOCK - phi_i)) over the 24-, 12- and 8-hour periods (Jia 2026 equation 3). ",
    "The drug effect is a direct-effect sigmoid Emax of the aprocitentan plasma concentration, ",
    "Edrug(t) = Emax * Cp^gamma / (EC50^gamma + Cp^gamma) (Jia 2026 equation 2); Emax is negative ",
    "because the drug lowers blood pressure. ",
    "THERE IS NO PK COMPONENT IN THIS FILE, AND THAT IS DELIBERATE. Jia 2026's drug input is a ",
    "whole-body PBPK model of aprocitentan built in the proprietary platform Open Systems ",
    "Pharmacology Suite (PK-Sim / MoBi 12.1); its physiology, partition coefficients, enzyme and ",
    "transporter clearances are generated inside the platform and are not published as a portable ",
    "ODE system, so no compartmental PK can be recovered from the paper. The aprocitentan plasma ",
    "concentration therefore enters this file as the externally supplied covariate CEFFECT (in ",
    "ug/mL, the unit of EC50), on the same pattern as Cordes_2016_isoniazid_pd and ",
    "Crass_2025_pegcetacoplan_ga_exposureresponse. Pair it with any aprocitentan PK model that can ",
    "report a plasma concentration; the paper notes aprocitentan reaches Cmax about 4-5 hours ",
    "after an oral dose and has an effective half-life of about 41 hours. Set CEFFECT to 0 for the ",
    "drug-free circadian baseline. ",
    "Deterministic typical-value model: Jia 2026 reports no between-subject variability and no ",
    "residual-error model for the integrated prediction (only the circadian least-squares fit ",
    "RMSE of 0.834 mmHg for SBP and 0.771 mmHg for DBP), so there are no eta terms and the ",
    "additive residual SDs are FIXED at 0. The EC50 (0.65 ug/mL) and Hill coefficient (1.95) are ",
    "identical for the two endpoints in Jia 2026's Supplementary Table 4; they are kept as ",
    "separate per-output parameters here to mirror the table rows, and the circadian baseline ",
    "parameters are those of the elderly Chinese resistant-hypertension target population."
  )
  reference <- paste(
    "Jia M, Xu Z, Qian F, Zhang L, Xue H, Zhu X, Xiang X, Lee SWH, He Q. (2026).",
    "Optimizing aprocitentan dosing in elderly Chinese patients with resistant hypertension:",
    "a PBPK/PD-circadian rhythm modeling study.",
    "Clinical Hypertension 32:e47.",
    "doi:10.5646/ch.2026.32.e47.",
    sep = " "
  )
  vignette <- "Jia_2026_aprocitentan"

  units <- list(
    time = "h",
    dosing = "n/a (no dosing; aprocitentan plasma concentration supplied as the covariate CEFFECT in ug/mL)",
    concentration = "mmHg (blood-pressure observations sbp and dbp)"
  )

  depends <- c("CEFFECT", "TCLOCK")

  covariateData <- list(
    CEFFECT = list(
      description = paste0(
        "Aprocitentan plasma concentration Cp(t), the direct-effect driver of the sigmoid Emax ",
        "blood-pressure effect. Jia 2026 generated this trajectory with its PK-Sim / MoBi ",
        "whole-body PBPK model (Methods, 'PBPK model development') and fed it to the direct-effect ",
        "PD model (equation 2). The user supplies the trajectory; set it to 0 for the drug-free ",
        "circadian baseline."
      ),
      units = "ug/mL",
      type = "continuous",
      source_name = "Cp(t)",
      notes = paste0(
        "Time-varying. Must be an aprocitentan PLASMA concentration in ug/mL, the same scale as ",
        "the ec50 parameters (0.65 ug/mL). Aprocitentan molecular weight is 546.20 g/mol (Table 1), ",
        "so 1 ug/mL = 1.830 umol/L. The PBPK layer is a proprietary PK-Sim / MoBi model and is not ",
        "ported here; pair with any aprocitentan PK model that can report a plasma concentration."
      )
    ),
    TCLOCK = list(
      description = paste0(
        "Wall-clock hour of day (0-24) at each observation, the argument of the triple-harmonic ",
        "circadian baseline function. Jia 2026 equation 3 evaluates the cosinor at the clock time ",
        "so the diurnal blood-pressure rhythm aligns with the time of day rather than with time ",
        "since dose."
      ),
      units = "h",
      type = "continuous",
      no_reference = paste(
        "Clock time sets the phase of a circadian cosine, which is periodic rather than a shift",
        "away from a reference level, so no value of the clock leaves the effect at one."
      ),
      source_name = "t",
      notes = paste0(
        "Time-varying per record. Because the baseline is a sum of cosines it is periodic with a ",
        "24-hour period, so TCLOCK need not be wrapped into [0, 24). The drug-dosing clock time ",
        "that the paper optimises (its midday 12:24 candidate) enters only through the CEFFECT ",
        "trajectory, which the user aligns to the same clock."
      )
    )
  )

  paper_specific_parameters <- c(
    "lamp12_dbp",
    "lamp12_sbp",
    "lamp24_dbp",
    "lamp24_sbp",
    "lamp8_dbp",
    "lamp8_sbp",
    "tacro12_dbp",
    "tacro12_sbp",
    "tacro24_dbp",
    "tacro24_sbp",
    "tacro8_dbp",
    "tacro8_sbp"
  )

  population <- list(
    species = "human",
    n_subjects = 760L,
    disease_state = paste0(
      "Hypertension (PD calibration) and resistant hypertension extrapolated to elderly Chinese ",
      "patients aged >= 65 years (target population); a mild-hepatic-impairment (Child-Pugh A) ",
      "subgroup is also simulated in the paper."
    ),
    dose_range = paste0(
      "Aprocitentan 5, 10, 25 and 50 mg once daily for 8 weeks (phase II dose-response, training) ",
      "and 12.5 and 25 mg once daily for 4 weeks (phase III PRECISION, validation)."
    ),
    notes = paste0(
      "The direct-effect sigmoid Emax parameters (Emax, EC50, gamma) were estimated against ",
      "ambulatory-blood-pressure-monitoring data from 6 cohorts (n = 760) in a phase II ",
      "dose-response study and the phase III PRECISION trial, with multiracial enrollment ",
      "(Jia 2026 'PK/PD-circadian rhythm model development'). The triple-harmonic circadian ",
      "baseline was fitted by bounded nonlinear least squares (minpack.lm::nlsLM) and, for the ",
      "elderly Chinese target population, its mesor, amplitude and phase parameters were adjusted ",
      "to reported 24-hour blood-pressure profiles of elderly Chinese hypertensive patients ",
      "(Jia 2026 'Extrapolation'); the drug-effect parameters were retained unchanged from the ",
      "reference model. All blood-pressure variability in Jia 2026's simulations enters through the ",
      "PBPK exposure layer (age physiology, UGT1A1 activity, hepatic impairment), which is not ",
      "ported to this PD-only file; the PD parameters themselves carry no reported IIV."
    )
  )

  ini({
    # =====================================================================
    # Jia 2026 Supplementary Table 4 ('Key input parameters of the PK/PD
    # model with circadian rhythm for SBP and DBP'). The circadian baseline
    # is Jia 2026 equation 3,
    #   Ecircadian(t) = E0 + sum_{i in 24,12,8} Ai * cos(2*pi/Ti*(t - phi_i)),
    # and the drug effect is the direct sigmoid Emax of equation 2,
    #   Edrug(t) = Emax * Cp^gamma / (EC50^gamma + Cp^gamma),
    # with Emax negative (a blood-pressure reduction). The final blood
    # pressure is E(t) = Ecircadian(t) + Edrug(t) (equation 4).
    #
    # All values are estimated (the cosinor by nlsLM, the Emax terms from
    # the phase II/III PD data); none is fixed except the residual SDs.
    # Amplitudes and EC50 are positive and are carried log-transformed;
    # the mesor E0 is positive and log-transformed. The phase shifts phi
    # are SIGNED (negative for several harmonics), so they are carried on
    # the natural scale as bare tacro<period> parameters, not log-scale.
    # Emax is negative, so it too is carried bare.
    # =====================================================================

    # ---- Systolic blood pressure: circadian baseline --------------------
    lrbase_sbp <- log(153.5)
    label("Systolic blood-pressure mesor E0 (mmHg)") # Suppl Table 4, SBP row 'E0' = 153.5 mmHg
    lamp24_sbp <- log(5.99581)
    label("Amplitude of the 24-hour SBP circadian harmonic (mmHg)") # Suppl Table 4, SBP row 'A24' = 5.99581
    tacro24_sbp <- -0.98409
    label("Phase shift of the 24-hour SBP circadian harmonic (h)") # Suppl Table 4, SBP row 'phi24' = -0.98409
    lamp12_sbp <- log(4.91449)
    label("Amplitude of the 12-hour SBP circadian harmonic (mmHg)") # Suppl Table 4, SBP row 'A12' = 4.91449
    tacro12_sbp <- 0.41563
    label("Phase shift of the 12-hour SBP circadian harmonic (h)") # Suppl Table 4, SBP row 'phi12' = 0.41563
    lamp8_sbp <- log(1.67922)
    label("Amplitude of the 8-hour SBP circadian harmonic (mmHg)") # Suppl Table 4, SBP row 'A8' = 1.67922
    tacro8_sbp <- -0.32084
    label("Phase shift of the 8-hour SBP circadian harmonic (h)") # Suppl Table 4, SBP row 'phi8' = -0.32084

    # ---- Systolic blood pressure: drug effect (sigmoid Emax) ------------
    emax_sbp <- -16
    label("Maximal aprocitentan effect on SBP; negative = reduction (mmHg)") # Suppl Table 4, SBP row 'Emax' = -16
    lec50_sbp <- log(0.65)
    label("Aprocitentan plasma concentration for half-maximal SBP effect (ug/mL)") # Suppl Table 4, SBP row 'EC50' = 0.65 ug/ml
    hill_sbp <- 1.95
    label("Hill coefficient of the aprocitentan SBP sigmoid (unitless)") # Suppl Table 4, SBP row 'gamma' = 1.95

    # ---- Diastolic blood pressure: circadian baseline ------------------
    lrbase_dbp <- log(87.1)
    label("Diastolic blood-pressure mesor E0 (mmHg)") # Suppl Table 4, DBP row 'E0' = 87.1 mmHg
    lamp24_dbp <- log(5.36985)
    label("Amplitude of the 24-hour DBP circadian harmonic (mmHg)") # Suppl Table 4, DBP row 'A24' = 5.36985
    tacro24_dbp <- -0.90017
    label("Phase shift of the 24-hour DBP circadian harmonic (h)") # Suppl Table 4, DBP row 'phi24' = -0.90017
    lamp12_dbp <- log(3.57907)
    label("Amplitude of the 12-hour DBP circadian harmonic (mmHg)") # Suppl Table 4, DBP row 'A12' = 3.57907
    tacro12_dbp <- 0.40711
    label("Phase shift of the 12-hour DBP circadian harmonic (h)") # Suppl Table 4, DBP row 'phi12' = 0.40711
    lamp8_dbp <- log(1.10617)
    label("Amplitude of the 8-hour DBP circadian harmonic (mmHg)") # Suppl Table 4, DBP row 'A8' = 1.10617
    tacro8_dbp <- -0.21315
    label("Phase shift of the 8-hour DBP circadian harmonic (h)") # Suppl Table 4, DBP row 'phi8' = -0.21315

    # ---- Diastolic blood pressure: drug effect (sigmoid Emax) ----------
    emax_dbp <- -11
    label("Maximal aprocitentan effect on DBP; negative = reduction (mmHg)") # Suppl Table 4, DBP row 'Emax' = -11
    lec50_dbp <- log(0.65)
    label("Aprocitentan plasma concentration for half-maximal DBP effect (ug/mL)") # Suppl Table 4, DBP row 'EC50' = 0.65 ug/ml
    hill_dbp <- 1.95
    label("Hill coefficient of the aprocitentan DBP sigmoid (unitless)") # Suppl Table 4, DBP row 'gamma' = 1.95

    # ---- Residual error -------------------------------------------------
    # Jia 2026 simulates deterministic typical-value blood-pressure
    # profiles and reports no integrated residual-error model (only the
    # cosinor least-squares RMSE: SBP 0.834 mmHg, DBP 0.771 mmHg), so the
    # additive residual SDs are held at zero.
    addSd_sbp <- fixed(0)
    label("Additive residual SD on SBP; not reported in Jia 2026 (mmHg)") # Results: circadian fit RMSE 0.834 mmHg only, no residual model
    addSd_dbp <- fixed(0)
    label("Additive residual SD on DBP; not reported in Jia 2026 (mmHg)") # Results: circadian fit RMSE 0.771 mmHg only, no residual model
  })

  model({
    # Back-transform the log-scale parameters.
    rbase_sbp <- exp(lrbase_sbp)
    amp24_sbp <- exp(lamp24_sbp)
    amp12_sbp <- exp(lamp12_sbp)
    amp8_sbp <- exp(lamp8_sbp)
    ec50_sbp <- exp(lec50_sbp)

    rbase_dbp <- exp(lrbase_dbp)
    amp24_dbp <- exp(lamp24_dbp)
    amp12_dbp <- exp(lamp12_dbp)
    amp8_dbp <- exp(lamp8_dbp)
    ec50_dbp <- exp(lec50_dbp)

    # Jia 2026 equation 3: triple-harmonic (24-, 12-, 8-hour) cosinor
    # baseline, evaluated at the wall-clock hour TCLOCK.
    ecirc_sbp <-
      rbase_sbp +
      amp24_sbp * cos(2 * pi / 24 * (TCLOCK - tacro24_sbp)) +
      amp12_sbp * cos(2 * pi / 12 * (TCLOCK - tacro12_sbp)) +
      amp8_sbp * cos(2 * pi / 8 * (TCLOCK - tacro8_sbp))
    ecirc_dbp <-
      rbase_dbp +
      amp24_dbp * cos(2 * pi / 24 * (TCLOCK - tacro24_dbp)) +
      amp12_dbp * cos(2 * pi / 12 * (TCLOCK - tacro12_dbp)) +
      amp8_dbp * cos(2 * pi / 8 * (TCLOCK - tacro8_dbp))

    # Jia 2026 equation 2: direct-effect sigmoid Emax of the aprocitentan
    # plasma concentration (CEFFECT). Emax is negative, so the drug lowers
    # blood pressure.
    edrug_sbp <- emax_sbp * CEFFECT^hill_sbp / (ec50_sbp^hill_sbp + CEFFECT^hill_sbp)
    edrug_dbp <- emax_dbp * CEFFECT^hill_dbp / (ec50_dbp^hill_dbp + CEFFECT^hill_dbp)

    # Jia 2026 equation 4: integrated blood pressure.
    sbp <- ecirc_sbp + edrug_sbp
    dbp <- ecirc_dbp + edrug_dbp

    sbp ~ add(addSd_sbp)
    dbp ~ add(addSd_dbp)
  })
}
