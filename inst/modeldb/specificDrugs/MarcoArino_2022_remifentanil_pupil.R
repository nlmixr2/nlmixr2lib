MarcoArino_2022_remifentanil_pupil <- function() {
  description <- "Semi-mechanistic indirect-response PD model of pupillary reflex dilation (PRD) in response to a standardized 60 mA, 5 s tetanic noxious stimulus in the presence of remifentanil during propofol-remifentanil general anesthesia in adult women undergoing gynecological surgery (Marco-Arino 2022). Predicted plasma remifentanil concentrations from the Minto target-controlled-infusion model enter directly as a time-varying covariate (no PK compartments): plasma remifentanil inhibits tetanic-stimulus activation of a latent nociceptor turnover state (nociceptor_activation, baseline 1), while remifentanil equilibrating into an effect compartment accelerates nociceptor deactivation subject to a lower pupil-diameter gating threshold (thres_pupil_diameter). Activated nociceptors drive a second turnover compartment for pupil diameter (pupil_diameter, mm), observed on the log scale with additive residual error."
  reference <- paste(
    "Marco-Arino N, Vide S, Agusti M, Chen A, Jaramillo S, Irurzun-Arana I,",
    "Pacheco A, Gonzalez C, Jensen EW, Capsi-Morales P, Valencia JF,",
    "Troconiz IF, Gambus PL, Larson MD.",
    "Semimechanistic models to relate noxious stimulation, movement, and",
    "pupillary dilation responses in the presence of opioids.",
    "CPT Pharmacometrics Syst Pharmacol. 2022;11(5):581-593.",
    "doi:10.1002/psp4.12729.",
    sep = " "
  )
  vignette <- "MarcoArino_2022_remifentanil"
  units <- list(
    time = "s",
    dosing = "none (PD-only model; remifentanil exposure enters as the CP_REMIFENTANIL_NGML covariate)",
    concentration = "mm (pupil_diameter), ng/mL (effect)"
  )

  covariateData <- list(
    CP_REMIFENTANIL_NGML = list(
      description = "Predicted plasma remifentanil concentration at the record time",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-varying; 0 before remifentanil administration (Stimulus 1). Marco-Arino 2022 used the plasma concentration predicted every second by the Minto remifentanil PK model running on the Fresenius Kabi Base Primea target-controlled infusion system (Methods, Study protocol); plasma concentrations were not assayed. Enters directly into the hyperbolic inhibition of stimulus-driven nociceptor activation and drives the remifentanil effect compartment.",
      source_name = "CpREMI"
    ),
    STIM_TETANIC_NORM = list(
      description = "Normalized intensity of the applied electrical tetanic noxious stimulus",
      units = "(unitless)",
      type = "continuous",
      notes = paste(
        "Time-varying step input: 1 during the 5 s, 60 mA tetanic stimulus applied to the volar forearm and 0 otherwise (Equations 2 and 9; Supplementary material 2). Scaled to 0.8 (wound closure) or 1.2 (laryngoscopy/intubation) in the paper's clinical applicability simulations.",
        "Reference: 0 (no stimulation); 1 (standard 60 mA, 5 s forearm tetanic stimulus).",
        sep = " "
      ),
      source_name = "STIM"
    )
  )

  covariatesDataExcluded <- list(
    CP_PROPOFOL_UGML = list(
      description = "Predicted plasma propofol concentration from the Schnider TCI model",
      units = "ug/mL",
      type = "continuous",
      notes = "Investigated on nociceptor activation and pupil turnover; did not significantly modify model processes (p > 0.05; Results, SM 1 Figure 2).",
      source_name = "CpPROPO"
    ),
    AGE = list(
      description = "Subject age",
      units = "year",
      type = "continuous",
      notes = "Reported in Table 1 (median 45, range 27-85 years). No tendencies detected between individual parameter estimates and patient characteristics; no formal covariate model built (Results).",
      source_name = "Age"
    ),
    HT = list(
      description = "Body height at baseline",
      units = "cm",
      type = "continuous",
      notes = "Reported in Table 1 (median 160, range 140-173 cm). No tendencies detected against individual parameter estimates (Results).",
      source_name = "Height"
    ),
    WT = list(
      description = "Body weight at baseline",
      units = "kg",
      type = "continuous",
      notes = "Reported in Table 1 (median 64, range 38-93 kg). No tendencies detected against individual parameter estimates (Results).",
      source_name = "Weight"
    ),
    LBM = list(
      description = "Lean body mass at baseline",
      units = "kg",
      type = "continuous",
      notes = "Reported in Table 1 (median 44, range 31-58 kg). No tendencies detected against individual parameter estimates (Results).",
      source_name = "Lean body mass"
    ),
    BSA = list(
      description = "Body surface area at baseline",
      units = "m^2",
      type = "continuous",
      notes = "Reported in Table 1 (median 1.65, range 1.26-2.04 m^2). No tendencies detected against individual parameter estimates (Results).",
      source_name = "Body surface area"
    )
  )

  compartmentData <- list(
    effect = list(analyte = "remifentanil", units = "ng/mL", specimen = "not applicable", verified = TRUE),
    nociceptor_activation = list(
      analyte = "activated nociceptors",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    pupil_diameter = list(analyte = "pupil diameter", units = "mm", specimen = "not applicable", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 78L,
    n_studies = 1L,
    age_range = "27-85 years",
    age_median = "45 years",
    weight_range = "38-93 kg",
    weight_median = "64 kg",
    height_range = "140-173 cm (median 160 cm)",
    lbm_range = "31-58 kg (median 44 kg)",
    bsa_range = "1.26-2.04 m^2 (median 1.65 m^2)",
    sex_female_pct = 100,
    disease_state = "Adult female patients scheduled for gynecologic surgery under general anesthesia; excluded prior eye surgery, ophthalmologic disease beyond refraction errors, drugs affecting pupil size/reflex, and BMI > 35 kg/m^2",
    dose_range = "Propofol TCI (Schnider Ce 5-11 ug/mL at induction, BIS 45-60 maintenance, 1 ug/mL post-surgery) and remifentanil TCI (Minto Ce 0.5-6 ng/mL during stimuli 2-3, 0 ng/mL target post-surgery); 60 mA, 5 s forearm tetanic electrical stimuli",
    regions = "Spain (Hospital Clinic de Barcelona)",
    notes = "Table 1 demographics. 1082 pupil observations under propofol alone (Stimulus 1) and 2775 under propofol plus remifentanil (Stimuli 2-4) used for model development; Stimulus 5 held out for internal validation (Methods). Pupil diameter recorded at 67 Hz for 13 s per stimulus (2 s pre-stimulus, 5 s tetanus, 6 s post-stimulus) and analyzed at 1 s intervals in NONMEM 7.4 FOCE-I."
  )

  paper_specific_compartments <- c("nociceptor_activation")

  ini({
    # ---- Nociceptor activation and pupil turnover (Table 2; SM 2) ----
    lkout_nociceptor_activation <- log(0.0726)
    label("First-order nociceptor activation turnover rate constant, KS = KD (1/s)") # Table 2, KS = 0.0726 s^-1 (RSE 19.6%)
    lrbase_pupil_diameter <- log(3.80)
    label("Baseline pupil diameter before remifentanil and stimulation, PDiam0 (mm)") # Table 2, PDiam0 = 3.80 mm (RSE 3.3%)
    lkout_pupil_diameter <- log(0.531)
    label("First-order pupil diameter dissipation rate constant, KP,D (1/s)") # Table 2, KP,D = 0.531 s^-1 (RSE 13.9%)
    lemax_stim <- log(1.54)
    label("Fractional stimulation of nociceptor activation by 60 mA tetanic stimulus, theta_ES (unitless)") # Table 2, theta_ES = 1.54 (RSE 11.0%)

    # ---- Remifentanil antinociceptive and miotic effects (Table 2; SM 2) ----
    lec50 <- log(1.15)
    label("Predicted plasma remifentanil concentration halving stimulus effect on nociceptor activation, C50 (ng/mL)") # Table 2, C50 = 1.15 ng/mL (RSE 14.0%)
    lslope <- log(1.50)
    label("Linear slope of effect-site remifentanil stimulation of nociceptor deactivation, theta_remi (mL/ng)") # Table 2, theta_remi = 1.50 mL/ng (RSE 12.9%)
    lke0 <- log(0.00324)
    label("Effect-site equilibration rate constant for remifentanil, ke0 (1/s)") # Table 2, ke0 = 0.00324 s^-1 (RSE 8.0%)
    lthres_pupil_diameter <- log(1.41)
    label("Lower pupil diameter threshold gating effect-site remifentanil miosis, theta_Limit (mm)") # Table 2, theta_Limit = 1.41 mm (RSE 6.1%)

    # ---- Interindividual variability (Table 2; SM 2; omega^2 = log(1 + CV^2)) ----
    # Correlated block on PDiam0 (CV 24.6% -> var 0.058756) and theta_ES (CV 49.6% -> var 0.219951);
    # Cov = -0.0574 (RSE 18.7%; implied correlation r = -0.505, text reports -0.51).
    etalrbase_pupil_diameter + etalemax_stim ~ c(0.058756, -0.0574, 0.219951) # Table 2, IIV PDiam0 = 24.6%, IIV theta_ES = 49.6%, Cov = -0.0574
    etalkout_pupil_diameter ~ 0.259233 # Table 2, IIV KP,D = 54.4% CV -> log(1 + 0.544^2) = 0.259233
    etalslope ~ 0.269367 # Table 2, IIV theta_remi = 55.6% CV -> log(1 + 0.556^2) = 0.269367

    # ---- Residual error (Table 2; SM 2: Y = LOG(DiamPupil) + THETA(1) * EPS(1)) ----
    expSd <- 0.0990
    label("Log-scale additive residual error SD on pupil diameter (unitless)") # Table 2, Residual error = 9.90% (RSE 6.6%); SM 2 additive error on log(PDiam)
  })

  model({
    # Individual parameters (SM 2 $PK)
    kout_nociceptor_activation <- exp(lkout_nociceptor_activation)
    rbase_pupil_diameter <- exp(lrbase_pupil_diameter + etalrbase_pupil_diameter)
    kout_pupil_diameter <- exp(lkout_pupil_diameter + etalkout_pupil_diameter)
    kin_pupil_diameter <- rbase_pupil_diameter * kout_pupil_diameter
    emax_stim <- exp(lemax_stim + etalemax_stim)
    ec50 <- exp(lec50)
    slope <- exp(lslope + etalslope)
    ke0 <- exp(lke0)
    thres_pupil_diameter <- exp(lthres_pupil_diameter)

    # Initial conditions (Fig. 2a; SM 2 $PK A_0(1..3))
    effect(0) <- 0
    nociceptor_activation(0) <- 1
    pupil_diameter(0) <- rbase_pupil_diameter

    # Lower-limit gating term (SM 2 $DES: LM = 0 if pupil_diameter <= thres_pupil_diameter)
    lm <- 0
    if (pupil_diameter > thres_pupil_diameter) {
      lm <- (pupil_diameter - thres_pupil_diameter) / pupil_diameter
    }

    # ODE system (Equations 3, 4, 9; Fig. 2a; SM 2 $DES; KS = KD = kout_nociceptor_activation)
    d/dt(effect) <- ke0 * (CP_REMIFENTANIL_NGML - effect)
    d/dt(nociceptor_activation) <- kout_nociceptor_activation *
      (1 + emax_stim * STIM_TETANIC_NORM / (1 + CP_REMIFENTANIL_NGML / ec50)) -
      kout_nociceptor_activation * nociceptor_activation * (1 + lm * effect * slope)
    d/dt(pupil_diameter) <- kin_pupil_diameter * nociceptor_activation -
      kout_pupil_diameter * pupil_diameter

    # Log-scale additive residual error (SM 2 $ERROR)
    pupil_diameter ~ lnorm(expSd)
  })
}
