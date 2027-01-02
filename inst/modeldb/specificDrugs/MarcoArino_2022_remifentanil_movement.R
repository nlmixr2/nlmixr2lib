MarcoArino_2022_remifentanil_movement <- function() {
  description <- "Semi-mechanistic first-order Markov ordered-categorical PD model of reflex movement response (grades 0-3) to a standardized 60 mA, 5 s tetanic noxious stimulus in the presence of remifentanil during propofol-remifentanil general anesthesia in adult women undergoing gynecological surgery (Marco-Arino 2022). Predicted plasma remifentanil concentrations from the Minto target-controlled-infusion model enter directly as a time-varying covariate (no PK compartments) and inhibit tetanic-stimulus activation of a single latent nociceptor turnover state (nociceptor_activation, baseline 1). The excess activation (nociceptor_activation - 1) shifts the cumulative logits of transitioning out of grade 0 (proportional odds across grades 0-3) and the stay-versus-return-to-0 logits from active movement grades 1, 2, and 3, conditioned on the previous second's observed grade (PDV). No interindividual variability was retained."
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
    concentration = "(no concentration output; movement_grade is an ordinal reflex movement grade 0-3 and p0-p3 are the conditional Markov transition probabilities)"
  )

  covariateData <- list(
    CP_REMIFENTANIL_NGML = list(
      description = "Predicted plasma remifentanil concentration at the record time",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-varying; 0 before remifentanil administration (Stimulus 1). Marco-Arino 2022 used the plasma concentration predicted every second by the Minto remifentanil PK model running on the Fresenius Kabi Base Primea target-controlled infusion system (Methods, Study protocol); plasma concentrations were not assayed.",
      source_name = "CpREMI"
    ),
    STIM_TETANIC_NORM = list(
      description = "Normalized intensity of the applied electrical tetanic noxious stimulus",
      units = "(unitless)",
      type = "continuous",
      notes = paste(
        "Time-varying step input: 1 during the 5 s, 60 mA tetanic stimulus applied to the volar forearm and 0 otherwise (Equations 2 and 9; Supplementary material 3). Scaled to 0.8 (wound closure) or 1.2 (laryngoscopy/intubation) in the paper's clinical applicability simulations.",
        "Reference: 0 (no stimulation); 1 (standard 60 mA, 5 s forearm tetanic stimulus).",
        sep = " "
      ),
      source_name = "STIM"
    ),
    PDV = list(
      description = "Reflex movement grade recorded at the immediately preceding second (first-order Markov state)",
      units = "(count)",
      type = "count",
      notes = paste(
        "Discrete ordinal movement grade (0 = none, 1 = one limb, 2 = two or three limbs, 3 = whole body) observed 1 s earlier (source column PDV in SM 3, PSDV in SM 4). Selects proportional-odds transitions from grade 0 versus stay-at-k or return-to-0 transitions from grades k = 1, 2, 3. In sequential simulation, PDV must be updated at each 1 s step from the previously simulated movement grade; see the vignette.",
        "Reference: 0 (absence of movement at the preceding second).",
        sep = " "
      ),
      source_name = "PDV"
    )
  )

  covariatesDataExcluded <- list(
    CP_PROPOFOL_UGML = list(
      description = "Predicted plasma propofol concentration from the Schnider TCI model",
      units = "ug/mL",
      type = "continuous",
      notes = "Investigated on nociceptor activation; did not significantly contribute to antinociception (Results, Reflex movement).",
      source_name = "CpPROPO"
    ),
    AGE = list(
      description = "Subject age",
      units = "year",
      type = "continuous",
      notes = "Reported in Table 1 (median 45, range 27-85 years); not retained in the movement model.",
      source_name = "Age"
    ),
    HT = list(
      description = "Body height at baseline",
      units = "cm",
      type = "continuous",
      notes = "Reported in Table 1 (median 160, range 140-173 cm); not retained in the movement model.",
      source_name = "Height"
    ),
    WT = list(
      description = "Body weight at baseline",
      units = "kg",
      type = "continuous",
      notes = "Reported in Table 1 (median 64, range 38-93 kg); not retained in the movement model.",
      source_name = "Weight"
    ),
    LBM = list(
      description = "Lean body mass at baseline",
      units = "kg",
      type = "continuous",
      notes = "Reported in Table 1 (median 44, range 31-58 kg); not retained in the movement model.",
      source_name = "Lean body mass"
    ),
    BSA = list(
      description = "Body surface area at baseline",
      units = "m^2",
      type = "continuous",
      notes = "Reported in Table 1 (median 1.65, range 1.26-2.04 m^2); not retained in the movement model.",
      source_name = "Body surface area"
    )
  )

  compartmentData <- list(
    nociceptor_activation = list(
      analyte = "activated nociceptors",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    )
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
    notes = "Table 1 demographics. 1092 movement observations under propofol alone (Stimulus 1) and 2816 under propofol plus remifentanil (Stimuli 2-4) used for model development; Stimulus 5 held out for internal validation (Methods). Movement scored every 1 s from video recordings on a 4-level scale (0 = none, 1 = one limb, 2 = two or three limbs, 3 = whole body) and analyzed in NONMEM 7.4 using the Laplacian estimation method. Addition of IIV on the logit was not significant (p > 0.05; SM 3 $OMEGA 0 FIX)."
  )

  paper_specific_compartments <- c("nociceptor_activation", "movement_grade")

  ini({
    # ---- Nociceptor activation turnover and remifentanil inhibition (Table 2; SM 3) ----
    lkout_nociceptor_activation <- log(0.437)
    label("First-order nociceptor activation turnover rate constant, KS = KD (1/s)") # Table 2, KS = 0.437 s^-1 (RSE 13.9%)
    lemax_stim <- log(6.63)
    label("Fractional stimulation of nociceptor activation by 60 mA tetanic stimulus, theta_ES (unitless)") # Table 2, theta_ES = 6.63 (RSE 8.2%)
    lec50 <- log(0.617)
    label("Predicted plasma remifentanil concentration halving stimulus effect on nociceptor activation, C50 (ng/mL)") # Table 2, C50 = 0.617 ng/mL (RSE 23.3%)

    # ---- Baseline Markov cumulative logits, sign-flipped to logit P(Y <= m | PDV) ----
    # Table 2 and SM 3 parameterize logit P(Y >= m | PDV = 0) and logit P(Y = k | PDV = k).
    # Following the library proportional-odds convention logit P(Y <= m), all six logit
    # parameters are sign-flipped so logite0_pdv0 = -theta_1, logitstep1_pdv0 = -theta_2,
    # logitstep2_pdv0 = -theta_3, and logite0_pdv<k> = -theta_<k>,<k> for k = 1, 2, 3.
    logite0_pdv0 <- 4.90
    label("Baseline logit P(grade <= 0 | PDV = 0), sign-flipped -theta_1 (unitless)") # Table 2, theta_1 = -4.90 (RSE 4.0%), sign-flipped
    logitstep1_pdv0 <- 0.754
    label("Cumulative logit increment from grade <= 0 to grade <= 1 given PDV = 0, sign-flipped -theta_2 (unitless)") # Table 2, theta_2 = -0.754 (RSE 11.2%), sign-flipped
    logitstep2_pdv0 <- 0.978
    label("Cumulative logit increment from grade <= 1 to grade <= 2 given PDV = 0, sign-flipped -theta_3 (unitless)") # Table 2, theta_3 = -0.978 (RSE 17.1%), sign-flipped
    logite0_pdv1 <- -1.76
    label("Baseline logit P(grade = 0 | PDV = 1), sign-flipped -theta_1,1 (unitless)") # Table 2, theta_1,1 = 1.76 (RSE 13.1%), sign-flipped
    logite0_pdv2 <- -1.93
    label("Baseline logit P(grade = 0 | PDV = 2), sign-flipped -theta_2,2 (unitless)") # Table 2, theta_2,2 = 1.93 (RSE 16.2%), sign-flipped
    logite0_pdv3 <- -2.43
    label("Baseline logit P(grade = 0 | PDV = 3), sign-flipped -theta_3,3 (unitless)") # Table 2, theta_3,3 = 2.43 (RSE 16.7%), sign-flipped
  })

  model({
    # Structural parameters (SM 3 $PK)
    kout_nociceptor_activation <- exp(lkout_nociceptor_activation)
    emax_stim <- exp(lemax_stim)
    ec50 <- exp(lec50)

    # Initial condition and ODE for latent nociceptor activation (Fig. 2b; SM 3 $DES)
    nociceptor_activation(0) <- 1
    d/dt(nociceptor_activation) <- kout_nociceptor_activation *
      (1 + emax_stim * STIM_TETANIC_NORM / (1 + CP_REMIFENTANIL_NGML / ec50)) -
      kout_nociceptor_activation * nociceptor_activation

    # Excess nociceptor activation driving movement logits (SM 3 $ERROR NOCIP = A(1) - 1)
    nocip <- nociceptor_activation - 1

    # Conditional transition probabilities from PDV = 0 (proportional odds, Equations 5-7, SM 3)
    # logit P(Y <= m | PDV = 0) = -logit P(Y >= m + 1 | PDV = 0)
    pcum0_0 <- expit(logite0_pdv0 - nocip)
    pcum1_0 <- expit(logite0_pdv0 + logitstep1_pdv0 - nocip)
    pcum2_0 <- expit(logite0_pdv0 + logitstep1_pdv0 + logitstep2_pdv0 - nocip)
    p0_from0 <- pcum0_0
    p1_from0 <- pcum1_0 - pcum0_0
    p2_from0 <- pcum2_0 - pcum1_0
    p3_from0 <- 1 - pcum2_0

    # Conditional transition probabilities from PDV = 1, 2, 3 (stay at k or return to 0, SM 3)
    p0_from1 <- expit(logite0_pdv1 - nocip)
    p1_from1 <- 1 - p0_from1
    p0_from2 <- expit(logite0_pdv2 - nocip)
    p2_from2 <- 1 - p0_from2
    p0_from3 <- expit(logite0_pdv3 - nocip)
    p3_from3 <- 1 - p0_from3

    # Select row of the Markov transition matrix according to previous movement grade PDV
    is_pdv0 <- 1 * (PDV == 0)
    is_pdv1 <- 1 * (PDV == 1)
    is_pdv2 <- 1 * (PDV == 2)
    is_pdv3 <- 1 * (PDV == 3)

    p0 <- is_pdv0 * p0_from0 + is_pdv1 * p0_from1 + is_pdv2 * p0_from2 + is_pdv3 * p0_from3
    p1 <- is_pdv0 * p1_from0 + is_pdv1 * p1_from1
    p2 <- is_pdv0 * p2_from0 + is_pdv2 * p2_from2
    p3 <- is_pdv0 * p3_from0 + is_pdv3 * p3_from3

    # rxode2 ordinal endpoint: simulated category k in 1..4 corresponds to movement grade k - 1 in 0..3
    movement_grade ~ c(p0, p1, p2)
  })
}
