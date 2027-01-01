Kim_2014_baclofen_rat <- function() {
  description <- paste(
    "Preclinical (rat). Two-compartment population PK model with first-order",
    "oral absorption and cumulative urinary excretion for baclofen in male",
    "Sprague-Dawley rats pretreated orally for 7 days with distilled water",
    "(control), Oyaksungisan (OY), or Achyranthes bidentata radix (AB)",
    "extract (Kim 2014). Systemic disposition parameters (K12, K21, non-renal",
    "Kel, renal Kel_urine, Vc) are shared across arms, while oral",
    "bioavailability (F) and absorption rate constant (Ka) and their",
    "between-subject variabilities are estimated separately per pretreatment",
    "arm."
  )
  reference <- paste(
    "Kim TH, Park GY, Shin S, Kwon DR, Seo WS, Shin JC, Choi JH, Joo SH,",
    "Weon KY, Min BS, Baek KM, Upadhyay M, Zhao BT, Woo MH, Kwon SH, Shin BS.",
    "Pharmacokinetic alteration of baclofen by multiple oral administration",
    "of herbal medicines in rats.",
    "Evid Based Complement Alternat Med. 2014;2014:402126.",
    "doi:10.1155/2014/402126."
  )
  vignette <- "Kim_2014_baclofen_rat"
  units <- list(time = "h", dosing = "ug/kg", concentration = "ng/mL")
  dosing <- "depot"

  paper_specific_parameters <- c(
    "lfdepot_oyaksungisan",
    "lfdepot_achyranthes",
    "lka_oyaksungisan",
    "lka_achyranthes"
  )

  covariateData <- list(
    CONMED_OYAKSUNGISAN = list(
      description = "Oyaksungisan 7-day oral pretreatment indicator (1 = Oyaksungisan 500 mg/head/day, 0 = otherwise)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (distilled water control when CONMED_ACHYRANTHES = 0)",
      notes = paste(
        "Mutually exclusive with CONMED_ACHYRANTHES. When 1, selects the",
        "Oyaksungisan-arm oral bioavailability (F_OY) and absorption rate",
        "constant (Ka,OY) along with their arm-specific BSV terms (Methods 2.6,",
        "Table 2)."
      ),
      source_name = "OY pretreatment group (Methods 2.3, 2.6; Table 2)"
    ),
    CONMED_ACHYRANTHES = list(
      description = "Achyranthes bidentata radix extract 7-day oral pretreatment indicator (1 = AB extract 130 mg/head/day, 0 = otherwise)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (distilled water control when CONMED_OYAKSUNGISAN = 0)",
      notes = paste(
        "Mutually exclusive with CONMED_OYAKSUNGISAN. When 1, selects the",
        "Achyranthes bidentata-arm oral bioavailability (F_AB) and absorption",
        "rate constant (Ka,AB) along with their arm-specific BSV terms",
        "(Methods 2.6, Table 2)."
      ),
      source_name = "AB extract pretreatment group (Methods 2.3, 2.6; Table 2)"
    )
  )

  compartmentData <- list(
    depot = list(
      analyte = "baclofen",
      units = "ug/kg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "baclofen",
      units = "ug/kg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "baclofen",
      units = "ug/kg",
      specimen = "tissue",
      verified = TRUE
    ),
    urine = list(
      analyte = "baclofen",
      units = "ug/kg",
      specimen = "urine",
      verified = TRUE
    )
  )

  population <- list(
    species = "rat (Sprague-Dawley)",
    n_subjects = 15L,
    n_studies = 1L,
    age_range = "8-9 weeks",
    weight_range = "280-300 g",
    sex_female_pct = 0,
    disease_state = "healthy",
    dose_range = paste(
      "baclofen 1 mg/kg (1000 ug/kg) single oral gavage (0.5 mg/mL in",
      "distilled water) administered 10 min after the 7th daily oral dose of",
      "distilled water (control, n = 6), Oyaksungisan (500 mg/head/day,",
      "n = 4), or Achyranthes bidentata radix extract (130 mg/head/day,",
      "n = 5)"
    ),
    regions = "South Korea (Catholic University of Daegu)",
    notes = paste(
      "Male Sprague-Dawley rats fasted 12 h prior to baclofen dosing.",
      "Jugular venous blood (400 uL) sampled at 5, 15, 30 min and 1, 2, 4,",
      "8, 12, 24 h post-dose; cumulative urine collected over 24 h.",
      "Baclofen quantified by LC/MS/MS (linear range 0.25-500 ng/mL in",
      "plasma, 2-5000 ng/mL in urine). Fitted simultaneously in S-ADAPT 1.57",
      "(MC-PEM) via SADAPT-TRAN (Methods 2.3-2.6, Tables 1-2)."
    )
  )

  ini({
    # Systemic disposition parameters shared across all pretreatment arms (Table 2)
    lk12 <- log(0.803)
    label("Central-to-peripheral distribution rate constant K12 (1/h)") # Table 2, K12 = 0.803 hr^-1 (RSE 12.3%)
    lk21 <- log(0.965)
    label("Peripheral-to-central distribution rate constant K21 (1/h)") # Table 2, K21 = 0.965 hr^-1 (RSE 6.2%)
    lkel_nonrenal <- log(0.839)
    label("Non-renal elimination rate constant Kel (1/h)") # Table 2, Kel = 0.839 hr^-1 (RSE 11.2%)
    lkel_renal <- log(0.190)
    label("Urinary elimination rate constant Kel,urine (1/h)") # Table 2, Kel,urine = 0.190 hr^-1 (RSE 12.3%)
    lvc <- log(0.448)
    label("Central volume of distribution Vc (L/kg)") # Table 2, Vc = 0.448 L/kg (RSE 0.9%)

    # Arm-specific oral absorption parameters (Table 2)
    lfdepot <- log(0.867)
    label("Oral bioavailability in distilled-water control group F_control (fraction)") # Table 2, F_control = 86.7% (RSE 13.9%)
    lfdepot_oyaksungisan <- log(0.788)
    label("Oral bioavailability in Oyaksungisan-pretreated group F_OY (fraction)") # Table 2, F_OY = 78.8% (RSE 14.4%)
    lfdepot_achyranthes <- log(0.895)
    label("Oral bioavailability in Achyranthes bidentata-pretreated group F_AB (fraction)") # Table 2, F_AB = 89.5% (RSE 2%)
    lka <- log(1.28)
    label("First-order absorption rate constant in distilled-water control group Ka,control (1/h)") # Table 2, Ka,control = 1.28 hr^-1 (RSE 23.1%)
    lka_oyaksungisan <- log(0.523)
    label("First-order absorption rate constant in Oyaksungisan-pretreated group Ka,OY (1/h)") # Table 2, Ka,OY = 0.523 hr^-1 (RSE 14.0%)
    lka_achyranthes <- log(1.74)
    label("First-order absorption rate constant in Achyranthes bidentata-pretreated group Ka,AB (1/h)") # Table 2, Ka,AB = 1.74 hr^-1 (RSE 7.6%)

    # Between-subject variability (Table 2, CV converted to log-normal variance via log(1 + CV^2))
    etalk12 ~ log(1 + 0.102^2) # Table 2, K12 BSV 10.2% CV (RSE 349%)
    etalk21 ~ log(1 + 0.045^2) # Table 2, K21 BSV 4.5% CV (RSE 340%)
    etalkel_nonrenal ~ log(1 + 0.185^2) # Table 2, Kel BSV 18.5% CV (RSE 42%)
    etalkel_renal ~ log(1 + 0.066^2) # Table 2, Kel,urine BSV 6.6% CV (RSE 418%)
    etalvc ~ log(1 + 0.013^2) # Table 2, Vc BSV 1.3% CV (RSE 699%)
    etalfdepot ~ log(1 + 0.072^2) # Table 2, F_control BSV 7.2% CV (RSE 342%)
    etalfdepot_oyaksungisan ~ log(1 + 0.038^2) # Table 2, F_OY BSV 3.8% CV (RSE 690%)
    etalfdepot_achyranthes ~ log(1 + 0.011^2) # Table 2, F_AB BSV 1.1% CV (RSE 350%)
    etalka ~ log(1 + 0.558^2) # Table 2, Ka,control BSV 55.8% CV (RSE 95%)
    etalka_oyaksungisan ~ log(1 + 0.161^2) # Table 2, Ka,OY BSV 16.1% CV (RSE 135%)
    etalka_achyranthes ~ log(1 + 0.122^2) # Table 2, Ka,AB BSV 12.2% CV (RSE 317%)

    # Residual error (Methods 2.6 specifies additive + proportional error; magnitudes not reported in Table 2)
    propSd <- fixed(0)
    label("Proportional residual error on plasma Cc; magnitude not published (fraction)") # Methods 2.6; estimate not published
    addSd <- fixed(0)
    label("Additive residual error on plasma Cc; magnitude not published (ng/mL)") # Methods 2.6; estimate not published
    propSd_Aurine <- fixed(0)
    label("Proportional residual error on cumulative urinary excretion Aurine; magnitude not published (fraction)") # Methods 2.6 and Figure 4; estimate not published
    addSd_Aurine <- fixed(0)
    label("Additive residual error on cumulative urinary excretion Aurine; magnitude not published (ug/kg)") # Methods 2.6 and Figure 4; estimate not published
  })

  model({
    # 1. Pretreatment arm selector (control = neither herbal pretreatment)
    arm_ctrl <- 1 - CONMED_OYAKSUNGISAN - CONMED_ACHYRANTHES

    # 2. Individual PK parameters
    k12 <- exp(lk12 + etalk12)
    k21 <- exp(lk21 + etalk21)
    kel_nonrenal <- exp(lkel_nonrenal + etalkel_nonrenal)
    kel_renal <- exp(lkel_renal + etalkel_renal)
    vc <- exp(lvc + etalvc)

    fdepot_ctrl <- exp(lfdepot + etalfdepot)
    fdepot_oy <- exp(lfdepot_oyaksungisan + etalfdepot_oyaksungisan)
    fdepot_ab <- exp(lfdepot_achyranthes + etalfdepot_achyranthes)
    fdepot <- arm_ctrl * fdepot_ctrl +
      CONMED_OYAKSUNGISAN * fdepot_oy +
      CONMED_ACHYRANTHES * fdepot_ab

    ka_ctrl <- exp(lka + etalka)
    ka_oy <- exp(lka_oyaksungisan + etalka_oyaksungisan)
    ka_ab <- exp(lka_achyranthes + etalka_achyranthes)
    ka <- arm_ctrl * ka_ctrl +
      CONMED_OYAKSUNGISAN * ka_oy +
      CONMED_ACHYRANTHES * ka_ab

    # 3. ODE system (Equations 1-4, Figure 3)
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot -
      (k12 + kel_renal + kel_nonrenal) * central +
      k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(urine) <- kel_renal * central

    # 4. Oral bioavailability (Methods 2.6, S-ADAPT BOLUSF)
    f(depot) <- fdepot

    # 5. Observations and residual error
    # central (ug/kg) / vc (L/kg) = ug/L = ng/mL
    Cc <- central / vc
    Aurine <- urine
    Cc ~ add(addSd) + prop(propSd)
    Aurine ~ add(addSd_Aurine) + prop(propSd_Aurine)
  })
}
