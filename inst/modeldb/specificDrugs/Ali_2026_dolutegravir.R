Ali_2026_dolutegravir <- function() {
  description <- paste(
    "One-compartment population PK model for oral dolutegravir in plasma and",
    "lumbar cerebrospinal fluid (CSF) in South African adults living with HIV",
    "on dolutegravir 50 mg once-daily antiretroviral therapy, a predominantly",
    "female and overweight or obese cohort (CONNECT study, Ali 2026).",
    "First-order absorption with a lag time (ka 2.24 1/h and lag 0.263 h, both",
    "fixed to Zhang 2015) and linear elimination; CL/F (1.38 L/h) and V/F",
    "(30.8 L) carry fixed allometric weight scaling (exponents 0.75 and 1,",
    "70 kg reference), and current smokers have 62.5% higher CL/F. CSF is a",
    "Sheiner-style effect compartment holding a concentration, equilibrating",
    "with plasma at ke0 0.38 1/h (half-life 1.82 h) toward a CSF-to-plasma",
    "pseudo-partition coefficient of 0.00146. Between-subject variability on",
    "CL/F only; proportional residual error on plasma and combined",
    "proportional plus fixed additive (20% of the CSF LLOQ) error on CSF."
  )
  reference <- paste(
    "Ali MW, Nightingale S, Kellermann T, Joska J, Winston A, Khoo S,",
    "Standing JF, Decloedt EH, Abulfathi AA (2026).",
    "Population Pharmacokinetics of Dolutegravir in Plasma and",
    "Cerebrospinal Fluid in Adults Living With HIV.",
    "CPT Pharmacometrics Syst Pharmacol 15(10):e70345.",
    "doi:10.1002/psp4.70345"
  )
  vignette <- "Ali_2026_dolutegravir"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  # The `csf` state holds a concentration, not an amount: the CSF control
  # stream (Data S1) integrates DADT(3) = KE0_CSF*(PPC_CSF*C2 - A(3)) and
  # reads the CSF prediction as CE_CSF = A(3), so its units are mg/L.
  compartmentData <- list(
    depot = list(
      analyte = "dolutegravir",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "dolutegravir",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    csf = list(
      analyte = "dolutegravir",
      units = "mg/L",
      specimen = "CSF",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Fixed allometric scaling of CL/F (exponent 0.75) and V/F",
        "(exponent 1) against a 70 kg reference (Table 2 footnote; Data S1",
        "plasma control stream 'TVCL = THETA(1)*(WT/70)**0.75*CLSMOKER',",
        "'TVV = THETA(2)*(WT/70)'). Cohort weight 84.4 +/- 21.5 kg, range",
        "40-148 kg (Table 1)."
      ),
      source_name = "WT"
    ),
    SMOKE = list(
      description = "Current-smoker indicator (1 = current smoker, 0 = non-smoker)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (non-smoker)",
      notes = paste(
        "Source column SMOKER is coded 1 = smoker, 2 = non-smoker (Data S1",
        "plasma control stream 'IF(SMOKER.EQ.2) CLSMOKER = 1 ; NONSMOKER' /",
        "'IF(SMOKER.EQ.1) CLSMOKER = (1 + THETA(7)) ;SMOKER'), so",
        "SMOKE = 1 when SMOKER == 1 and SMOKE = 0 when SMOKER == 2. 22 of 121",
        "participants (18.2%) were current smokers (Table 1)."
      ),
      source_name = "SMOKER"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Tested on CL/F and V/F but not retained in the final model (Methods 'Model Development'; Results 'Population Pharmacokinetic Modeling')."
    ),
    SEXF = list(
      description = "Female sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      notes = "Tested on CL/F and V/F but not retained in the final model (Methods 'Model Development'; Results 'Population Pharmacokinetic Modeling')."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 121L,
    n_studies = 1L,
    age_range = "25-57 years (mean 41.3 +/- 7.4)",
    weight_range = "40-148 kg (mean 84.4 +/- 21.5; median 83, IQR 70-96)",
    bmi = "32.2 +/- 8.7 kg/m^2; 60.3% obese (BMI >= 30), 18.2% overweight, 19.0% normal, 2.5% underweight",
    sex_female_pct = 78.5,
    smoker_pct = 18.2,
    race_ethnicity = "African (Black South African adults); not tabulated further",
    disease_state = paste(
      "Antiretroviral therapy-experienced adults living with HIV, switched",
      "from efavirenz 600 mg-based to dolutegravir 50 mg-based ART as part",
      "of national integrase-inhibitor roll-out; PK sampled 12 months after",
      "the switch (steady state). No participant received a known",
      "dolutegravir-interacting co-medication."
    ),
    dose_range = "Dolutegravir 50 mg orally once daily",
    regions = "South Africa (Gugulethu Community Health Centre, Cape Town)",
    notes = paste(
      "CONNECT study (Ali 2026 Methods 'Study Population'; Table 1). One",
      "plasma and one lumbar CSF sample per participant at the 12-month",
      "visit, median plasma sampling time 2.5 h post-dose. 121 participants",
      "contributed plasma (9/121 = 7.4% BLQ, LLOQ 23.4 ng/mL) and 98",
      "contributed CSF, of which 76 (77.6%) were BLQ (LLOQ 1.95 ng/mL), so",
      "22 quantifiable CSF concentrations informed the CSF parameters. BLQ",
      "data were discarded (M1). Fitted in NONMEM 7.5 (FOCEI) sequentially:",
      "plasma model first, then the CSF parameters with the individual",
      "plasma empirical Bayes estimates fixed."
    )
  )

  ini({
    # Final estimates: Ali 2026 Table 2, cross-checked against the Data S1
    # control streams, whose $THETA blocks carry the final values.
    lka <- fixed(log(2.24))
    label("First-order absorption rate constant (1/h)") # Table 2 Ka 2.24 'Fixed to literature value' (Zhang 2015); Data S1 THETA(3) '(0, 2.24) FIX'
    ltlag <- fixed(log(0.263))
    label("Absorption lag time (h)") # Table 2 Tlag 0.263 'Fixed to literature value' (Zhang 2015); Data S1 THETA(4) '(0, 0.263) FIX'
    lcl <- log(1.38)
    label("Apparent oral clearance CL/F for a 70 kg non-smoker (L/h)") # Table 2 CL/F 1.38 L/h (RSE 8.3%, 95% CI 1.157-1.603); Data S1 THETA(1)
    lvc <- log(30.8)
    label("Apparent volume of distribution V/F for a 70 kg adult (L)") # Table 2 V/F 30.8 L (RSE 15.7%, 95% CI 21.314-40.286); Data S1 THETA(2)

    cov_wt_cl <- fixed(0.75)
    label("Allometric exponent of body weight on CL/F (unitless)") # Table 2 footnote 'CL/F = TVCL x (WT/70)*0.75'; Data S1 '(WT/70)**0.75' (literal)
    cov_wt_vc <- fixed(1)
    label("Allometric exponent of body weight on V/F (unitless)") # Table 2 footnote 'V/F = TVV x (WT/70)*1.0'; Data S1 'TVV = THETA(2)*(WT/70)'
    cov_smoke_cl <- 0.625
    label("Fractional increase in CL/F for current smokers (unitless)") # Table 2 Smoking 0.625 (RSE 47.2%, 95% CI 0.047-1.203), footnote 'Smokers 62.5% higher clearance'; Data S1 THETA(7)

    # CSF effect compartment (second, sequential step)
    lke0 <- log(0.38)
    label("Plasma-to-CSF equilibration rate constant ke0 (1/h)") # Table 2 KE0 0.38 1/h (RSE 30.8%, 95% CI 0.151-0.609), half-life 1.82 h; Data S1 CSF THETA(4)
    lkp_csf <- log(0.00146)
    label("CSF-to-plasma pseudo-partition coefficient PPC (unitless)") # Data S1 CSF THETA(3) 0.00146; Table 2 prints 0.0015 rounded (RSE 7.8%, 95% CI 0.00124-0.00168, midpoint 0.00146)

    # IIV. Data S1 plasma $OMEGA: '0.151 ; CL', with V and KA '0 FIX'; the
    # CSF $OMEGA blocks for PPC and KE0 are both '0 FIX'. Only CL/F carries
    # a random effect; the zero-variance etas are omitted.
    etalcl ~ 0.151 # Table 2 'BSV CL 0.151 (38.9)' variance; sqrt(0.151) = 0.389 (shrinkage 41.9%)

    # Residual error. Both control streams use $SIGMA 1 FIX with the error
    # SDs carried by THETAs, so the THETAs are the SDs. Table 2 prints the
    # squares as 'Estimates' and the SDs as '(CV%)'; the 95% CIs are on
    # the SD scale.
    propSd <- 0.457
    label("Proportional residual SD, plasma (fraction)") # Data S1 plasma THETA(5) 0.457; Table 2 'Proportional error (plasma) 0.206 (45.7)' (0.457^2 = 0.209), CI 0.387-0.527; Table 4 'b1 0.457'
    propSd_Ccsf <- 0.127
    label("Proportional residual SD, CSF (fraction)") # Data S1 CSF THETA(5) 0.127; Table 2 'Proportional error (CSF) 0.016 (12.7)' (0.127^2 = 0.0161); Table 4 'b2 0.126'
    addSd_Ccsf <- fixed(0.00039)
    label("Additive residual SD, CSF; 20% of the CSF LLOQ (mg/L)") # Data S1 CSF $ERROR 'ADD_CSF = THETA(6)+(CENS_THR_T*0.2)' with THETA(6) '(0) FIX' and LLOQ_T = 0.00195 mg/L: 0.2 * 0.00195 = 0.00039
  })

  model({
    # Individual parameters (Data S1 plasma $PK)
    ka <- exp(lka)
    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl * (1 + cov_smoke_cl * SMOKE)
    vc <- exp(lvc) * (WT / 70)^cov_wt_vc
    kel <- cl / vc
    ke0 <- exp(lke0)
    kp_csf <- exp(lkp_csf)

    # ODE system (Data S1 CSF $DES)
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central
    Cc <- central / vc
    # The CSF state is the CSF concentration (mg/L), CE_CSF = A(3).
    d/dt(csf) <- ke0 * (kp_csf * Cc - csf)

    alag(depot) <- exp(ltlag)

    Ccsf <- csf
    Cc ~ prop(propSd)
    Ccsf ~ add(addSd_Ccsf) + prop(propSd_Ccsf)
  })
}
