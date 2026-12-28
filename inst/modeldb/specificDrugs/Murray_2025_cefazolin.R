Murray_2025_cefazolin <- function() {
  description <- paste(
    "One-compartment population PK model for unbound (free) plasma cefazolin",
    "following intravenous and subcutaneous infusion in non-critically ill adult",
    "inpatients (Murray 2025; 15 male patients, self-controlled IV-then-SC",
    "cross-over, 167 unbound plasma concentrations). Doses are expressed as",
    "cefazolin base (2 g cefazolin sodium = 1908 mg cefazolin base). Subcutaneous",
    "infusion enters a depot with bioavailability 0.744 and first-order absorption",
    "(ka 0.759 1/h for BMI < 30 kg/m^2, reduced by 59.8% to 0.305 1/h for",
    "BMI >= 30 kg/m^2, increasing mean absorption time 1/ka 2.5-fold). Clearance",
    "scales linearly with Cockcroft-Gault creatinine clearance (19.6 L/h per",
    "100 mL/min, no separate weight term); central volume scales linearly with",
    "total body weight (48.7 L per 70 kg).",
    sep = " "
  )
  reference <- paste(
    "Murray F, Yoo O, Brophy-Williams S, Rawlins M, Wallis SC, Roberts JA,",
    "Raby E, Salman S, Manning L. Safety, tolerability and pharmacokinetics of",
    "subcutaneous cefazolin as an alternative to intravenous administration.",
    "J Antimicrob Chemother. 2025;80(2):347-353.",
    "doi:10.1093/jac/dkae397. PMID 39671325; PMC11787891.",
    sep = " "
  )
  vignette <- "Murray_2025_cefazolin"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")
  dosing <- c("depot", "central")

  # Unbound (free) cefazolin concentrations in plasma were isolated by
  # ultracentrifugation at 37 C (Centrifree) and quantified by UPLC-MS/MS
  # (LOQ 1.0 mg/L; Methods, 'PK samples'). The popPK model was fitted directly
  # to unbound plasma concentrations (Methods, 'Population PK modelling').
  # Doses were converted from cefazolin sodium to cefazolin base (2 g cefazolin
  # sodium = 1.908 g = 1908 mg cefazolin base).
  compartmentData <- list(
    depot = list(
      analyte = "cefazolin",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "cefazolin",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list(
    CRCL = list(
      description = "Creatinine clearance by the Cockcroft-Gault equation (raw, not BSA-normalized)",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Calculated with the Cockcroft-Gault equation from baseline serum",
        "creatinine on the day of dosing: (140 - age in years) x (WT in kg) x",
        "CF / (Cr in umol/L), where CF = 1.23 for males and 1.04 for females",
        "(Results, 'PK modelling'). Raw mL/min, NOT normalized to 1.73 m^2 --",
        "the register's CRCL entry documents this Cockcroft-Gault alias.",
        "Enters clearance as the through-origin linear ratio CRCL / 100",
        "(Results: 'CL (L/h) = 19.6 x (CLCR/100)'). Body weight does NOT",
        "additionally scale clearance in the final model because Cockcroft-Gault",
        "already incorporates weight. Cohort median 98 mL/min (IQR 66-153).",
        sep = " "
      ),
      source_name = "CLCR"
    ),
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Allometric scaling was added a priori with fixed exponents of 0.75 on",
        "CL and 1 on V (Methods; Results, 'PK modelling'). After adding CRCL on",
        "CL, weight was removed from CL to avoid overestimation (since",
        "Cockcroft-Gault CLCR incorporates WT), while linear weight scaling",
        "WT / 70 was retained on central volume Vc (Table 1 unit '(L) 70 kg-1').",
        "Cohort median 96 kg (IQR 90-115).",
        sep = " "
      ),
      source_name = "WT"
    ),
    BMI = list(
      description = "Body mass index at baseline",
      units = "kg/m^2",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Dichotomized at 30 kg/m^2 in model() as (BMI >= 30) on SC absorption",
        "rate constant Ka (Results, 'PK modelling': 'The inclusion of BMI as a",
        "dichotomous variable (with 30 kg/m^2 as a cut-off) to Ka further",
        "improved the model. A BMI of >=30 kg/m^2 increased absorption time",
        "(1/Ka) by 2.5 times from the SC tissue compared with participants with",
        "a BMI of <30 kg/m^2'). Table 1 reports KaSC,BMI = 59.8% (reduction in",
        "Ka, giving 1 / (1 - 0.598) = 2.49-fold longer absorption time).",
        "Tested on F1 and not retained. Cohort median 29.7 kg/m^2 (IQR",
        "27.1-35.6); 6 of 15 (40%) had BMI >= 30 kg/m^2.",
        sep = " "
      ),
      source_name = "BMI"
    )
  )

  covariatesDataExcluded <- list(
    CREAT = list(
      description = "Serum creatinine at baseline",
      units = "umol/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Tested directly on CL during forward inclusion (Methods) and not",
        "retained in favour of Cockcroft-Gault CLCR. Cohort median 75 umol/L",
        "(IQR 58-122).",
        sep = " "
      ),
      source_name = "Cr"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 15L,
    n_studies = 1L,
    n_observations = 167L,
    age_range = "Median 62 years (IQR 51-75); adults >= 18 years (Results, 'Baseline characteristics').",
    weight_range = "Median 96 kg (IQR 90-115); BMI median 29.7 kg/m^2 (IQR 27.1-35.6), 6/15 (40%) with BMI >= 30 kg/m^2 (Results).",
    sex_female_pct = 0,
    disease_state = paste(
      "Clinically stable (not requiring ICU/HDU admission and no medical",
      "emergency team call in the preceding 24 h) adult male inpatients",
      "established on IV cefazolin: 14 treated for diabetes-related foot",
      "infections and 1 for Staphylococcus aureus infective endocarditis",
      "(Results, 'Baseline characteristics').",
      sep = " "
    ),
    renal_function = "Cockcroft-Gault creatinine clearance median 98 mL/min (IQR 66-153); serum creatinine median 75 umol/L (IQR 58-122) (Results).",
    dose_range = paste(
      "Established IV cefazolin (1 or 2 g; 12/15 on 2 g q8h, 2/15 on q12h,",
      "1/15 on q6h), followed by a single matching SC infusion diluted in 50 mL",
      "normal saline delivered into the lower anterior abdominal wall via",
      "gravity feed over ~30 min (22-gauge catheter) plus 10-20 mL saline flush",
      "over 5-10 min. Two participants received incomplete SC doses (1.4 g and",
      "1.8 g). Doses converted to cefazolin base for modelling (2 g cefazolin",
      "sodium = 1.908 g = 1908 mg cefazolin base).",
      sep = " "
    ),
    regions = "Australia (Fiona Stanley Hospital, Western Australia)",
    sampling = "Venous plasma collected pre-dose and at 0.5, 1, 2, 4, and 8 h (6 h instead of 8 h for q6h; additional 12 h for q12h) after both IV and SC doses. 175 samples collected; 167 unbound cefazolin concentrations analysed (6 BLQ < 1.0 mg/L and 3 insufficient volume excluded; UPLC-MS/MS, precision and accuracy < 5%).",
    notes = "Prospective self-controlled cross-over trial (ACTRN12623000577617). Fitted to unbound plasma cefazolin concentrations in NONMEM 7.5.1 (FOCE-I) with PsN/Pirana; covariate selection by forward inclusion (P < 0.05) and backward elimination (P < 0.01); bootstrap evaluation in Table 1."
  )

  ini({
    lcl <- log(19.6)
    label("Unbound clearance at CRCL = 100 mL/min (L/h)")
    # Table 1 'CLCLCR (L.h-1)' = 19.6 (RSE 8%, bootstrap 19.6 [17.0-22.7]); Results 'CL (L/h) = 19.6 x (CLCR/100)'.

    lvc <- log(48.7)
    label("Unbound central volume at WT = 70 kg (L)")
    # Table 1 'Vc, (L) 70 kg-1' = 48.7 (RSE 7%, bootstrap 48.6 [43.1-55.0]).

    lfdepot <- log(0.744)
    label("Absolute subcutaneous bioavailability (fraction)")
    # Table 1 'FSC' = 0.744 (RSE 7%, bootstrap 0.742 [0.667-0.817]); Discussion 'Bioavailability was 0.744'.

    lka <- log(0.759)
    label("Subcutaneous absorption rate constant for BMI < 30 kg/m^2 (1/h)")
    # Table 1 'KaSC (h-1)' = 0.759 (RSE 18%, bootstrap 0.782 [0.628-1.105]).

    cov_bmi_ka <- -0.598
    label("Fractional change in SC absorption rate constant for BMI >= 30 kg/m^2 (fraction)")
    # Table 1 'KaSC,BMI (%)' = 59.8 (RSE 16%, bootstrap 61.9 [50.4-79.2]); Results: BMI >= 30 increases 1/Ka by 2.5x (1 / (1 - 0.598) = 2.49).

    cov_crcl_cl <- fixed(1)
    label("Exponent on (CRCL / 100) for CL (unitless)")
    # Results 'CL (L/h) = 19.6 x (CLCR/100)': linear through-origin scaling, no exponent estimated.

    cov_wt_vc <- fixed(1)
    label("Allometric exponent on (WT / 70) for Vc (unitless)")
    # Methods/Results: a priori allometric exponent 1 on V; Table 1 'Vc, (L) 70 kg-1'.

    # Table 1 footnote: 'IIV and residual error are presented as 100% x sqrt(variability estimate)',
    # so omega^2 = (value / 100)^2.
    etalcl ~ 0.084681 # Table 1 IIV 'CLCLCR' = 29.1% (shrinkage 3%, RSE 15%) -> 0.291^2
    etalvc ~ 0.044944 # Table 1 IIV 'Vc' = 21.2% (shrinkage 12%, RSE 20%) -> 0.212^2
    etalfdepot ~ 0.026896 # Table 1 IIV 'FSC' = 16.4% (shrinkage 24%, RSE 50%) -> 0.164^2
    etalka ~ 0.116964 # Table 1 IIV 'KaSC' = 34.2% (shrinkage 19%, RSE 37%) -> 0.342^2

    propSd <- 0.158
    label("Proportional residual error (fraction)")
    # Table 1 'Prop (%)' = 15.8 (shrinkage 15%, RSE 1%, bootstrap 15.7 [13.1-17.9]).
  })

  model({
    # Reference values printed in Results / Table 1.
    crcl_ref <- 100 # mL/min
    wt_ref <- 70 # kg
    bmi_cutoff <- 30 # kg/m^2

    # CL = 19.6 x (CRCL / 100); no separate WT term (CLCR incorporates WT).
    cl <- exp(lcl + etalcl) * (CRCL / crcl_ref)^cov_crcl_cl
    # Vc = 48.7 x (WT / 70)
    vc <- exp(lvc + etalvc) * (WT / wt_ref)^cov_wt_vc
    # F_SC = 0.744 with IIV
    fdepot <- exp(lfdepot + etalfdepot)
    # Ka_SC = 0.759 for BMI < 30; reduced by 59.8% (1/Ka increased 2.5x) for BMI >= 30.
    ka <- exp(lka + etalka) * (1 + cov_bmi_ka * (BMI >= bmi_cutoff))

    kel <- cl / vc

    # SC infusion enters depot; IV infusion enters central directly.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    f(depot) <- fdepot

    # Unbound (free) plasma cefazolin concentration (mg/L).
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
