Galley_2022_melatonin <- function() {
  description <- paste(
    "Semiphysiological population pharmacokinetic model of oral melatonin",
    "with saturable first-pass hepatic extraction (Galley 2022, DAMSEL2),",
    "built on the Gordi 2005 well-stirred first-pass structure. Oral",
    "melatonin enters a gut depot and is absorbed into a 1 L liver",
    "compartment that exchanges with a central plasma compartment at the",
    "hepatic plasma flow QH = 0.63 L/h/kg of body weight. Intrinsic hepatic",
    "clearance saturates with liver melatonin concentration",
    "(CLint = CLint0 * Km / (Lmel + Km)); the well-stirred hepatic extraction",
    "ratio EH = CLint * fu / (QH + CLint * fu) then rises with dose, so",
    "melatonin disposition is markedly nonlinear. A capsule-versus-solution",
    "formulation covariate lowers relative bioavailability, slows absorption",
    "and adds an absorption lag for capsules, and a sepsis covariate lowers",
    "CLint0 to 30% of the healthy value. Pooled across healthy volunteers",
    "given gelatine capsules (DAMSEL1) and patients with sepsis given oral",
    "liquid (DAMSEL2). Only the melatonin plasma output is packaged; the",
    "6-OHMS metabolite sub-model is not reproduced because its metabolite",
    "distribution volume Vm is not reported (see vignette Errata)."
  )
  reference <- paste(
    "Galley HF, Allen L, Colin PJ, Galt SP, Webster NR. Dose assessment of",
    "melatonin in sepsis (DAMSEL2) study: Pharmacokinetics of two doses of",
    "oral melatonin in patients with sepsis. J Pineal Res. 2022;73(2):e12830.",
    "doi:10.1111/jpi.12830. PMID 36046952; PMCID PMC9787748.",
    "Structural model adapted from Gordi T, Xie R, Huong NV, Huong DX,",
    "Karlsson MO, Ashton M. A semi-physiological pharmacokinetic model for",
    "artemisinin in healthy subjects incorporating autoinduction of metabolism",
    "and saturable first-pass hepatic extraction. Br J Clin Pharmacol.",
    "2005;59(2):189-198. doi:10.1111/j.1365-2125.2004.02321.x."
  )
  vignette <- "Galley_2022_melatonin"
  units <- list(
    time = "min",
    dosing = "mg",
    concentration = "ng/mL"
  )
  dosing <- "depot"

  compartmentData <- list(
    depot = list(
      analyte = "melatonin",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    liver = list(
      analyte = "melatonin",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    ),
    central = list(
      analyte = "melatonin",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters only through the hepatic plasma flow QH = 0.63 L/h/kg * WT",
        "(Supporting Information assumption 2; converted to L/min in model).",
        "No reference weight; the raw WT is used directly."
      ),
      source_name = "weight (kg)"
    ),
    FORM_CAPSULE = list(
      description = "Formulation indicator: 1 = gelatine capsule, 0 = oral solution",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (oral solution; the DAMSEL2 liquid formulation)",
      notes = paste(
        "Comparator reference is the oral solution (FORM_CAPSULE = 0): relative",
        "bioavailability 100%, no absorption lag, ka = 0.11/min (Table 4, theta3).",
        "Capsules (FORM_CAPSULE = 1) carry relative bioavailability theta1 = 0.19,",
        "an absorption lag theta2 = 8.8 min, and ka = theta4 = 0.28/min.",
        "Formulation and subject group were confounded in the study (all sepsis",
        "patients received solution in DAMSEL2; all healthy volunteers received",
        "capsules in DAMSEL1) but the model separates the two covariates."
      ),
      source_name = "formulation (capsule or liquid)"
    ),
    DIS_SEPSIS = list(
      description = "Sepsis indicator: 1 = patient with sepsis, 0 = healthy volunteer",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (healthy volunteer; DAMSEL1 cohort)",
      notes = paste(
        "Time-fixed per subject. Multiplies the maximal intrinsic hepatic",
        "clearance CLint0 by theta6 = 0.30, so sepsis CLint0 is 30% of the",
        "healthy value (Table 4; text 'CLint in patients with sepsis was 30%",
        "of the CLint in the healthy subjects')."
      ),
      source_name = "subject group (healthy subjects or patients with sepsis)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 10L,
    n_studies = 2L,
    age_range = paste(
      "sepsis patients 45-83 years (DAMSEL2); healthy volunteers young adult",
      "males (DAMSEL1, Galley 2017)"
    ),
    weight_range = "not reported for the pooled analysis",
    sex_female_pct = 10,
    disease_state = paste(
      "DAMSEL2: 10 critically ill adults with sepsis due to community-acquired",
      "pneumonia (ICU/MHDU), 5 given 50 mg and 5 given 20 mg oral liquid",
      "melatonin as a single dose (9 male, 1 female); no hepatic dysfunction,",
      "no immunosuppression. Pooled with the DAMSEL1 healthy-volunteer cohort",
      "(all male) dosed with oral gelatine capsules."
    ),
    dose_range = paste(
      "DAMSEL2 single oral liquid doses of 20 or 50 mg; DAMSEL1 oral capsule",
      "doses up to 100 mg."
    ),
    regions = "United Kingdom (Aberdeen)",
    notes = paste(
      "Serum melatonin and urine/serum 6-OHMS sampled pre-dose and at 10,",
      "30 min, 1, 2, 6, 12 and 24 h. NONMEM 7.4, FOCE-I. Interindividual",
      "variability assumed log-normal; residual error additive on the log",
      "concentration scale. Only the melatonin plasma output is packaged",
      "here (see vignette Errata for the held-back 6-OHMS metabolite model)."
    )
  )

  ini({
    # -------------------------------------------------------------------
    # Structural model (Supporting Information Eqs 1-6; Table 4).
    # Time in minutes, amounts in mg, liver/plasma concentrations in mg/L,
    # melatonin plasma output converted to ng/mL. Reference state is the
    # oral solution (FORM_CAPSULE = 0) in a healthy volunteer (DIS_SEPSIS = 0).
    # -------------------------------------------------------------------
    lka <- log(0.11)
    label("Absorption rate constant ka, oral solution reference (1/min)") # Table 4: ka Solution = theta3 = 0.11/min (95% CI 0.051; 0.28)
    cov_form_capsule_ka <- log(0.28 / 0.11)
    label("Capsule effect on log ka (unitless)") # Table 4: ka Capsule = theta4 = 0.28/min (95% CI 0.10; 0.68)

    lclint <- log(11)
    label("Maximal intrinsic hepatic clearance CLint0, healthy reference (L/min)") # Table 4: CLint healthy = theta5 = 11 L/min (95% CI 8.9; 220)
    cov_dis_sepsis_clint <- log(0.30)
    label("Sepsis effect on log CLint0 (unitless)") # Table 4: CLint sepsis = theta5*theta6, theta6 = 0.30 (95% CI 0.13; 0.64)

    lkm <- log(1.3)
    label("Liver melatonin concentration at half-maximal CLint, Km (mg/L)") # Table 4: Km = 1.3 ug/mL (95% CI 0.53; 13)
    lvc <- log(42)
    label("Central (plasma) distribution volume Vp (L)") # Table 4: Vp = 42 L (95% CI 35; 48)

    ltlag <- log(8.8)
    label("Absorption lag time for capsules (min)") # Table 4: Lag-time Capsules = theta2 = 8.8 min (95% CI 8.4; 9.6)
    lfdepot <- fixed(log(1))
    label("Relative bioavailability, oral solution reference (fraction)") # Table 4: Frel Solution = 100% (fixed reference)
    cov_form_capsule_fdepot <- log(0.19)
    label("Capsule effect on log relative bioavailability (unitless)") # Table 4: Frel Capsules = theta1*100% = 19% (theta1 = 0.19, 95% CI 0.12; 0.31); Solution = 100%

    # Fixed physiological constants (Supporting Information assumptions).
    fu <- fixed(0.23)
    label("Fraction unbound of melatonin in plasma (fraction)") # SI assumption 4: fu = 0.23
    v_liver <- fixed(1)
    label("Liver volume Vl (L)") # SI assumption 2: liver volume Vl = 1 L

    # -------------------------------------------------------------------
    # Between-subject variability (log-normal; Table 4 CV% with
    # CV% = sqrt(omega^2)*100, so omega^2 = (CV/100)^2). The capsule-only
    # lag and relative-bioavailability variabilities apply only when
    # FORM_CAPSULE = 1 (solution lag = 0 and Frel = 1 are fixed).
    # -------------------------------------------------------------------
    etalka ~ 1.69 # Table 4: BSV ka CV = 130% (95% CI 88; 210); omega^2 = 1.30^2
    etalclint ~ 0.5184 # Table 4: BSV CLint CV = 72% (95% CI 51; 100); omega^2 = 0.72^2
    etaltlag ~ 0.007569 # Table 4: BSV Lag-time CV = 8.7% (95% CI 4.5; 16); omega^2 = 0.087^2
    etalfdepot ~ 0.4624 # Table 4: BSV Frel CV = 68% (95% CI 37; 120); omega^2 = 0.68^2

    # -------------------------------------------------------------------
    # Residual error: additive on the log concentration scale (Methods),
    # encoded as a log-normal error with SD on the log scale.
    # -------------------------------------------------------------------
    expSd <- 0.35
    label("Residual SD, additive on log melatonin concentration (unitless)") # Table 4: additive error melatonin SD = 0.35 (95% CI 0.29; 0.42), on log scale
  })

  model({
    # Hepatic plasma flow QH = 0.63 L/h/kg of body weight (SI assumption 2),
    # converted from L/h to L/min to match the per-minute rate constants.
    qh <- 0.63 * WT / 60

    # Individual parameters. Solution (FORM_CAPSULE = 0) is the reference for
    # ka, lag and relative bioavailability; healthy (DIS_SEPSIS = 0) for CLint0.
    ka <- exp(lka + cov_form_capsule_ka * FORM_CAPSULE + etalka)
    clint0 <- exp(lclint + cov_dis_sepsis_clint * DIS_SEPSIS + etalclint)
    km <- exp(lkm)
    vc <- exp(lvc)
    # Capsule-only lag and relative bioavailability. The outer FORM_CAPSULE
    # factor sets the solution lag to 0 and the solution relative
    # bioavailability to 1 (and removes their between-subject variability).
    lag_cap <- FORM_CAPSULE * exp(ltlag + etaltlag)
    frel <- exp(lfdepot + (cov_form_capsule_fdepot + etalfdepot) * FORM_CAPSULE)

    # Liver and plasma melatonin concentrations (mg/L); Vl = v_liver = 1 L.
    lmel <- liver / v_liver
    cmel <- central / vc

    # Saturable intrinsic clearance and well-stirred hepatic extraction
    # (SI Eqs 1-3). FH is the fraction of liver melatonin escaping extraction.
    clint <- clint0 * km / (lmel + km)
    eh <- clint * fu / (qh + clint * fu)
    fh <- 1 - eh

    # Semiphysiological first-pass ODEs (SI Eqs 4-6), written in amounts:
    #   gut absorption into liver; liver exchanges with plasma at QH and
    #   loses the extracted fraction; plasma receives FH * liver outflow.
    d/dt(depot) <- -ka * depot
    d/dt(liver) <- ka * depot + qh * (cmel - lmel)
    d/dt(central) <- qh * (fh * lmel - cmel)

    alag(depot) <- lag_cap
    f(depot) <- frel

    # Melatonin serum concentration (mg/L -> ng/mL).
    Cc <- cmel * 1000
    Cc ~ lnorm(expSd)
  })
}
