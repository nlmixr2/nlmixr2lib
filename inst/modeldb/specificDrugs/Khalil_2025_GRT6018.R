Khalil_2025_GRT6018 <- function() {
  description <- paste(
    "Preclinical + human (mouse, rat, monkey/NHP, dog; human FIH projection).",
    "Two-compartment population PK model with first-order oral absorption and linear",
    "elimination for GRT6018 (a selective nociceptin/orphanin FQ peptide [NOP] receptor",
    "agonist, BCS Class I), fitted jointly across four preclinical species (91 animals,",
    "11 studies, IV and PO dosing) with body-weight allometric scaling",
    "(TVPAR * WT^exponent, reference weight 1 kg) on CL/Q (exponent 0.75), Vc/Vp",
    "(exponent 1), and ka (estimated exponent -0.183), and species-specific oral",
    "bioavailability selected by mutually exclusive SPECIES_* indicators with human",
    "(assumed pre-trial FIH bioavailability 35%) as the reference species.",
    "PAGE 33 (2025) Abstr 11500 by Khalil, Lindauer, and Pasikanti.",
    sep = " "
  )
  reference <- "Khalil F, Lindauer K, Pasikanti K. Allometric and Population pharmacokinetic Modeling for Human Dose Prediction in a First-in-Human Trial: A Case Study with Retrospective Evaluation. PAGE 33 (2025) Abstr 11500 [www.page-meeting.org/?abstract=11500]."
  vignette <- "Khalil_2025_GRT6018"
  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "ng/mL"
  )
  dosing <- c("depot", "central")

  compartmentData <- list(
    depot = list(
      analyte = "GRT6018",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "GRT6018",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "GRT6018",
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
        "Drives allometric scaling of CL, Q, Vc, Vp, and ka via TVPAR * WT^exponent",
        "(Poster Table 2 footnote; exponents 0.75 for CL/Q, 1 for Vc/Vp, and -0.183 for ka).",
        "Because TVPAR values are anchored at WT = 1 kg, WT enters directly without division",
        "by a heavier reference weight. Preclinical individual body weights are not tabulated;",
        "human clinical trial simulations (CTS) used a reference body weight of 60 kg.",
        sep = " "
      ),
      source_name = "WT"
    ),
    SPECIES_DOG = list(
      description = "Dog species indicator, 1 = dog, 0 = another species in the model",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (human, the reference species when all SPECIES_* indicators are 0)",
      notes = paste(
        "Selects the dog oral bioavailability estimate (F Dog = 0.104, Poster Table 2).",
        "Mutually exclusive with SPECIES_MACAQUE, SPECIES_MOUSE, and SPECIES_RAT; all four",
        "equal to 0 selects the human FIH projection (assumed pre-trial F = 0.35).",
        sep = " "
      ),
      source_name = "Species"
    ),
    SPECIES_MACAQUE = list(
      description = "Non-human primate (monkey) species indicator, 1 = monkey/NHP, 0 = another species in the model",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (human, the reference species when all SPECIES_* indicators are 0)",
      notes = paste(
        "Selects the non-human primate oral bioavailability estimate (F NHP = 0.0267,",
        "Poster Table 2). The source labels this group 'Monkey' (Table 1) and 'NHP'",
        "(non-human primate, Table 2) without naming the macaque species; mapped onto the",
        "canonical NHP indicator SPECIES_MACAQUE. Mutually exclusive with the other",
        "SPECIES_* indicators.",
        sep = " "
      ),
      source_name = "Species"
    ),
    SPECIES_MOUSE = list(
      description = "Mouse species indicator, 1 = mouse, 0 = another species in the model",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (human, the reference species when all SPECIES_* indicators are 0)",
      notes = paste(
        "Selects the mouse oral bioavailability value (F Mouse = 0.766, fixed in Poster",
        "Table 2). Mutually exclusive with the other SPECIES_* indicators.",
        sep = " "
      ),
      source_name = "Species"
    ),
    SPECIES_RAT = list(
      description = "Rat species indicator, 1 = rat, 0 = another species in the model",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (human, the reference species when all SPECIES_* indicators are 0)",
      notes = paste(
        "Selects the rat oral bioavailability estimate (F Rat = 0.301, Poster Table 2).",
        "Mutually exclusive with the other SPECIES_* indicators.",
        sep = " "
      ),
      source_name = "Species"
    )
  )

  population <- list(
    species = "mouse + rat + monkey (NHP) + dog (preclinical fit); human (FIH CTS projection, reference species)",
    n_subjects = 91L,
    n_studies = 11L,
    weight_range = "Preclinical weights not tabulated; human FIH CTS reference weight = 60 kg",
    disease_state = "Healthy preclinical animals (mouse n=18, rat n=49, monkey n=6, dog n=18) for model estimation; healthy volunteers in the FIH SAD/MAD retrospective evaluation",
    dose_range = paste(
      "Preclinical IV/PO single or multiple doses: mouse 1-10 mg/kg, rat 1-30 mg/kg,",
      "monkey 0.2-2 mg/kg, dog 0.2-35 mg/kg (Poster Table 1).",
      "Human FIH oral doses: SAD 1, 3, 9, 20, 45, 65, 90, 150 mg; MAD 40, 80, 150 mg",
      "(Poster Table 3; Q12H profile over 360-372 h in Poster Figure 4).",
      sep = " "
    ),
    notes = paste(
      "Model parameters were estimated in NONMEM 7.4 / PsN 3.6.2 from 91 animals across",
      "11 preclinical studies (Poster Table 1: 18 mice, 49 rats, 6 monkeys, 18 dogs).",
      "Human FIH clinical trial simulations (CTS) extrapolated the preclinical model to",
      "a 60 kg reference human with an assumed oral bioavailability of 35% (adjusted to",
      "45% at interim evaluation; Poster Methods, Figures 3-5, Table 3).",
      sep = " "
    )
  )

  ini({
    # Structural PK parameters at 1 kg body weight (Poster Table 2, Fixed Effects)
    lcl <- log(1.4);   label("Systemic clearance at 1 kg body weight (L/h)")                    # Poster Table 2: CL = 1.4 L/h (RSE 9.9%, 95% CI 1.13-1.67)
    lvc <- log(2.3);   label("Central volume of distribution at 1 kg body weight (L)")          # Poster Table 2: Vc = 2.3 L (RSE 8.4%, 95% CI 1.92-2.68)
    lka <- log(4.33);  label("First-order oral absorption rate constant at 1 kg body weight (1/h)") # Poster Table 2: KA = 4.33 1/h (RSE 30.7%, 95% CI 1.72-6.94)
    lq  <- log(0.175); label("Inter-compartmental clearance at 1 kg body weight (L/h)")         # Poster Table 2: Q = 0.175 L/h (RSE 16.4%, 95% CI 0.12-0.23)
    lvp <- log(0.765); label("Peripheral volume of distribution at 1 kg body weight (L)")       # Poster Table 2: Vp = 0.765 L (RSE 11.3%, 95% CI 0.6-0.94)

    # Allometric exponents on body weight: TVPAR * WT^exponent (Poster Table 2 and footnote)
    cov_wt_cl <- fixed(0.75); label("Allometric exponent of WT on CL and Q (unitless)")           # Poster Table 2 footnote and Results: exponent for CL/Q is 0.75 FIXED
    cov_wt_vc <- fixed(1);    label("Allometric exponent of WT on Vc and Vp (unitless)")          # Poster Table 2 footnote and Results: exponent for V2/V3 (Vc/Vp) is 1 FIXED
    cov_wt_ka <- -0.183;      label("Allometric exponent of WT on KA (unitless)")                 # Poster Table 2: expKA = -0.183 (RSE 53.3%, 95% CI -0.37 to 0.008)

    # Species-specific oral bioavailability (Poster Table 2 and Methods)
    lfdepot         <- fixed(log(0.35));  label("Oral bioavailability, human; assumed pre-trial FIH value (fraction)") # Abstract/Poster Methods: assumed human oral F = 35% (interim adjusted to 45%)
    lfdepot_dog     <- log(0.104);        label("Oral bioavailability, dog (fraction)")         # Poster Table 2: F Dog = 0.104 (RSE 16.3%, 95% CI 0.07-0.14)
    lfdepot_macaque <- log(0.0267);       label("Oral bioavailability, monkey/NHP (fraction)")  # Poster Table 2: F NHP = 0.0267 (RSE 30.3%, 95% CI 0.01-0.04)
    lfdepot_mouse   <- fixed(log(0.766)); label("Oral bioavailability, mouse (fraction)")       # Poster Table 2: F Mouse = 0.766 FIXED
    lfdepot_rat     <- log(0.301);        label("Oral bioavailability, rat (fraction)")         # Poster Table 2: F Rat = 0.301 (RSE 15.2%, 95% CI 0.21-0.39)

    # Inter-individual variability variances (Poster Table 2, Random effects IIV)
    etalcl     ~ 0.359  # Poster Table 2: omega^2_CL = 0.359 (RSE 21.9%, shrinkage 4.2%)
    etalvc     ~ 0.0837 # Poster Table 2: omega^2_V2 = 0.0837 (RSE 63.6%, shrinkage 41.3%)
    etalka     ~ 0.663  # Poster Table 2: omega^2_KA = 0.663 (RSE 65.5%, shrinkage 43.9%)
    etalfdepot ~ 0.147  # Poster Table 2: omega^2_F1 = 0.147 (RSE 56.2%, shrinkage 57%)

    # Residual error (Poster Table 2, Residual Error; sigma = standard deviation)
    propSd <- 0.239; label("Proportional residual error SD (fraction)") # Poster Table 2: sigma_prop = 0.239 (RSE 7.7%, shrinkage 13%)
  })

  model({
    # 1. Species selection (mutually exclusive indicators; all 0 = human reference)
    isDog     <- SPECIES_DOG
    isMacaque <- SPECIES_MACAQUE
    isMouse   <- SPECIES_MOUSE
    isRat     <- SPECIES_RAT
    isHuman   <- 1 - isDog - isMacaque - isMouse - isRat

    fdepot_typ <-
      isDog     * exp(lfdepot_dog) +
      isMacaque * exp(lfdepot_macaque) +
      isMouse   * exp(lfdepot_mouse) +
      isRat     * exp(lfdepot_rat) +
      isHuman   * exp(lfdepot)

    # 2. Individual PK parameters with allometric scaling: TVPAR * WT^exponent
    cl     <- exp(lcl + etalcl) * WT^cov_wt_cl
    vc     <- exp(lvc + etalvc) * WT^cov_wt_vc
    q      <- exp(lq)           * WT^cov_wt_cl
    vp     <- exp(lvp)          * WT^cov_wt_vc
    ka     <- exp(lka + etalka) * WT^cov_wt_ka
    fdepot <- fdepot_typ * exp(etalfdepot)

    # 3. Micro-constants
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # 4. Two-compartment ODE system with first-order oral absorption
    d/dt(depot)       <- -ka * depot
    d/dt(central)     <-  ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <-  k12 * central - k21 * peripheral1

    # 5. Oral bioavailability
    f(depot) <- fdepot

    # 6. Observation (central in mg, vc in L -> mg/L * 1000 = ng/mL) and residual error
    Cc <- central / vc * 1000
    Cc ~ prop(propSd)
  })
}
