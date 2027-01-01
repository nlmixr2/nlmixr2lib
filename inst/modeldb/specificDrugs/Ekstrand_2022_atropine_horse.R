Ekstrand_2022_atropine_horse <- function() {
  description <- paste(
    "Preclinical (horse). Three-compartment population PK and direct-response",
    "inhibitory Imax PD model for atropine plasma concentrations and",
    "electrointestinography (EIG) total power in the cecum and right dorsal",
    "colon of healthy Standardbred horses (n = 8) after 30-min intravenous",
    "infusions of 7.5 or 10 ug/kg atropine (Ekstrand 2022). Disposition",
    "parameters are published per kg body weight (L/kg and L/h/kg), so doses",
    "are entered in ug/kg and central/vc yields plasma atropine directly in",
    "ug/L (= ng/mL). A first-order extravascular absorption depot with",
    "literature values for topical ophthalmic eye drops (ka = 5.95 1/h,",
    "F = 0.69, from Strom 2021) is included so the packaged model reproduces",
    "both the fitted IV PK/PD profiles and the paper's topical ophthalmic",
    "dosing simulations (dose into central for IV, into depot for topical).",
    sep = " "
  )
  reference <- paste(
    "Ekstrand C, Michanek P, Gehring R, Sundell A, Kallse A, Hedeland M,",
    "Strom L. Plasma atropine concentrations associated with decreased",
    "intestinal motility in horses. Front Vet Sci. 2022;9:951300.",
    "doi:10.3389/fvets.2022.951300.",
    "Topical ophthalmic absorption constants (ka, F) used in forward",
    "simulations are taken from Strom L, Dalin F, Domberg M, Stenlund C,",
    "Bondesson U, Hedeland M, Ekstrand C. Topical ophthalmic atropine in",
    "horses, pharmacokinetics and effect on intestinal motility.",
    "BMC Vet Res. 2021;17:149.",
    sep = " "
  )
  vignette <- "Ekstrand_2022_atropine_horse"
  dosing <- c("central", "depot")
  units <- list(
    time = "h",
    dosing = "ug/kg",
    concentration = "ug/L"
  )

  # Per-kg normalisation: Table 1 reports V1, V2, V3 in L/kg and Cl, Q1, Q2 in
  # L/h/kg (printed as L/kg*h), while IV doses (7.5 and 10 ug/kg) and topical
  # simulation doses (1.67 and 0.67 ug/kg) are given in ug/kg. State amounts
  # are therefore ug/kg and central/vc is (ug/kg)/(L/kg) = ug/L (= ng/mL).
  compartmentData <- list(
    depot = list(
      analyte = "atropine",
      units = "ug/kg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "atropine",
      units = "ug/kg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "atropine",
      units = "ug/kg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral2 = list(
      analyte = "atropine",
      units = "ug/kg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "horse (Standardbred)",
    n_subjects = 8L,
    n_studies = 1L,
    age_range = "8-18 years",
    weight_range = "480-675 kg",
    sex_female_pct = 62.5,
    disease_state = "Healthy horses without known systemic or ophthalmic disease",
    dose_range = paste(
      "IV: 7.5 ug/kg (n = 4, horses #1-4) and 10 ug/kg (n = 4, horses #5-8)",
      "atropine base (administered as atropine sulfate) via 30-min constant-rate",
      "IV infusion in a blinded, randomized two-treatment crossover with saline",
      "control (>= 3 weeks washout). Simulated topical ophthalmic eye drops:",
      "1.67 ug/kg (100 uL of 1% atropine sulfate = 835 ug base for a 500 kg",
      "horse) and 0.67 ug/kg (40 uL of 1% atropine sulfate = 334 ug base for",
      "a 500 kg horse) every 1, 3, or 6 h over 24 h.",
      sep = " "
    ),
    regions = "Sweden (Uppsala)",
    notes = paste(
      "Demographics from Materials and methods 'Animals' and 'Experimental",
      "design': 8 Standardbred horses (5 mares, 3 geldings), 8-18 years,",
      "480-675 kg. Plasma atropine quantified by UHPLC-MS/MS (calibration range",
      "0.05-60 ug/L; LLOQ 0.05 ug/L, censored in Monolix 2020R1). Cecum and",
      "right dorsal colon myoelectric activity measured by percutaneous EIG",
      "(1.8-12 cpm, FFT total power in nV^2*cpm) over 0-10 h.",
      sep = " "
    )
  )

  ini({
    # ------------------------------------------------------------------
    # Topical ophthalmic extravascular absorption (Methods 'Simulation of
    # intestinal response after topical atropine administration as eye
    # drops'; literature values from Strom et al. 2021, ref 5).
    # Used only when dosing into `depot`; IV doses into `central` bypass
    # `depot` completely.
    # ------------------------------------------------------------------
    lka <- fixed(log(5.95)); label("Topical ophthalmic absorption rate constant, from Strom 2021 (1/h)") # Methods: ka = 5.95 h^-1 from Strom et al. (5)
    lfdepot <- fixed(log(0.69)); label("Topical ophthalmic bioavailability, from Strom 2021 (fraction)") # Methods: F = 0.69 from Strom et al. (5)

    # ------------------------------------------------------------------
    # PK structural parameters -- Ekstrand 2022 Table 1 (30-min IV infusion
    # in 8 horses; Monolix 2020R1). V2 = highly perfused (peripheral1),
    # V3 = scarcely/poorly perfused (peripheral2), Q1 = V1 <-> V2, Q2 = V1 <-> V3.
    # ------------------------------------------------------------------
    lcl <- log(1.95); label("Total body clearance (L/h/kg)") # Table 1: Cl = 1.95 L/kg*h (RSE 4.35%)
    lvc <- log(0.31); label("Central compartment volume of distribution (L/kg)") # Table 1: V1 = 0.31 L/kg (RSE 19.3%)
    lvp <- log(1.38); label("Highly perfused peripheral compartment volume (L/kg)") # Table 1: V2 = 1.38 L/kg (RSE 9.91%)
    lvp2 <- log(0.69); label("Poorly perfused peripheral compartment volume (L/kg)") # Table 1: V3 = 0.69 L/kg (RSE 13.4%)
    lq <- log(0.69); label("Inter-compartmental clearance between central and highly perfused compartments (L/h/kg)") # Table 1: Q1 = 0.69 L/kg*h (RSE 14.4%)
    lq2 <- log(2.15); label("Inter-compartmental clearance between central and poorly perfused compartments (L/h/kg)") # Table 1: Q2 = 2.15 L/kg*h (RSE 17.0%)

    # ------------------------------------------------------------------
    # PD structural parameters -- Ekstrand 2022 Table 2 and Methods 'Data
    # analyses' (direct-response inhibitory sigmoidal Imax model for cecum
    # and colon EIG total power). 1 cpm = 1/min, so nV^2*cpm = nV^2/min.
    # ------------------------------------------------------------------
    lic50_cecum <- log(0.31); label("Plasma atropine concentration at 50% maximal cecum EIG inhibition (ug/L)") # Table 2 Cecum: IC50 = 0.31 ug/L (RSE 26.9%)
    logitimax_cecum <- logit(0.6); label("Logit of maximal fractional inhibition of cecum EIG (unitless)") # Table 2 Cecum: Imax = 0.6 (RSE 5.44%)
    lrbase_cecum <- log(207); label("Baseline cecum EIG total power, in nV^2*cpm (nV^2/min)") # Table 2 Cecum: R0 = 207 nV^2*cpm (RSE 11.6%)

    lic50_colon <- log(0.45); label("Plasma atropine concentration at 50% maximal colon EIG inhibition (ug/L)") # Table 2 Colon: IC50 = 0.45 ug/L (RSE 125%)
    logitimax_colon <- logit(0.67); label("Logit of maximal fractional inhibition of colon EIG (unitless)") # Table 2 Colon: Imax = 0.67 (RSE 25.0%)
    lrbase_colon <- log(335); label("Baseline colon EIG total power, in nV^2*cpm (nV^2/min)") # Table 2 Colon: R0 = 335 nV^2*cpm (RSE 39.1%)

    hill <- fixed(1); label("Hill sigmoidicity coefficient (unitless)") # Methods 'Data analyses': 'The n-parameter was fixed to 1.'

    # ------------------------------------------------------------------
    # Between-subject variability -- Tables 1 and 2, 'BSV (%)' column.
    # Methods Eq. (2) states CV% = sqrt(exp(omega^2) - 1) * 100, so each
    # variance is omega^2 = log(1 + (BSV/100)^2). Applied identically to
    # all Monolix omega parameters including logit-normal Imax (see
    # vignette 'Assumptions and deviations').
    # ------------------------------------------------------------------
    etalcl ~ log(1 + 0.110^2) # Table 1: Cl BSV = 11.0% (omega^2 = 0.012027)
    etalvc ~ log(1 + 0.094^2) # Table 1: V1 BSV = 9.4% (omega^2 = 0.008797)
    etalvp ~ log(1 + 0.243^2) # Table 1: V2 BSV = 24.3% (omega^2 = 0.057372)
    etalvp2 ~ log(1 + 0.202^2) # Table 1: V3 BSV = 20.2% (omega^2 = 0.039993)
    etalq ~ log(1 + 0.212^2) # Table 1: Q1 BSV = 21.2% (omega^2 = 0.043963)
    etalq2 ~ log(1 + 0.361^2) # Table 1: Q2 BSV = 36.1% (omega^2 = 0.122502)

    etalic50_cecum ~ log(1 + 0.671^2) # Table 2 Cecum: IC50 BSV = 67.1% (omega^2 = 0.371730)
    etalogitimax_cecum ~ log(1 + 0.151^2) # Table 2 Cecum: Imax BSV = 15.1% (omega^2 = 0.022544)
    etalrbase_cecum ~ log(1 + 0.296^2) # Table 2 Cecum: R0 BSV = 29.6% (omega^2 = 0.083988)

    etalic50_colon ~ log(1 + 0.171^2) # Table 2 Colon: IC50 BSV = 17.1% (omega^2 = 0.028822)
    etalogitimax_colon ~ log(1 + 0.372^2) # Table 2 Colon: Imax BSV = 37.2% (omega^2 = 0.129612)
    etalrbase_colon ~ log(1 + 0.610^2) # Table 2 Colon: R0 BSV = 61.0% (omega^2 = 0.316341)

    # ------------------------------------------------------------------
    # Residual error -- Methods 'Data analyses': 'A multiplicative
    # (proportional) residual error model was used.'
    # ------------------------------------------------------------------
    propSd <- 0.12; label("Proportional residual error on plasma atropine (fraction)") # Table 1: Residual error parameter = 0.12 (RSE 6.93%)
    propSd_eig_cecum <- 0.48; label("Proportional residual error on cecum EIG (fraction)") # Table 2 Cecum: Residual error parameter = 0.48 (RSE 6.42%)
    propSd_eig_colon <- 0.43; label("Proportional residual error on colon EIG (fraction)") # Table 2 Colon: Residual error parameter = 0.43 (RSE 8.51%)
  })

  model({
    # 1. Individual PK parameters (log-normal BSV per Eq. 1)
    ka <- exp(lka)
    fdepot <- exp(lfdepot)
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    vp <- exp(lvp + etalvp)
    vp2 <- exp(lvp2 + etalvp2)
    q <- exp(lq + etalq)
    q2 <- exp(lq2 + etalq2)

    # 2. Micro-constants (3-compartment mammillary system)
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    k13 <- q2 / vc
    k31 <- q2 / vp2

    # 3. ODE system (depot for topical eye drops; central for IV infusion)
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot + k21 * peripheral1 + k31 * peripheral2 -
      (kel + k12 + k13) * central
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(peripheral2) <- k13 * central - k31 * peripheral2

    # 4. Bioavailability for extravascular topical eye-drop depot
    f(depot) <- fdepot

    # 5. Plasma atropine concentration (ug/L = ng/mL)
    Cc <- central / vc
    Cc_pos <- max(Cc, 0)

    # 6. Direct-response inhibitory Imax PD models (cecum and colon EIG)
    # Log-normal BSV on IC50 and R0; logit-normal BSV on Imax (Methods)
    ic50_cecum <- exp(lic50_cecum + etalic50_cecum)
    imax_cecum <- expit(logitimax_cecum + etalogitimax_cecum)
    rbase_cecum <- exp(lrbase_cecum + etalrbase_cecum)
    eig_cecum <- rbase_cecum * (1 - imax_cecum * Cc_pos^hill / (ic50_cecum^hill + Cc_pos^hill))

    ic50_colon <- exp(lic50_colon + etalic50_colon)
    imax_colon <- expit(logitimax_colon + etalogitimax_colon)
    rbase_colon <- exp(lrbase_colon + etalrbase_colon)
    eig_colon <- rbase_colon * (1 - imax_colon * Cc_pos^hill / (ic50_colon^hill + Cc_pos^hill))

    # 7. Proportional residual error models
    Cc ~ prop(propSd)
    eig_cecum ~ prop(propSd_eig_cecum)
    eig_colon ~ prop(propSd_eig_colon)
  })
}
