FDA_2017_peginterferonAlfa2a_sponsor <- function() {
  description <- paste(
    "One-compartment population PK model with sequential zero-order and",
    "first-order subcutaneous absorption and an additive endogenous",
    "interferon-alfa baseline for peginterferon alfa-2a (PEGASYS) in adult",
    "patients with chronic hepatitis B or C (including renal impairment) and",
    "pediatric patients aged 3 to <18 years with chronic hepatitis B",
    "(Hoffman-La Roche sponsor final model, FDA 2017 clinical pharmacology",
    "review of BLA 103964/S-5270, Table 5). Body weight scales central volume",
    "(estimated power) and clearance (fixed 0.75 allometric power) around",
    "84 kg; creatinine clearance modifies clearance via a power function",
    "around 114.8 mL/min. Exponential IIV on CL, Vc, D1, Ka, and endogenous",
    "baseline; inter-occasion variability on bioavailability (3 occasions)",
    "and Ka (2 occasions); combined additive and proportional residual error",
    "on serum concentration."
  )
  reference <- paste(
    "U.S. Food and Drug Administration, Center for Drug Evaluation and Research.",
    "PEGASYS (peginterferon alfa-2a) BLA 103964/S-5270 (Pediatric efficacy",
    "supplement for chronic hepatitis B, submitted 2016-12-15, signed",
    "2017-09-08, Reference ID 4149835): Office of Clinical Pharmacology Review,",
    "Section 1.1 Applicant's Analysis (Table 5, p. 8; Figure 2, p. 9),",
    "reproducing Hoffman-La Roche Summary of Clinical Pharmacology Studies",
    "(Table 4, p. 12; Figure 2, p. 15; pooled studies NP17354, NP17355,",
    "PP22512, PP22612, and YV25718).",
    "https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/196_103964S5270%20peginterferon%20clinpharm%20prea.pdf",
    sep = " "
  )
  vignette <- "FDA_2017_peginterferonAlfa2a"
  units <- list(time = "h", dosing = "ug", concentration = "ng/mL")

  compartmentData <- list(
    depot = list(
      analyte = "peginterferon alfa-2a",
      units = "ug",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "peginterferon alfa-2a",
      units = "ug",
      specimen = "serum",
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
        "Power covariate on central volume ((WT / 84)^cov_wt_vc) and clearance",
        "((WT / 84)^cov_wt_cl) with reference weight 84 kg (Table 5 footnotes,",
        "p. 8). Range across the 5 pooled studies: 15-136 kg (pediatric study",
        "YV25718: mean 36 kg, range 15-88 kg; adult studies: 52-136 kg; Table 4,",
        "p. 6)."
      ),
      source_name = "WT"
    ),
    CRCL = list(
      description = "Creatinine clearance",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power covariate on clearance ((CRCL / 114.8)^cov_crcl_cl) with",
        "reference 114.8 mL/min (Table 5 footnote **, p. 8). Range across the",
        "5 pooled studies: 8.0-292 mL/min (adult renal-impairment study",
        "NP17355: mean 45.8, range 8.0-162 mL/min; pediatric YV25718: mean",
        "113, range 48-292 mL/min; Table 4, p. 6)."
      ),
      source_name = "CRCL"
    ),
    OCC = list(
      description = "Pharmacokinetic sampling occasion index (1, 2, or 3) for inter-occasion variability on bioavailability and absorption rate",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = paste(
        "Table 5 (p. 8) reports three occasion etas on bioavailability",
        "(eta6-8, shared variance 0.255) and two occasion etas on first-order",
        "absorption rate constant Ka (eta11-12, shared variance 0.833; D1 IOV",
        "eta9-10 was fixed to 0). Pass OCC = 1 for single-occasion simulations",
        "or OCC = 1, 2, 3 across repeated PK occasions."
      ),
      source_name = "OCC"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 158L,
    n_studies = 5L,
    n_observations = 2563L,
    age_range = "3-65 years (pediatric YV25718: mean 8, range 3-17 years; adults: 23-65 years; Table 4, p. 6)",
    weight_range = "15-136 kg (pediatric YV25718: mean 36, range 15-88 kg; adults: 52-136 kg; Table 4, p. 6)",
    bsa_range = "0.62-2.76 m^2 (pediatric YV25718: mean 1.14, range 0.62-2.06 m^2; adults: 1.49-2.76 m^2; Table 4, p. 6)",
    crcl_range = "8.0-292 mL/min (adult renal study NP17355: mean 45.8, range 8.0-162 mL/min; pediatric YV25718: mean 113, range 48-292 mL/min; Table 4, p. 6)",
    sex_female_pct = 31.1,
    race_ethnicity = c(White = 40.4, Black = 28.0, Asian = 28.6, Other = 3.1),
    disease_state = "Adults with chronic hepatitis C (including moderate/severe renal impairment and ESRD on hemodialysis) or chronic hepatitis B, and pediatric patients aged 3 to <18 years with HBeAg-positive chronic hepatitis B in the immune-active phase",
    dose_range = "Adults: 180 ug SC once weekly (135 ug in ESRD; 360 ug once weekly for 2 weeks in PP22512). Pediatric YV25718: BSA-category SC dosing once weekly for 48 weeks (65, 90, 135, or 180 ug; 45 ug category had n = 0)",
    regions = "Multinational (5 Hoffman-La Roche clinical studies: NP17354, NP17355, PP22512, PP22612, and Phase IIIb pediatric study YV25718)",
    notes = paste(
      "Demographics from Table 3 and Table 4 (p. 6; 161 subjects tabulated across",
      "5 studies: 50 F / 111 M; 65 White, 45 Black, 46 Asian, 5 Other). The",
      "final popPK dataset analyzed 158 subjects (including 30 of 31 pediatric",
      "PK-substudy subjects from YV25718; 1 excluded due to high baseline",
      "interference peak) with 2563 serum concentration records (p. 7). Serum",
      "PEG-IFN was measured by validated sandwich ELISA (LLOQ 250 pg/mL =",
      "0.250 ng/mL, ULOQ 5000 pg/mL in undiluted serum, p. 5). Pediatric HCV",
      "study NR16141 (N = 14) was excluded due to unexpectedly higher exposure."
    )
  )

  ini({
    # Structural PK parameters (Table 5, p. 8; reference WT = 84 kg, CRCL = 114.8 mL/min).
    # Note: lag time theta3 (0 FIX), lag-time IIV eta3 (0 FIX), and D1 IOV eta9-10 (0 FIX)
    # were fixed to zero in the final model and are omitted.
    lvc     <- log(14.8);   label("Central volume of distribution at 84 kg (L)")                 # Table 5, p. 8: theta1 Central volume = 14.8 L (SE 1.53, RSE 10%)
    lcl     <- log(0.0733); label("Clearance at 84 kg and CRCL 114.8 mL/min (L/h)")              # Table 5, p. 8: theta2 Clearance = 0.0733 L/h (SE 0.00415, RSE 6%)
    ld1     <- log(6.61);   label("Zero-order subcutaneous absorption duration D1 (h)")          # Table 5, p. 8: theta4 0 order absorption duration = 6.61 h (SE 0.894, RSE 14%)
    lka     <- log(0.0228); label("First-order subcutaneous absorption rate constant Ka (1/h)")  # Table 5, p. 8: theta5 Absorption rate constant = 0.0228 1/h (SE 0.00262, RSE 11%)
    lfdepot <- fixed(log(1)); label("Typical relative subcutaneous bioavailability F1 (fraction)") # Section 1.2.2, p. 11: F = 1*exp(IOVF); typical F1 anchored at 1
    lrbase  <- log(0.253);  label("Endogenous baseline interferon concentration (ng/mL)")        # Table 5, p. 8: theta9 Endogeneous INF = 0.253 ng/mL (SE 0.0408, RSE 16%)

    # Covariate effects (Table 5 and footnotes * and **, p. 8)
    cov_crcl_cl <- 0.0698;     label("Power exponent of CRCL/114.8 on clearance (unitless)") # Table 5, p. 8: theta8 Creatinin clearance impact on theta2 = 0.0698 (SE 0.0697, RSE 100%)
    cov_wt_vc   <- 1.52;       label("Power exponent of WT/84 on central volume (unitless)") # Table 5, p. 8: theta10 Weigth impact on theta1 = 1.52 (SE 0.181, RSE 12%)
    cov_wt_cl   <- fixed(0.75); label("Allometric exponent of WT/84 on clearance (unitless)") # Table 5, p. 8: theta11 Weigth impact on theta2 = 0.75 FIX

    # IIV variances (Table 5 Estimate column, p. 8; reported IIV % equals sqrt(omega^2)*100%)
    etalvc    ~ 0.575 # Table 5, p. 8: eta1 Central volume variance = 0.575 (SE 0.120, RSE 21%, reported IIV 76%)
    etalcl    ~ 0.135 # Table 5, p. 8: eta2 Clearance variance = 0.135 (SE 0.0323, RSE 24%, reported IIV 37%)
    etald1    ~ 1.24  # Table 5, p. 8: eta4 0 order absorption duration variance = 1.24 (SE 0.224, RSE 18%, reported IIV 111%)
    etalka    ~ 0.811 # Table 5, p. 8: eta5 Absorption rate constant variance = 0.811 (SE 0.247, RSE 30%, reported IIV 90%)
    etalrbase ~ 0.441 # Table 5, p. 8: eta13 Endogeneous INF variance = 0.441 (SE 0.135, RSE 31%, reported IIV 66%)

    # IOV variances (Table 5 Estimate column, p. 8; shared across occasions via NONMEM SAME)
    etaiov_fdepot_1 ~ 0.255        # Table 5, p. 8: eta6-8 Bioavailability IOV variance = 0.255 (SE 0.0327, RSE 13%, reported IOV 50%)
    etaiov_fdepot_2 ~ fixed(0.255) # Table 5, p. 8: shared IOV variance for occasion 2 of eta6-8
    etaiov_fdepot_3 ~ fixed(0.255) # Table 5, p. 8: shared IOV variance for occasion 3 of eta6-8
    etaiov_ka_1     ~ 0.833        # Table 5, p. 8: eta11-12 Absorption rate constant IOV variance = 0.833 (SE 0.132, RSE 16%, reported IOV 91%)
    etaiov_ka_2     ~ fixed(0.833) # Table 5, p. 8: shared IOV variance for occasion 2 of eta11-12

    # Residual error (Table 5 Sigmas block, p. 8; coded as THETA(6) and THETA(7) in NONMEM)
    addSd  <- 0.158; label("Additive residual error on serum concentration (ng/mL)")        # Table 5, p. 8: theta6 Additive = 0.158 (SE 0.00155, RSE 1%, reported 0.16 ng/ml)
    propSd <- 0.193; label("Proportional residual error on serum concentration (fraction)") # Table 5, p. 8: theta7 Proportional = 0.193 (SE 0.00338, RSE 2%, reported 19%)
  })

  model({
    # Inter-occasion variability indicators
    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    oc3 <- (OCC == 3)
    iov_fdepot <- oc1 * etaiov_fdepot_1 + oc2 * etaiov_fdepot_2 + oc3 * etaiov_fdepot_3
    iov_ka     <- oc1 * etaiov_ka_1     + oc2 * etaiov_ka_2

    # Individual parameters (Table 5 footnotes * and **, p. 8; Section 1.2.2, p. 11)
    vc     <- exp(lvc + etalvc) * (WT / 84)^cov_wt_vc
    cl     <- exp(lcl + etalcl) * (CRCL / 114.8)^cov_crcl_cl * (WT / 84)^cov_wt_cl
    d1     <- exp(ld1 + etald1)
    ka     <- exp(lka + etalka + iov_ka)
    fdepot <- exp(lfdepot + iov_fdepot)
    rbase  <- exp(lrbase + etalrbase)

    kel <- cl / vc

    # One-compartment disposition with sequential zero-order (d1; dose records
    # must supply rate = -2) then first-order (ka) subcutaneous absorption
    d/dt(depot)   <- -ka * depot
    d/dt(central) <-  ka * depot - kel * central

    dur(depot) <- d1
    f(depot)   <- fdepot

    # Serum concentration: ug / L = ng/mL, plus endogenous IFN baseline (ng/mL)
    Cc <- central / vc + rbase
    Cc ~ add(addSd) + prop(propSd)
  })
}
