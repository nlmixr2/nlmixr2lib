Nordmeier_2021_tramadol_human <- function() {
  description <- paste(
    "Human projection by single-species allometric scaling from pig.",
    "Three-compartment population toxicokinetic (popTK) model for intravenous",
    "tramadol in humans, upscaled from the pig popTK model using body-weight",
    "scaling with exponent 1.0 on all structural parameters and a liver blood",
    "flow (LBF) correction factor on central clearance (Nordmeier 2021,",
    "Equations 3-4 and Supplement S4 NONMEM control stream). Structural",
    "parameters, allometric exponents and IIVs are held at their pig values",
    "and were evaluated without re-estimation against five digitized human",
    "IV literature profiles."
  )
  reference <- paste(
    "Nordmeier F, Sihinevich I, Doerr AA, Walle N, Laschke MW, Lehr T,",
    "Menger MD, Schmidt PH, Meyer MR, Schaefer N. Toxicokinetics of U-47700,",
    "tramadol, and their main metabolites in pigs following intravenous",
    "administration: is a multiple species allometric scaling approach useful",
    "for the extrapolation of toxicokinetic parameters to humans?",
    "Arch Toxicol. 2021;95(12):3681-3693. doi:10.1007/s00204-021-03169-y"
  )
  vignette <- "Nordmeier_2021_tramadol_u47700"
  units <- list(time = "h", dosing = "ug", concentration = "ng/mL")
  dosing <- c("central")

  compartmentData <- list(
    central = list(analyte = "tramadol", units = "ug", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "tramadol", units = "ug", specimen = "tissue", verified = TRUE),
    peripheral2 = list(analyte = "tramadol", units = "ug", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Human body weight used in single-species allometric scaling",
        "(WT / 42.83)^1 relative to the mean pig body weight of 42.83 kg",
        "(Equations 3-4 and Supplement S4). When body weight was unstated in",
        "the digitized human studies, 70 kg was assumed."
      ),
      source_name = "WGT"
    )
  )

  population <- list(
    species = "human (projected by single-species allometry from pig)",
    n_subjects = 0L,
    n_studies = 0L,
    weight_range = "50-80 kg in evaluation studies (65 kg, 71.2 +/- 2.5 kg, or 70 kg assumed when unstated)",
    disease_state = paste(
      "forward projection from 6 healthy male Swabian Hall pigs; externally",
      "evaluated against 5 published human IV tramadol studies (Table S5:",
      "healthy volunteers and postoperative volunteers, total N = 64 across",
      "5 arms)"
    ),
    dose_range = "25 mg and 50 mg multiple IV bolus (0, 2, 4 h then q4h to 44 h) and 100 mg single IV infusion (2 min or 10 min) in evaluation studies",
    regions = "Germany (model); external evaluation data from Spain, Turkey and USA (Table S5)",
    notes = paste(
      "Parameters are taken directly from the authors' published NONMEM",
      "control stream in Supplement S4 (pig reference parameters at 42.83 kg",
      "with FIX flags, exponent 1 FIX on all parameters, LBF correction",
      "(364/73)/(517.3/25.5) on CL from Hall et al. 2012, and pig $OMEGA).",
      "No parameters were estimated on human data; the projection was",
      "evaluated visually against five digitized human plasma profiles in",
      "Figure 3 (Table S5)."
    )
  )

  ini({
    # Pig reference structural parameters at BW_pig = 42.83 kg (Supplement S4 $THETA, all FIX)
    lcl  <- fixed(log(78.9)); label("Pig reference central clearance at 42.83 kg (L/h)")                       # Supplement S4 $THETA(1) = 78.9 FIX (1.84 L/h/kg)
    lvc  <- fixed(log(53.6)); label("Pig reference central volume at 42.83 kg (L)")                            # Supplement S4 $THETA(2) = 53.6 FIX (1.25 L/kg)
    lq   <- fixed(log(30.8)); label("Pig reference first intercompartmental clearance Q2 at 42.83 kg (L/h)")   # Supplement S4 $THETA(3) = 30.8 FIX (0.72 L/h/kg)
    lvp  <- fixed(log(74.7)); label("Pig reference first peripheral volume V2 at 42.83 kg (L)")                # Supplement S4 $THETA(4) = 74.7 FIX (1.74 L/kg)
    lq2  <- fixed(log(147));  label("Pig reference second intercompartmental clearance Q3 at 42.83 kg (L/h)")  # Supplement S4 $THETA(5) = 147 FIX (3.43 L/h/kg)
    lvp2 <- fixed(log(28.4)); label("Pig reference second peripheral volume V3 at 42.83 kg (L)")               # Supplement S4 $THETA(6) = 28.4 FIX (0.66 L/kg)

    # Single-species allometric body-weight exponents (Supplement S4 $THETA(7)-(12), all 1 FIX)
    cov_wt_cl  <- fixed(1); label("Allometric body-weight exponent on CL (unitless)")   # Supplement S4 $THETA(7) = 1 FIX; Eq. 4
    cov_wt_vc  <- fixed(1); label("Allometric body-weight exponent on Vc (unitless)")   # Supplement S4 $THETA(8) = 1 FIX; Eq. 3
    cov_wt_q   <- fixed(1); label("Allometric body-weight exponent on Q2 (unitless)")   # Supplement S4 $THETA(9) = 1 FIX; Eq. 3
    cov_wt_vp  <- fixed(1); label("Allometric body-weight exponent on V2 (unitless)")   # Supplement S4 $THETA(10) = 1 FIX; Eq. 3
    cov_wt_q2  <- fixed(1); label("Allometric body-weight exponent on Q3 (unitless)")   # Supplement S4 $THETA(11) = 1 FIX; Eq. 3
    cov_wt_vp2 <- fixed(1); label("Allometric body-weight exponent on V3 (unitless)")   # Supplement S4 $THETA(12) = 1 FIX; Eq. 3

    # Inter-individual variability carried from pig model (Supplement S4 $OMEGA, all FIX)
    # Supplement S4 fixes IIV on Q3 and V3 to 0.
    etalcl ~ fixed(0.0394)  # Supplement S4 $OMEGA 'IIV CL' = 0.0394 FIX (20.0% CV)
    etalvc ~ fixed(0.0745)  # Supplement S4 $OMEGA 'IIV V1' = 0.0745 FIX (27.8% CV)
    etalq  ~ fixed(0.133)   # Supplement S4 $OMEGA 'IIV Q2' = 0.133 FIX (37.7% CV)
    etalvp ~ fixed(0.102)   # Supplement S4 $OMEGA 'IIV V2' = 0.102 FIX (32.8% CV)

    # Residual error carried from pig model (Supplement S4 $SIGMA = 0.0226; sqrt(0.0226) = 0.150333)
    propSd <- fixed(0.150333); label("Proportional residual error, carried from pig fit (fraction)")  # Supplement S4 $SIGMA = 0.0226 (SD = 15.03%, matching Table 1 15.0%)
  })

  model({
    # Mean pig body weight (kg) and liver blood flow ratio (mL/min/kg) from Hall et al. (2012):
    # LBF_human = 364 / 73 = 4.986 mL/min/kg; LBF_pig = 517.3 / 25.5 = 20.286 mL/min/kg.
    wt_pig    <- 42.83
    lbf_ratio <- (364 / 73) / (517.3 / 25.5)

    # Single-species allometric scaling (Equations 3-4 and Supplement S4 $PK)
    cl  <- exp(lcl  + etalcl) * (WT / wt_pig)^cov_wt_cl * lbf_ratio
    vc  <- exp(lvc  + etalvc) * (WT / wt_pig)^cov_wt_vc
    q   <- exp(lq   + etalq)  * (WT / wt_pig)^cov_wt_q
    vp  <- exp(lvp  + etalvp) * (WT / wt_pig)^cov_wt_vp
    q2  <- exp(lq2)           * (WT / wt_pig)^cov_wt_q2
    vp2 <- exp(lvp2)          * (WT / wt_pig)^cov_wt_vp2

    kel <- cl / vc
    k12 <- q  / vc
    k21 <- q  / vp
    k13 <- q2 / vc
    k31 <- q2 / vp2

    # Three-compartment linear mammillary ODEs (Supplement S4, NONMEM ADVAN11 TRANS4)
    d/dt(central)     <- -kel * central - k12 * central + k21 * peripheral1 - k13 * central + k31 * peripheral2
    d/dt(peripheral1) <-  k12 * central - k21 * peripheral1
    d/dt(peripheral2) <-  k13 * central - k31 * peripheral2

    # Doses in ug and vc in L yield ug/L = ng/mL directly (S1 = V1 in Supplement S4).
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
