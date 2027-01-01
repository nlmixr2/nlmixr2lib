Nordmeier_2021_u47700_human <- function() {
  description <- paste(
    "Human projection by single-species allometric scaling from pig.",
    "Three-compartment population toxicokinetic (popTK) model for intravenous",
    "U-47700 (a new synthetic opioid) in humans, upscaled from the pig popTK",
    "model using body-weight scaling with exponent 1.0 on all structural",
    "parameters and a liver blood flow (LBF) correction factor on central",
    "clearance (Nordmeier 2021, Equations 3-4 and Figure 4). All parameters",
    "are carried from the pig model and held constant for forward simulation;",
    "no controlled human U-47700 data exist for external validation."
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
    central = list(analyte = "U-47700", units = "ug", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "U-47700", units = "ug", specimen = "tissue", verified = TRUE),
    peripheral2 = list(analyte = "U-47700", units = "ug", specimen = "tissue", verified = TRUE)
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
        "(Equations 3-4). Simulated for a 70 kg adult in Figure 4."
      ),
      source_name = "BW"
    )
  )

  population <- list(
    species = "human (projected by single-species allometry from pig)",
    n_subjects = 0L,
    n_studies = 0L,
    weight_median = "70 kg (reference body weight simulated in Figure 4)",
    disease_state = "forward projection from 6 healthy male Swabian Hall pigs; no controlled human U-47700 PK data are available",
    dose_range = "100 ug/kg single IV bolus (7000 ug for a 70 kg adult) simulated in Figure 4",
    regions = "Germany (Saarland University, Homburg)",
    notes = paste(
      "Applies the single-species pig-to-human scaling method selected for",
      "tramadol (BW exponent 1.0 on all six structural parameters and LBF",
      "correction (364/73)/(517.3/25.5) on CL; Equations 3-4, Methods and",
      "Figure 4) to the pig U-47700 popTK parameters (Abstract and Table 1).",
      "No human U-47700 profiles were available for verification."
    )
  )

  ini({
    # Pig per-kg structural parameters held constant for human scaling (Abstract and Table 1)
    lvc  <- fixed(log(0.94)); label("Pig reference central volume per kg (L/kg)")                       # Abstract (0.94 L/kg; rounded to 0.9 L/kg in Table 1)
    lcl  <- fixed(log(1.57)); label("Pig reference central clearance per kg (L/h/kg)")                  # Abstract (1.57 L/h/kg; rounded to 1.6 L/h/kg in Table 1)
    lvp  <- fixed(log(1.5));  label("Pig reference first peripheral volume V2 per kg (L/kg)")           # Table 1 V2 = 1.5 L/kg
    lq   <- fixed(log(0.4));  label("Pig reference first intercompartmental clearance Q2 per kg (L/h/kg)")  # Table 1 Q2 = 0.4 L/h/kg
    lvp2 <- fixed(log(0.6));  label("Pig reference second peripheral volume V3 per kg (L/kg)")          # Table 1 V3 = 0.6 L/kg
    lq2  <- fixed(log(5.2));  label("Pig reference second intercompartmental clearance Q3 per kg (L/h/kg)") # Table 1 Q3 = 5.2 L/h/kg

    # Single-species allometric body-weight exponents (Equations 3-4; same as tramadol scaling)
    cov_wt_cl  <- fixed(1); label("Allometric body-weight exponent on CL (unitless)")   # Eq. 4; Results 'Prediction of human tramadol and U-47700 exposure'
    cov_wt_vc  <- fixed(1); label("Allometric body-weight exponent on Vc (unitless)")   # Eq. 3; Results 'Prediction of human tramadol and U-47700 exposure'
    cov_wt_q   <- fixed(1); label("Allometric body-weight exponent on Q2 (unitless)")   # Eq. 3
    cov_wt_vp  <- fixed(1); label("Allometric body-weight exponent on V2 (unitless)")   # Eq. 3
    cov_wt_q2  <- fixed(1); label("Allometric body-weight exponent on Q3 (unitless)")   # Eq. 3
    cov_wt_vp2 <- fixed(1); label("Allometric body-weight exponent on V3 (unitless)")   # Eq. 3

    # Inter-individual variability carried from pig U-47700 model (Table 1; omega^2 = log(1 + CV^2))
    etalvc  ~ fixed(0.059687)  # Table 1 'IIV Vcentral' = 24.8% CV; log(1 + 0.248^2)
    etalcl  ~ fixed(0.036199)  # Table 1 'IIV CL' = 19.2% CV; log(1 + 0.192^2)
    etalvp  ~ fixed(0.255880)  # Table 1 'IIV V2' = 54.0% CV; log(1 + 0.540^2)
    etalq   ~ fixed(0.076521)  # Table 1 'IIV Q2' = 28.2% CV; log(1 + 0.282^2)
    etalvp2 ~ fixed(0.205000)  # Table 1 'IIV V3' = 47.7% CV; log(1 + 0.477^2)

    # Residual error carried from pig U-47700 model (Table 1)
    propSd <- fixed(0.085); label("Proportional residual error, carried from pig fit (fraction)")  # Table 1 'Proportional residual error' = 8.5%
  })

  model({
    # Mean pig body weight (kg) and liver blood flow ratio (mL/min/kg) from Hall et al. (2012):
    # LBF_human = 364 / 73 = 4.986 mL/min/kg; LBF_pig = 517.3 / 25.5 = 20.286 mL/min/kg.
    wt_pig    <- 42.83
    lbf_ratio <- (364 / 73) / (517.3 / 25.5)

    # Single-species allometric scaling (Equations 3-4); per-kg pig parameter * wt_pig
    # gives the 42.83 kg pig parameter, which is then scaled by (WT / wt_pig)^1.
    cl  <- exp(lcl  + etalcl)  * wt_pig * (WT / wt_pig)^cov_wt_cl  * lbf_ratio
    vc  <- exp(lvc  + etalvc)  * wt_pig * (WT / wt_pig)^cov_wt_vc
    q   <- exp(lq   + etalq)   * wt_pig * (WT / wt_pig)^cov_wt_q
    vp  <- exp(lvp  + etalvp)  * wt_pig * (WT / wt_pig)^cov_wt_vp
    q2  <- exp(lq2)            * wt_pig * (WT / wt_pig)^cov_wt_q2
    vp2 <- exp(lvp2 + etalvp2) * wt_pig * (WT / wt_pig)^cov_wt_vp2

    kel <- cl / vc
    k12 <- q  / vc
    k21 <- q  / vp
    k13 <- q2 / vc
    k31 <- q2 / vp2

    # Three-compartment linear mammillary ODEs (Supplement S4, NONMEM ADVAN11 TRANS4)
    d/dt(central)     <- -kel * central - k12 * central + k21 * peripheral1 - k13 * central + k31 * peripheral2
    d/dt(peripheral1) <-  k12 * central - k21 * peripheral1
    d/dt(peripheral2) <-  k13 * central - k31 * peripheral2

    # Doses in ug and vc in L yield ug/L = ng/mL directly.
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
