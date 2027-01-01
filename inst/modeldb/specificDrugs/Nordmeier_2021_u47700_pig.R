Nordmeier_2021_u47700_pig <- function() {
  description <- paste(
    "Preclinical (pig). Three-compartment population toxicokinetic (popTK)",
    "model with linear elimination for intravenous U-47700 (a new synthetic",
    "opioid) in pig serum, parameterised per kg body weight (Nordmeier 2021).",
    "Doses are in ug/kg, volumes in L/kg and clearances in L/h/kg, so",
    "central/vc directly yields serum concentrations in ng/mL."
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
  units <- list(time = "h", dosing = "ug/kg", concentration = "ng/mL")
  dosing <- c("central")

  compartmentData <- list(
    central = list(analyte = "U-47700", units = "ug/kg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "U-47700", units = "ug/kg", specimen = "tissue", verified = TRUE),
    peripheral2 = list(analyte = "U-47700", units = "ug/kg", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list()

  population <- list(
    species = "pig (Swabian Hall domestic strain)",
    n_subjects = 6L,
    n_studies = 1L,
    weight_mean_sd = "42.8 +/- 1.9 kg (12-pig overall cohort; U-47700 total dose 4.2 +/- 0.1 mg at 100 ug/kg)",
    sex_female_pct = 0,
    disease_state = "healthy anesthetized male pigs (ketamine/xylazine induction, isoflurane maintenance)",
    dose_range = "100 ug/kg single IV dose over 30 s into jugular vein (total dose 4.2 +/- 0.1 mg)",
    regions = "Germany (Saarland University, Homburg)",
    sampling = "17 venous serum samples per pig at pre-dose and 1, 2, 5, 10, 15, 30, 45, 60, 90, 120, 180, 240, 300, 360, 420, and 480 min post-dose via triple-lumen central venous catheter; LC-MS/MS",
    notes = paste(
      "Methods 'Animals' and 'Study design', Results Table 1 and Discussion 'Dosage'.",
      "Six male Swabian Hall pigs received 100 ug/kg IV U-47700.",
      "Parameters in Table 1 are normalised per kg body weight (L/kg and L/h/kg);",
      "the Abstract reports two-decimal precision for Vcentral (0.94 L/kg) and CL",
      "(1.57 L/h/kg), which round to the Table 1 values (0.9 L/kg and 1.6 L/h/kg).",
      "See Nordmeier_2021_u47700_human for the single-species allometric human projection."
    )
  )

  ini({
    # Structural parameters (per kg body weight, 3-compartment mammillary model)
    lvc  <- log(0.94); label("Central volume of distribution (L/kg)")                   # Abstract (0.94 L/kg; rounded to 0.9 L/kg, RSE 15.5%, in Table 1)
    lcl  <- log(1.57); label("Central clearance (L/h/kg)")                              # Abstract (1.57 L/h/kg; rounded to 1.6 L/h/kg, RSE 7.9%, in Table 1)
    lvp  <- log(1.5);  label("First peripheral volume of distribution V2 (L/kg)")       # Table 1 V2 = 1.5 L/kg (RSE 19.7%)
    lq   <- log(0.4);  label("First intercompartmental clearance Q2 (L/h/kg)")          # Table 1 Q2 = 0.4 L/h/kg (RSE 18.0%)
    lvp2 <- log(0.6);  label("Second peripheral volume of distribution V3 (L/kg)")      # Table 1 V3 = 0.6 L/kg (RSE 19.0%)
    lq2  <- log(5.2);  label("Second intercompartmental clearance Q3 (L/h/kg)")         # Table 1 Q3 = 5.2 L/h/kg (RSE 44.7%)

    # Inter-individual variability (exponential random effects; omega^2 = log(1 + CV^2))
    # Table 1 reports n.a. (not estimated) for IIV on Q3.
    etalvc  ~ 0.059687  # Table 1 'IIV Vcentral' = 24.8% CV (RSE 9.5%); log(1 + 0.248^2)
    etalcl  ~ 0.036199  # Table 1 'IIV CL' = 19.2% CV (RSE 15.5%); log(1 + 0.192^2)
    etalvp  ~ 0.255880  # Table 1 'IIV V2' = 54.0% CV (RSE 33.9%); log(1 + 0.540^2)
    etalq   ~ 0.076521  # Table 1 'IIV Q2' = 28.2% CV (RSE 13.9%); log(1 + 0.282^2)
    etalvp2 ~ 0.205000  # Table 1 'IIV V3' = 47.7% CV (RSE 25.4%); log(1 + 0.477^2)

    # Residual error
    propSd <- 0.085; label("Proportional residual error (fraction)")  # Table 1 'Proportional residual error' = 8.5% (RSE 8.1%)
  })

  model({
    vc  <- exp(lvc  + etalvc)
    cl  <- exp(lcl  + etalcl)
    vp  <- exp(lvp  + etalvp)
    q   <- exp(lq   + etalq)
    vp2 <- exp(lvp2 + etalvp2)
    q2  <- exp(lq2)

    kel <- cl / vc
    k12 <- q  / vc
    k21 <- q  / vp
    k13 <- q2 / vc
    k31 <- q2 / vp2

    # Three-compartment linear mammillary ODEs (Supplement S4, NONMEM ADVAN11 TRANS4)
    d/dt(central)     <- -kel * central - k12 * central + k21 * peripheral1 - k13 * central + k31 * peripheral2
    d/dt(peripheral1) <-  k12 * central - k21 * peripheral1
    d/dt(peripheral2) <-  k13 * central - k31 * peripheral2

    # Doses in ug/kg and vc in L/kg yield ug/L = ng/mL directly.
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
