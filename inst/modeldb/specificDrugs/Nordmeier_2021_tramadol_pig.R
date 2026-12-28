Nordmeier_2021_tramadol_pig <- function() {
  description <- paste(
    "Preclinical (pig). Three-compartment population toxicokinetic (popTK)",
    "model with linear elimination for intravenous tramadol in pig serum,",
    "parameterised per kg body weight (Nordmeier 2021). Doses are in ug/kg,",
    "volumes in L/kg and clearances in L/h/kg, so central/vc directly yields",
    "serum concentrations in ng/mL."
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
    central = list(analyte = "tramadol", units = "ug/kg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "tramadol", units = "ug/kg", specimen = "tissue", verified = TRUE),
    peripheral2 = list(analyte = "tramadol", units = "ug/kg", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list()

  population <- list(
    species = "pig (Swabian Hall domestic strain)",
    n_subjects = 6L,
    n_studies = 1L,
    weight_mean_sd = "42.8 +/- 1.9 kg (12-pig overall cohort; tramadol total dose 42.8 +/- 2.1 mg at 1000 ug/kg)",
    sex_female_pct = 0,
    disease_state = "healthy anesthetized male pigs (ketamine/xylazine induction, isoflurane maintenance)",
    dose_range = "1000 ug/kg single IV dose over 30 s into jugular vein (total dose 42.8 +/- 2.1 mg)",
    regions = "Germany (Saarland University, Homburg)",
    sampling = "17 venous serum samples per pig at pre-dose and 1, 2, 5, 10, 15, 30, 45, 60, 90, 120, 180, 240, 300, 360, 420, and 480 min post-dose via triple-lumen central venous catheter; LC-MS/MS",
    notes = paste(
      "Methods 'Animals' and 'Study design', Results Table 1 and Discussion 'Dosage'.",
      "Six male Swabian Hall pigs received 1000 ug/kg IV tramadol-HCl.",
      "Parameters in Table 1 are normalised per kg body weight (L/kg and L/h/kg);",
      "the Abstract reports two-decimal precision for Vcentral (1.25 L/kg) and CL",
      "(1.85 L/h/kg), which round to the Table 1 values (1.3 L/kg and 1.9 L/h/kg).",
      "See Nordmeier_2021_tramadol_human for the single-species allometric human projection."
    )
  )

  ini({
    # Structural parameters (per kg body weight, 3-compartment mammillary model)
    lvc  <- log(1.25); label("Central volume of distribution (L/kg)")                   # Abstract (1.25 L/kg; rounded to 1.3 L/kg, RSE 17.8%, in Table 1)
    lcl  <- log(1.85); label("Central clearance (L/h/kg)")                              # Abstract (1.85 L/h/kg; rounded to 1.9 L/h/kg, RSE 7.6%, in Table 1)
    lvp  <- log(1.7);  label("First peripheral volume of distribution V2 (L/kg)")       # Table 1 V2 = 1.7 L/kg (RSE 17.3%)
    lq   <- log(0.7);  label("First intercompartmental clearance Q2 (L/h/kg)")          # Table 1 Q2 = 0.7 L/h/kg (RSE 13.9%)
    lvp2 <- log(0.7);  label("Second peripheral volume of distribution V3 (L/kg)")      # Table 1 V3 = 0.7 L/kg (RSE 18.9%)
    lq2  <- log(3.4);  label("Second intercompartmental clearance Q3 (L/h/kg)")         # Table 1 Q3 = 3.4 L/h/kg (RSE 51.6%)

    # Inter-individual variability (exponential random effects; omega^2 = log(1 + CV^2))
    # Table 1 reports n.a. (not estimated) for IIV on V3 and Q3.
    etalvc ~ 0.074957  # Table 1 'IIV Vcentral' = 27.9% CV (RSE 33.8%); log(1 + 0.279^2)
    etalcl ~ 0.027183  # Table 1 'IIV CL' = 16.6% CV (RSE 31.9%); log(1 + 0.166^2)
    etalvp ~ 0.088949  # Table 1 'IIV V2' = 30.5% CV (RSE 49.6%); log(1 + 0.305^2)
    etalq  ~ 0.094605  # Table 1 'IIV Q2' = 31.5% CV (RSE 32.0%); log(1 + 0.315^2)

    # Residual error
    propSd <- 0.150; label("Proportional residual error (fraction)")  # Table 1 'Proportional residual error' = 15.0% (RSE 17.8%)
  })

  model({
    vc  <- exp(lvc + etalvc)
    cl  <- exp(lcl + etalcl)
    vp  <- exp(lvp + etalvp)
    q   <- exp(lq  + etalq)
    vp2 <- exp(lvp2)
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
