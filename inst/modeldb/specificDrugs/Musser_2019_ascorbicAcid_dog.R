Musser_2019_ascorbicAcid_dog <- function() {
  description <- "Veterinary (dog). Two-compartment population PK model with first-order elimination for pharmacological ascorbate (high-dose intravenous L-ascorbic acid) given as a 6-hour zero-order intravenous infusion of 550 or 2200 mg/kg to healthy spayed female Beagle dogs. Parameters are absolute (L, L/h) for the 8-10 kg study dogs, with no covariates; doses are entered in mg of ascorbic acid and plasma ascorbate is returned in mmol/L (Musser 2019)"
  reference <- paste(
    "Musser ML, Mahaffey AL, Fath MA, Buettner GR, Wagner BA, Schneider BK,",
    "Seo YJ, Mochel JP, Johannes CM. In vitro Cytotoxicity and Pharmacokinetic Evaluation of Pharmacological",
    "Ascorbate in Dogs. Front Vet Sci. 2019;6:385. doi:10.3389/fvets.2019.00385.",
    "Structure from Results 'In vivo Pharmacokinetics' and Figure 2; parameter",
    "values from Table 2.",
    sep = " "
  )
  vignette <- "Musser_2019_ascorbicAcid_dog"

  # Doses are given in mg/kg of ascorbic acid; multiply by body weight before
  # dosing. Amounts are carried in mg, so central / vc is mg/L, converted to
  # the paper's mmol/L (mM) with the ascorbic acid molecular weight in model().
  units <- list(time = "h", dosing = "mg", concentration = "mmol/L")

  covariateData <- list()

  compartmentData <- list(
    central = list(
      analyte = "ascorbate",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "ascorbate",
      units = "mg",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "beagle dog",
    n_subjects = 8L,
    n_studies = 1L,
    age_range = "20-21 months",
    weight_range = "8-10 kg",
    sex_female_pct = 100,
    disease_state = "healthy (purpose-bred, spayed female)",
    dose_range = "550 mg/kg then 2200 mg/kg ascorbic acid IV over 6 h, on separate days with at least a 2-day washout",
    regions = "United States (Iowa State University)",
    notes = paste(
      "Methods 'Experimental Animals' and 'Ascorbate Administration'. Each dog",
      "received both doses (crossover by escalation), fasted overnight. Venous",
      "plasma sampled pre-dose and at 0.5, 1, 3, 5, 6, 6.5, 7, 8, 10, 12 and 16 h.",
      "Endogenous baseline ascorbate was about 0.02 mM; the model has no",
      "baseline term (Figure 3 individual fits start at zero) and data below the",
      "LLOQ were handled as censored (M3-type likelihood) in Monolix 2018R2."
    )
  )

  ini({
    # Structural parameters, Table 2 (SAEM, Monolix 2018R2)
    lcl <- log(2.04); label("Clearance CL (L/h)") # Table 2 'Clearance CL L/h 2.04'
    lvc <- log(1.96); label("Central volume V1 (L)") # Table 2 'Central Volume V1 L 1.96'
    lq <- log(0.16); label("Intercompartmental clearance Q (L/h)") # Table 2 'Inter-compartmental Clearance Q L/h 0.16'
    lvp <- log(0.76); label("Peripheral volume V2 (L)") # Table 2 'Peripheral Volume V2 L 0.76'

    # IIV, Table 2 'IIV (%)' column. Monolix reports the random effects as
    # omega, the SD of the log-normal eta; the column is read as omega x 100,
    # so the variance is (IIV/100)^2. Q carries no IIV ('-' in Table 2).
    etalcl ~ 0.0686^2 # Table 2 IIV CL 6.86%
    etalvc ~ 0.119^2 # Table 2 IIV V1 11.9%
    etalvp ~ 0.466^2 # Table 2 IIV V2 46.6%

    # Residual error: Results state a combined additive + proportional error
    # model, but no magnitude is printed in the paper or its supplement.
    # Carried as fixed(0) rather than invented; see the vignette.
    propSd <- fixed(0); label("Proportional residual SD; 0 -- not reported in the source (fraction)")
    addSd <- fixed(0); label("Additive residual SD; 0 -- not reported in the source (mmol/L)")
  })

  model({
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    q <- exp(lq)
    vp <- exp(lvp + etalvp)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # mg/L -> mmol/L: ascorbic acid molecular weight 176.12 g/mol (C6H8O6)
    Cc <- central / vc / 176.12
    Cc ~ add(addSd) + prop(propSd)
  })
}
