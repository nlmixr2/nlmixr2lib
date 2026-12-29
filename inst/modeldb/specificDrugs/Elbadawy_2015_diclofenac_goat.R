Elbadawy_2015_diclofenac_goat <- function() {
  description <- paste(
    "Preclinical (goat).",
    "Two-compartment pharmacokinetic model with first-order oral absorption",
    "for diclofenac in male Shiba goats given 1 mg/kg intravenously and",
    "orally in a crossover (Elbadawy 2015). The authors fitted the",
    "intravenous and oral profiles of each of the five goats simultaneously",
    "by nonlinear least squares (MULTI) and published only the mean and SD",
    "of the individual estimates (Table 1). The packaged typical values use",
    "the Table 1 means of ka, F, alpha and beta together with the mean",
    "non-compartmental clearance and Vdss, from which the central volume,",
    "peripheral volume and intercompartmental clearance are back-solved.",
    "Volumes and clearances are per kg body weight, so the dose is given in",
    "mg/kg and central/vc is ug/mL. Absorption is slower than elimination",
    "(flip-flop kinetics after oral dosing). No between-animal variability",
    "or residual-error magnitude was estimated by the two-stage analysis, so",
    "none is carried and the proportional residual SD is fixed at zero.",
    sep = " "
  )
  reference <- paste(
    "Elbadawy M, Sakiyama T, Abohatab R, Sasaki K, Shimoda M.",
    "Oral pharmacokinetics of the acidic drugs, diclofenac and",
    "sulfamonomethoxine in male Shiba goats.",
    "J Vet Med Sci. 2015;77(1):21-26.",
    "doi:10.1292/jvms.14-0261.",
    sep = " "
  )
  vignette <- "Elbadawy_2015_diclofenac_sulfamonomethoxine_goat"

  # Table 1 gives clearance in l/hr/kg and volume in l/kg, so the dose is
  # carried per kg in mg/kg; central/vc is then mg/L = ug/mL, the unit of the
  # HPLC-UV assay and of Figure 1.
  units <- list(time = "h", dosing = "mg/kg", concentration = "ug/mL")
  dosing <- c("depot", "central")

  compartmentData <- list(
    depot = list(
      analyte = "diclofenac",
      units = "mg/kg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "diclofenac",
      units = "mg/kg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "diclofenac",
      units = "mg/kg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "goat (Shiba), male",
    n_subjects = 5L,
    n_studies = 1L,
    age_range = "2-3 years",
    weight_range = "25-43 kg",
    sex_female_pct = 0,
    disease_state = "Clinically healthy",
    dose_range = paste(
      "Diclofenac sodium 1.0 mg/kg single dose, intravenously into the left",
      "jugular vein and orally (solution given with 3 hay cubes), crossover",
      "with at least a 3-week washout",
      sep = " "
    ),
    regions = "Japan (Tokyo University of Agriculture and Technology)",
    notes = paste(
      "Goats were fed hay cubes 600 g/head twice a day. Plasma was sampled",
      "before dosing and at 0.5, 1, 2, 3, 4, 6, 9, 12 and 24 h after each",
      "dose and assayed by HPLC-UV. The same five goats received",
      "sulfamonomethoxine 3 weeks later (Elbadawy_2015_sulfamonomethoxine_goat).",
      sep = " "
    )
  )

  ini({
    # ------------------------------------------------------------------------
    # Table 1, 'Pharmacokinetic parameters of DF in male Shiba goats
    # determined after single intravenous and oral administration of 1 mg/kg
    # body weight'. Every row is the mean of five individual fits, not a
    # population estimate. The fitted model (Eqs. 1 and 2) is parameterised
    # in V, k21, alpha, beta, ka and F, but Table 1 prints only ka, alpha,
    # beta and F of those; V and k21 are not printed. Clearance (CL) and
    # Vdss are the non-compartmental means (Methods, 'Pharmacokinetic
    # analysis'). With alpha + beta = k10 + k12 + k21, alpha * beta =
    # k10 * k21, k10 = CL / V and Vdss = V * (1 + k12 / k21), the four means
    # alpha = 2.09, beta = 0.250, CL = 0.0784 and Vdss = 0.181 give the
    # closed form
    #   k10 = (alpha + beta) - Vdss * alpha * beta / CL = 1.13372 1/h,
    #   V = CL / k10, k21 = alpha * beta / k10, k12 = alpha + beta - k10 - k21,
    # so that V = 0.069153 l/kg, k21 = 0.460873 1/h, k12 = 0.745409 1/h,
    # Vp = V * k12 / k21 = 0.111847 l/kg and Q = k12 * V = 0.051548 l/h/kg.
    # The vignette recomputes this back-solve and checks it.
    # ------------------------------------------------------------------------
    lka <- fixed(log(0.194))
    label("Absorption rate constant ka (1/h)")
    # Table 1, row 'ka (hr-1)' = 0.194 (SD 0.073)

    lcl <- fixed(log(0.0784))
    label("Total body clearance CL (L/h/kg)")
    # Table 1, row 'CL (l/hr/kg)' = 0.0784 (SD 0.0309)

    lvc <- fixed(log(0.069153))
    label("Central volume of distribution V (L/kg)")
    # Derived: CL / k10 with k10 from Table 1 alpha, beta, CL and Vdss (above)

    lvp <- fixed(log(0.111847))
    label("Peripheral volume of distribution (L/kg)")
    # Derived: Table 1 'Vdss (l/kg)' 0.181 minus V 0.069153

    lq <- fixed(log(0.051548))
    label("Intercompartmental clearance (L/h/kg)")
    # Derived: k12 * V from Table 1 alpha 2.09, beta 0.250, CL, Vdss (above)

    lfdepot <- fixed(log(0.754))
    label("Oral bioavailability F, compartmental (fraction)")
    # Table 1, row 'F (%)' = 75.4 (SD 24.0); compartmental estimate (Eq. 2)

    # ------------------------------------------------------------------------
    # Residual error. The individual least-squares fits (MULTI) report no
    # weighting scheme and no residual variance, so the proportional SD is
    # fixed at 0.
    # ------------------------------------------------------------------------
    propSd <- fixed(0)
    label("Proportional residual SD; not reported (fraction)")
  })

  model({
    ka <- exp(lka)
    cl <- exp(lcl)
    vc <- exp(lvc)
    vp <- exp(lvp)
    q <- exp(lq)
    fdepot <- exp(lfdepot)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Eqs. 1 and 2: two-compartment model, intravenous bolus into central and
    # first-order absorption with bioavailability F after oral dosing.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - (kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    f(depot) <- fdepot

    # mg/kg over L/kg gives mg/L = ug/mL.
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
