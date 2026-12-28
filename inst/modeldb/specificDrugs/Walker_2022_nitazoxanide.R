Walker_2022_nitazoxanide <- function() {
  description <- paste(
    "Parent-metabolite PK model for oral nitazoxanide in healthy adults, describing its",
    "circulating deacetylated form tizoxanide and the glucuronide tizoxanide-glucuronide",
    "(Walker 2022, AGILE phase I, 1500 mg twice daily with food for 7 days). The oral",
    "nitazoxanide dose is absorbed and converted to tizoxanide by a single first-order step",
    "into a one-compartment tizoxanide disposition model; all tizoxanide clearance forms the",
    "glucuronide, which has its own one-compartment disposition. Apparent parameters",
    "(CL/F, V/F for tizoxanide; CL/(F*Fmet), V/(F*Fmet) for the glucuronide) were fitted to",
    "the naive-pooled plasma concentrations of all 14 participants by nonlinear least",
    "squares, so there is no between-subject variability. Concentrations are molar (umol/L);",
    "the dose (mg nitazoxanide) is converted to umol with the nitazoxanide molecular weight."
  )
  reference <- paste(
    "Walker LE, FitzGerald R, Saunders G, Lyon R, Fisher M, Martin K, Eberhart I, Woods C,",
    "Ewings S, Hale C, Rajoli RKR, Else L, Dilly-Penchala S, Amara A, Lalloo DG, Jacobs M,",
    "Pertinez H, Hatchard P, Waugh R, Lawrence M, Johnson L, Fines K, Reynolds H, Rowland T,",
    "Crook R, Okenyi E, Byrne K, Mozgunov P, Jaki T, Khoo S, Owen A, Griffiths G, Fletcher TE;",
    "AGILE platform.",
    "An Open Label, Adaptive, Phase 1 Trial of High-Dose Oral Nitazoxanide in Healthy",
    "Volunteers: An Antiviral Candidate for SARS-CoV-2. Clin Pharmacol Ther.",
    "2022;111(3):585-594. doi:10.1002/cpt.2463."
  )
  vignette <- "Walker_2022_nitazoxanide"
  units <- list(time = "h", dosing = "mg", concentration = "umol/L")

  covariateData <- list()

  compartmentData <- list(
    depot = list(
      analyte = "nitazoxanide",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "tizoxanide",
      units = "umol",
      specimen = "plasma",
      verified = TRUE
    ),
    central_gluc = list(
      analyte = "tizoxanide glucuronide",
      units = "umol",
      specimen = "plasma",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 14L,
    n_studies = 1L,
    age_range = "19-53 years (median 25)",
    weight_range = "61.2-96.3 kg (median 65.6)",
    bmi_range = "19.3-30.8 kg/m^2 (median 23.9)",
    sex_female_pct = 64.3,
    race_ethnicity = c(
      "White British" = 64.3,
      "Other White background" = 21.4,
      "Other Asian background" = 14.3
    ),
    disease_state = "healthy adult volunteers",
    dose_range = paste(
      "1500 mg nitazoxanide orally twice daily with food for 7 days (14 doses);",
      "10 participants took all 14 doses, 2 took 12 and 2 took 2 (Table S3)"
    ),
    regions = "United Kingdom (NIHR Royal Liverpool and Broadgreen Clinical Research Facility)",
    notes = paste(
      "AGILE platform candidate-specific phase I trial (NCT04746183), enrolled February-May",
      "2021. Intensive tizoxanide and tizoxanide-glucuronide sampling on day 1 and day 5",
      "(pre-dose, 0.5, 1, 1.5, 2, 3, 4, 6, 8 and 12 h) and 12-h troughs on days 3 and 7;",
      "LC-MS/MS calibration range 50-45000 ng/mL. The model was fitted to the naive pool of",
      "all participants with pracma::lsqnonlin in R 4.0.3 (Methods, Pharmacokinetic analysis)."
    )
  )

  ini({
    # Table 4 (parameter estimates, simultaneous parent-metabolite fit; %RSE in brackets).
    lka <- log(0.45); label("Absorption / conversion rate constant of nitazoxanide to tizoxanide; Ka (1/h)") # Table 4: Ka = 0.45 1/h [14.20% RSE]
    lcl <- log(3.95); label("Apparent tizoxanide clearance; CL_TIZ/F_TIZ (L/h)") # Table 4: CL_TIZ/F_TIZ = 3.95 L/h [3.64% RSE]
    lvc <- log(64.99); label("Apparent tizoxanide volume of distribution; V_TIZ/F_TIZ (L)") # Table 4: V_TIZ/F_TIZ = 64.99 L [8.15% RSE]
    lcl_gluc <- log(5.88); label("Apparent tizoxanide-glucuronide clearance; CL_MET/(F_TIZ*F_MET) (L/h)") # Table 4: CL_MET/(F_TIZ*F_MET) = 5.88 L/h [3.70% RSE]
    lvc_gluc <- log(12.71); label("Apparent tizoxanide-glucuronide volume; V_MET/(F_TIZ*F_MET) (L)") # Table 4: V_MET/(F_TIZ*F_MET) = 12.71 (header prints L/h; a volume, so L) [12.67% RSE]

    # Molar conversion of the nitazoxanide dose. The model was fitted in umol/L (Figure 2
    # axes); the printed Table 4 parameters reproduce the Figure 2 fitted curves only when the
    # mg dose is converted with the nitazoxanide (not tizoxanide) molecular weight.
    mw <- fixed(307.282); label("Nitazoxanide molecular weight (g/mol)") # Table S2: nitazoxanide molecular weight 307.282

    # Residual error: the naive-pooled lsqnonlin fit reports no residual-error model or
    # magnitude; fixed at zero so simulations reproduce the published fitted curves.
    propSd <- fixed(0); label("Proportional residual error, tizoxanide; not reported (fraction)") # Methods: lsqnonlin naive-pooled fit, residual error not reported
    propSd_gluc <- fixed(0); label("Proportional residual error, tizoxanide glucuronide; not reported (fraction)") # Methods: lsqnonlin naive-pooled fit, residual error not reported
  })

  model({
    ka <- exp(lka)
    cl <- exp(lcl)
    vc <- exp(lvc)
    cl_gluc <- exp(lcl_gluc)
    vc_gluc <- exp(lvc_gluc)

    # Figure S1: d(NTZ_depot)/dt = -ka*NTZ_depot; the absorbed nitazoxanide appears as
    # tizoxanide (1:1 molar); all tizoxanide clearance forms the glucuronide.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot * 1000 / mw - cl / vc * central
    d/dt(central_gluc) <- cl / vc * central - cl_gluc / vc_gluc * central_gluc

    Cc <- central / vc
    Cc_gluc <- central_gluc / vc_gluc

    Cc ~ prop(propSd)
    Cc_gluc ~ prop(propSd_gluc)
  })
}
