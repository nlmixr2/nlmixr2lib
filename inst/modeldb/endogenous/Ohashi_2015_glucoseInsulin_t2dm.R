## Paper symbol -> canonical name (Ohashi 2015 Materials and Methods, "Mathematical model"):
##   k1 -> lk_gcirc   (flux 1 = k1*Y; effective glucose Y returns to blood glucose G)
##   k2 -> lk_gpanc   (flux 2 = k2*G; blood glucose G circulates to the pancreatic sensing pool Y)
##   k3 -> lk_gprod   (flux 3 = k3/(1+I); insulin-suppressible glucose production)
##   k4 -> lksens     (flux 4 = k4*G*I; insulin- and glucose-facilitated glucose uptake = insulin sensitivity)
##   k5 -> lksec      (flux 5 = k5*Y; insulin secretion driven by effective glucose = insulin secretion)
##   k6 -> lk_iappear (flux 6 = k6*X; secreted insulin X appears in the systemic circulation I)
##   k7 -> lkclin     (flux 7 = k7*I; insulin degradation = insulin clearance)
##   Y  -> glucose_effective   X -> insulin_pancreas   G -> glucose   I -> insulin
##   Y0 -> ly0 (initial glucose_effective)   X0 -> lx0 (initial insulin_pancreas)
Ohashi_2015_glucoseInsulin_t2dm <- function() {
  description <- paste(
    "Glucose-insulin feedback homeostasis model of the consecutive hyperglycemic and",
    "hyperinsulinemic-euglycemic clamp in adults with normal glucose tolerance (T2DM)",
    "(Ohashi 2015). Four normalized states: blood glucose (glucose, G) and blood insulin",
    "(insulin, I) form the observed feedback loop; effective glucose for insulin secretion",
    "(glucose_effective, Y) and pancreatic secreted insulin (insulin_pancreas, X) are the",
    "latent intermediates. Blood glucose stimulates insulin secretion through Y and X, and",
    "insulin lowers blood glucose by suppressing production (k3/(1+I)) and facilitating",
    "uptake (k4*G*I). The rate constant of insulin clearance (k7 -> lkclin) declines from",
    "T2DM to IGT to T2DM and is the paper's progression marker. All blood concentrations are",
    "normalized to each subject's own time-course maximum, so the states are dimensionless.",
    "The clamp glucose and insulin infusions enter Y and X as external rate inputs (the",
    "paper's best-fit influx pattern). Typical values are the medians of the per-subject fits",
    "for the 47 T2DM subjects (S7 Table); the paper reports no between-subject or residual",
    "error model, so the residual SDs below are derived from the per-subject fit residuals.",
    sep = " "
  )
  reference <- paste(
    "Ohashi K, Komada H, Uda S, Kubota H, Iwaki T, Fukuzawa H, Komori Y, Fujii M, Toyoshima Y,",
    "Sakaguchi K, Ogawa W, Kuroda S. Glucose Homeostatic Law: Insulin Clearance Predicts the",
    "Progression of Glucose Intolerance in Humans. PLoS One. 2015;10(12):e0143880.",
    "doi:10.1371/journal.pone.0143880. PMID 26623647; PMCID PMC4666631.",
    sep = " "
  )
  vignette <- "Ohashi_2015_glucoseInsulin"
  units <- list(
    time = "min",
    dosing = "normalized glucose or insulin infusion (concentration per minute, divided by the subject's time-course maximum) into glucose_effective and insulin_pancreas",
    concentration = "dimensionless (each state is normalized to the subject's own blood glucose or insulin time-course maximum)"
  )
  dosing <- c("glucose_effective", "insulin_pancreas")

  compartmentData <- list(
    glucose = list(analyte = "Glucose", units = "normalized", specimen = "plasma", verified = TRUE),
    insulin = list(analyte = "Insulin", units = "normalized", specimen = "serum", verified = TRUE),
    glucose_effective = list(
      analyte = "Effective glucose for insulin secretion",
      units = "normalized",
      specimen = "not applicable",
      verified = TRUE
    ),
    insulin_pancreas = list(
      analyte = "Pancreatic secreted insulin",
      units = "normalized",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 50L,
    n_studies = 1L,
    age_range = "median 59.5 years (included T2DM subjects, S6 Table)",
    disease_state = "Type 2 diabetes mellitus (T2DM)",
    dose_range = paste(
      "Consecutive clamps: a 15-min glucose bolus (9622 mg/m^2) then a variable glucose",
      "infusion clamping plasma glucose at 200 mg/dL from 0-90 min (hyperglycemic clamp),",
      "followed from 100-220 min by human regular insulin at 40 mU/m^2/min with glucose",
      "clamped at 90 mg/dL (hyperinsulinemic-euglycemic clamp). Infusions are supplied to the",
      "model as normalized rate inputs."
    ),
    regions = "Japan (Kobe University Hospital, 2008-2014)",
    notes = paste(
      "Of 53 T2DM subjects initially fit, 3 were excluded as parameter outliers by adjusted",
      "outlyingness (Materials and Methods), leaving 50. Typical values are the medians of the",
      "per-subject estimates in S7 Table ('bestIndvs'). Model parameters are poorly identified",
      "for the fast pancreatic-transit constant k6 (lk_iappear), whose per-subject estimates",
      "range over several orders of magnitude; the median is retained for faithfulness and the",
      "X state is not at quasi-steady state for the T2DM median."
    )
  )

  paper_specific_compartments <- c("glucose_effective", "insulin_pancreas")

  paper_specific_parameters <- c("lk_gcirc", "lk_gpanc", "lk_gprod", "lksens", "lksec", "lk_iappear", "lkclin")

  ini({
    lk_gcirc <- log(0.121715)
    label("Effective-glucose-to-blood-glucose circulation rate constant k1 (1/min)") # S7 Table, median k1 of the 50 included T2DM subjects
    lk_gpanc <- log(0.497065)
    label("Blood-glucose-to-effective-glucose (pancreatic sensing) rate constant k2 (1/min)") # S7 Table, median k2 of the 50 included T2DM subjects
    lk_gprod <- log(0.0025393)
    label("Insulin-suppressible glucose production rate constant k3 (1/min)") # S7 Table, median k3 of the 50 included T2DM subjects
    lksens <- log(0.0917075)
    label("Insulin sensitivity: glucose- and insulin-facilitated uptake rate constant k4 (1/min)") # S7 Table, median k4 of the 50 included T2DM subjects
    lksec <- log(0.0049666)
    label("Insulin secretion rate constant k5 (1/min)") # S7 Table, median k5 of the 50 included T2DM subjects
    lk_iappear <- log(0.0595605)
    label("Pancreatic-to-systemic insulin appearance rate constant k6 (1/min)") # S7 Table, median k6 of the 50 included T2DM subjects; poorly identified, spans several orders of magnitude
    lkclin <- log(0.196060)
    label("Insulin clearance rate constant k7 (1/min)") # S7 Table, median k7 of the 50 included T2DM subjects
    ly0 <- log(1.91540)
    label("Initial effective glucose Y0 (unitless)") # S7 Table, median Y0 of the 50 included T2DM subjects
    lx0 <- log(0.132580)
    label("Initial pancreatic secreted insulin X0 (unitless)") # S7 Table, median X0 of the 50 included T2DM subjects

    addSd_Gc <- 0.0676382
    label("Additive residual SD on normalized blood glucose (unitless)") # Derived: median over T2DM subjects of the per-subject RMS normalized glucose residual (paper reports no error model; S7 RSS)
    addSd_Ic <- 0.0613805
    label("Additive residual SD on normalized blood insulin (unitless)") # Derived: median over T2DM subjects of the per-subject RMS normalized insulin residual (paper reports no error model; S7 RSS)
  })

  model({
    k1 <- exp(lk_gcirc)
    k2 <- exp(lk_gpanc)
    k3 <- exp(lk_gprod)
    k4 <- exp(lksens)
    k5 <- exp(lksec)
    k6 <- exp(lk_iappear)
    k7 <- exp(lkclin)

    # Ohashi 2015 Materials and Methods, "Mathematical model" (verbatim flux form).
    # influx G enters glucose_effective and influx I enters insulin_pancreas as
    # external clamp rate inputs (the paper's best-fit influx pattern), supplied via
    # the event table rather than as ODE terms here.
    d/dt(glucose) <- k1 * glucose_effective - k2 * glucose + k3 / (1 + insulin) - k4 * glucose * insulin
    d/dt(insulin) <- k6 * insulin_pancreas - k7 * insulin
    d/dt(glucose_effective) <- -k1 * glucose_effective + k2 * glucose
    d/dt(insulin_pancreas) <- k5 * glucose_effective - k6 * insulin_pancreas

    # Blood glucose and insulin start at their measured normalized fasting values.
    # These are data, not estimated parameters: the group-median normalized baseline
    # (fasting value / time-course maximum) over the included T2DM subjects (S6 Table).
    # Override per subject with rxSolve(inits = c(glucose = ..., insulin = ...)).
    glucose(0) <- 0.469093
    insulin(0) <- 0.0455199
    glucose_effective(0) <- exp(ly0)
    insulin_pancreas(0) <- exp(lx0)

    Gc <- glucose
    Ic <- insulin
    Gc ~ add(addSd_Gc)
    Ic ~ add(addSd_Ic)
  })
}
