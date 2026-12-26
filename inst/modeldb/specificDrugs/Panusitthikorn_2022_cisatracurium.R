Panusitthikorn_2022_cisatracurium <- function() {
  description <- paste(
    "One-compartment intravenous bolus pharmacokinetic model for total plasma",
    "cisatracurium in critically ill intubated adult ICU patients with",
    "respiratory failure (predominantly ARDS) receiving a single 0.2 mg/kg",
    "ideal body weight loading dose (Panusitthikorn 2022, Table 3).",
    "Panusitthikorn 2022 fitted each of the 10 patients individually in",
    "Phoenix WinNonlin v8.0 (no population mixed-effects model) and selected",
    "a one-compartment structure over a two-compartment alternative by AIC",
    "(mean AIC 134.02 vs 139.5, p < 0.001; two-compartment fits failed in",
    "3 of 10 patients). Reported arithmetic mean +/- SD estimates across the",
    "10 individual fits are CL = 154.49 +/- 67.61 mL/min (2.74 +/- 0.87",
    "mL/min/kg) and Vdss = 5.97 +/- 2.41 L (0.11 +/- 0.04 L/kg). Because no",
    "population random-effects or residual-error model was estimated, CL and",
    "Vdss are fixed at the published arithmetic means with no between-subject",
    "variability and additive residual SD fixed at zero (typical-value",
    "simulation). No structural PK model was reported for laudanosine and no",
    "PK/PD model was fitted for neuromuscular blockade."
  )
  reference <- paste(
    "Panusitthikorn P, Suthisisang C, Tangsujaritvijit V, Nosoongnoen W,",
    "Dilokpattanamongkol P. Pharmacokinetics and pharmacodynamics studies of",
    "a loading dose of cisatracurium in critically ill patients with",
    "respiratory failure. BMC Anesthesiol. 2022;22:32.",
    "doi:10.1186/s12871-022-01571-2. PMID: 35065599; PMCID: PMC8783433."
  )
  vignette <- "Panusitthikorn_2022_cisatracurium"
  dosing <- "central"
  units <- list(time = "min", dosing = "mg", concentration = "ng/mL")

  compartmentData <- list(
    central = list(
      analyte = "cisatracurium",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = 10L,
    n_studies = 1L,
    age_range = "35-83 years",
    age_mean = "57 +/- 18 years",
    weight_range = "34.4-70.5 kg",
    weight_mean = "55.7 +/- 11.1 kg",
    bmi_range = "13.78-23.02 kg/m^2",
    bmi_mean = "20.37 +/- 3 kg/m^2",
    height_mean = "164.8 +/- 8.1 cm",
    sex_female_pct = 20,
    disease_state = paste(
      "Critically ill intubated medical ICU adults with respiratory failure",
      "requiring neuromuscular blockade (8/10 ARDS, 1 facilitate procedure,",
      "1 PEEP titration); all 10 had sepsis (5 septic shock) and",
      "hypoalbuminemia (albumin 1.46-2.47 g/dL, mean 1.93 +/- 0.30 g/dL);",
      "APACHE II 16-35 (mean 25 +/- 8)."
    ),
    dose_range = paste(
      "Single IV bolus loading dose of 0.2 mg/kg ideal body weight",
      "cisatracurium (Nimbex); actual administered doses 7-14 mg (mean",
      "11.20 +/- 2.10 mg, Table 1)."
    ),
    regions = "Thailand (single-centre medical ICU, Ramathibodi Hospital, Mahidol University)",
    notes = paste(
      "Demographics and clinical diagnoses in Table 1; laboratory, body",
      "temperature, and arterial blood gas summaries in Table 2 and",
      "Additional files 1-2 (Tables S1-S2). Arterial blood samples were",
      "collected pre-dose and at 1, 5, 10, 12, 15, 20, 30, and 60 min after",
      "the IV bolus (individual cisatracurium and laudanosine profiles in",
      "Additional files 3-4, Tables S3-S4). Individual one-compartmental PK",
      "parameters (Table 3) were estimated per subject in Phoenix WinNonlin",
      "v8.0 without covariates; post-hoc univariate correlations with",
      "albumin, pCO2, respiratory alkalosis, and patient characteristics are",
      "reported in Table 4 and Additional file 5 (Tables S5-S6)."
    )
  )

  ini({
    # Arithmetic means of the 10 individual one-compartment IV bolus fits
    # estimated in Phoenix WinNonlin v8.0 (Panusitthikorn 2022 Table 3).
    # No population mixed-effects model or residual error was reported.
    lcl <- fixed(log(154.49)); label("Total plasma clearance CL, mean of 10 individual fits (mL/min)") # Table 3, Mean +/- SD: CL = 154.49 +/- 67.61 mL/min
    lvc <- fixed(log(5.97)); label("Volume of distribution at steady state Vdss, mean of 10 individual fits (L)") # Table 3, Mean +/- SD: Vdss = 5.97 +/- 2.41 L

    addSd <- fixed(0); label("Additive residual SD on plasma cisatracurium; not reported (ng/mL)") # Not reported in Panusitthikorn 2022; unweighted individual fits
  })

  model({
    cl <- exp(lcl)
    vc <- exp(lvc)

    # Convert CL from mL/min to L/min (divide by 1000) to match vc (L) -> kel (1/min).
    kel <- (cl / 1000) / vc

    # One-compartment IV bolus PK (amount in mg, time in min).
    d/dt(central) <- -kel * central

    # Convert central / vc from mg/L (= ug/mL) to ng/mL (multiply by 1000).
    Cc <- 1000 * central / vc
    Cc ~ add(addSd)
  })
}
