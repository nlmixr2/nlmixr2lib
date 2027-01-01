Kane_2022_posaconazole_adult <- function() {
  description <- "Two-compartment PK model with saturable (Michaelis-Menten) clearance for single intravenous posaconazole doses of 50-300 mg in healthy adults, fitted by Kane 2022 (PAGE poster, Figure 1) to the dose-escalation profiles published by Kersemaekers 2015. Clearance CL = CLsat * Km / (Km + C). Typical-value model: no between-subject variability was reported for this fit (IIV fixed to zero); proportional residual error. This adult fit motivated the saturable clearance of the authors' paediatric model (Kane_2022_posaconazole)."
  reference <- "Kane Z, Cheng I, McGarrity O, Chiesa R, Klein N, Cortina-Borja M, Standing J, Gastine S. Model based estimation of posaconazole tablet and suspension oral bioavailability using real world electronic health record (EHR) and therapeutic drug monitoring (TDM) data in children. PAGE 30 (2022) Abstr 10195 [www.page-meeting.org/?abstract=10195]."
  vignette <- "Kane_2022_posaconazole"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")
  dosing <- "central"

  compartmentData <- list(
    central = list(analyte = "posaconazole", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "posaconazole", units = "mg", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_studies = 1L,
    disease_state = "Healthy adult volunteers (Kersemaekers 2015 intravenous dose-escalation study)",
    dose_range = "Single intravenous doses of 50, 100, 150, 200 and 300 mg (poster Figure 1A panels)",
    notes = "Fitted by Kane 2022 to the published intravenous dose-escalation concentration-time data of Kersemaekers WM, et al. Antimicrob Agents Chemother 2015;59:1246-51 (one profile per dose level in poster Figure 1A). BMI range 19-35 kg/m^2 (abstract Results). The number of subjects and the infusion duration are not given in the abstract or poster. The saturable clearance model was preferred over linear clearance (-deltaOFV = 35 for 1 df)."
  )

  ini({
    lclmax <- log(12.11); label("Maximum clearance CLsat at C << Km (L/h)") # poster Figure 1B inset 'CLsat (L/h)' 12.11 (RSE 4.5%); abstract 12 L/hr (RSE 4.3%)
    lkm <- log(0.49); label("Concentration at half-maximal clearance Km (mg/L)") # Figure 1B inset 'Km (mg/L)' 0.49 (RSE 13.3%); abstract 0.5 mg/L (RSE 13.2%)
    lvc <- log(96.8); label("Central volume of distribution V1 (L)") # Figure 1B inset 'V1 (L)' 96.8 (RSE 11.2%)
    lq <- log(47.84); label("Intercompartmental clearance Q (L/h)") # Figure 1B inset 'Q (L/hr)' 47.84 (RSE 12.2%)
    lvp <- log(163.37); label("Peripheral volume of distribution V2 (L)") # Figure 1B inset 'V2 (L)' 163.37 (RSE 7.6%)

    # No IIV reported for the adult fit (Figure 1B inset lists none).
    etalclmax ~ fixed(0)
    etalvc ~ fixed(0)

    propSd <- 0.18; label("Proportional residual error SD (fraction)") # Figure 1B inset 'Prop Error' 18% (RSE 23.8%)
  })

  model({
    clmax <- exp(lclmax + etalclmax)
    km <- exp(lkm)
    vc <- exp(lvc + etalvc)
    q <- exp(lq)
    vp <- exp(lvp)

    k12 <- q / vc
    k21 <- q / vp

    # Saturable clearance CL = CLsat * Km / (Km + C) (poster Figure 1B).
    Cc <- central / vc
    cl <- clmax * km / (km + Cc)

    d/dt(central) <- -cl * Cc - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    Cc ~ prop(propSd)
  })
}
