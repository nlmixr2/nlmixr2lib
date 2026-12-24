Ohta_2014_tocilizumab <- function() {
  description <- "Two-compartment population PK model for subcutaneous tocilizumab in Japanese adults with rheumatoid arthritis (Ohta 2014, MATSURI study): first-order absorption with estimated ka and bioavailability on top of the Frey 2010 intravenous disposition model (parallel linear and Michaelis-Menten elimination from the central compartment), with disposition parameters fixed at their published values."
  reference <- "Ohta S, Tsuru T, Terao K, Mogi S, Suzaki M, Shono E, Ishida Y, Tarumi E, Imai M. Mechanism-based approach using a biomarker response to evaluate tocilizumab subcutaneous injection in patients with rheumatoid arthritis with an inadequate response to synthetic DMARDs (MATSURI study). J Clin Pharmacol. 2014;54(1):109-119. doi:10.1002/jcph.185"
  vignette <- "Ohta_2014_tocilizumab"
  units <- list(time = "day", dosing = "mg", concentration = "ug/mL")

  compartmentData <- list(
    depot = list(analyte = "tocilizumab", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "tocilizumab", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "tocilizumab", units = "mg", specimen = "serum", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 32L,
    n_studies = 1L,
    age_range = "20-75 years (inclusion criterion); arm means 52-59 years",
    weight_range = "arm means 53.5-58.9 kg (SD 10.6-13.3)",
    sex_female_pct = 69,
    race_ethnicity = c(Japanese = 100),
    disease_state = "Active rheumatoid arthritis (1987 ACR criteria, duration >= 6 months) with inadequate response to synthetic DMARDs or immunosuppressants; ESR >= 30 mm/h or CRP >= 1.0 mg/dL.",
    dose_range = "Subcutaneous tocilizumab 81 mg every 2 weeks (n = 8), 162 mg every 2 weeks (n = 12) or 162 mg weekly (n = 12) for 24 weeks, abdominal injection.",
    regions = "Japan",
    notes = "MATSURI phase 1/2 open-label dose-escalation study (Ohta 2014 Methods; Table 1). 22/32 female (8/8, 8/12, 6/12 by arm). Only ka and F were estimated from MATSURI serum concentrations; all disposition, disposition-IIV and residual-error parameters were fixed at the Frey 2010 values (Table S1 footnote a). Table S1 lists no covariate effects, so the Frey 2010 typical values (reference subject: male, BSA 1.8 m^2) apply to every subject; Frey 2010 covariates are not part of this model (use Frey_2010_tocilizumab for them). Free serum tocilizumab assayed by sIL-6R-capture ELISA, LLOQ 0.1 ug/mL."
  )

  ini({
    # Absorption parameters estimated from MATSURI (Ohta 2014 Table S1, 'Fixed Effect').
    lka <- log(0.156); label("First-order SC absorption rate constant ka (1/day)") # Table S1 'Ka, /day' = 0.156
    lfdepot <- log(0.745); label("Absolute SC bioavailability F (fraction)") # Table S1 'F' = 0.745

    # Disposition parameters fixed at the Frey 2010 values (Table S1 footnote a,
    # 'Estimate was referenced previously'; Methods cite Frey 2010, ref 27).
    lcl <- fixed(log(0.3)); label("Linear clearance CL (L/day)") # Table S1 'CL, L/day' = 0.3 (fixed)
    lvc <- fixed(log(3.5)); label("Central volume of distribution Vc (L)") # Table S1 'Vc, L' = 3.5 (fixed)
    lq <- fixed(log(0.2)); label("Inter-compartmental clearance Q (L/day)") # Table S1 'Q, L' = 0.2 (fixed; unit misprinted as L, see vignette Errata)
    lvp <- fixed(log(2.9)); label("Peripheral volume of distribution Vp (L)") # Table S1 'Vp, L' = 2.9 (fixed)
    lvmax <- fixed(log(7.5)); label("Maximum Michaelis-Menten elimination rate Vmax (mg/day)") # Table S1 'VM, mg/day' = 7.5 (fixed)
    lkm <- fixed(log(2.7)); label("Michaelis-Menten constant Km (ug/mL)") # Table S1 'KM, ug/mL' = 2.7 (fixed)

    # IIV reported as CV%; log-normal variance omega^2 = log(1 + CV^2).
    etalka ~ log(1 + 0.38^2) # Table S1 'VAR(eta Ka), CV%' = 38
    etalfdepot ~ log(1 + 0.26^2) # Table S1 'VAR(eta F), CV%' = 26

    # Disposition IIV block fixed at Frey 2010 (Table S1 footnote a).
    # Variances: CL 39%, V1 37%, V2 66%, VM 54% CV; correlations r(CL,V1) = 0.6,
    # r(CL,V2) = -0.1, r(CL,VM) = -0.5, r(V1,V2) = 0.5, r(V1,VM) = 0.2,
    # r(V2,VM) = 0.2. Covariance = r * sqrt(omega_i^2 * omega_j^2).
    etalcl + etalvc + etalvp + etalvmax ~ fixed(c(
      log(1 + 0.39^2),
      0.6 * sqrt(log(1 + 0.39^2) * log(1 + 0.37^2)), log(1 + 0.37^2),
      -0.1 * sqrt(log(1 + 0.39^2) * log(1 + 0.66^2)), 0.5 * sqrt(log(1 + 0.37^2) * log(1 + 0.66^2)), log(1 + 0.66^2),
      -0.5 * sqrt(log(1 + 0.39^2) * log(1 + 0.54^2)), 0.2 * sqrt(log(1 + 0.37^2) * log(1 + 0.54^2)), 0.2 * sqrt(log(1 + 0.66^2) * log(1 + 0.54^2)), log(1 + 0.54^2)
    )) # Table S1 IIV rows for CL, V1, V2, VM and the six COV r rows (all footnote a)

    # Residual error fixed at Frey 2010 (Table S1 footnote a). The Table S1 row
    # labels carry swapped sigma subscripts; the row names and units are used.
    propSd <- fixed(0.22); label("Proportional residual error (fraction)") # Table S1 'Proportional (sigma add), %' = 22 (fixed)
    addSd <- fixed(2.4); label("Additive residual error (ug/mL)") # Table S1 'Additive (sigma prop), ug/mL' = 2.4 (fixed)
  })
  model({
    ka <- exp(lka + etalka)
    fdepot <- exp(lfdepot + etalfdepot)
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    q <- exp(lq)
    vp <- exp(lvp + etalvp)
    vmax <- exp(lvmax + etalvmax)
    km <- exp(lkm)

    # Concentration in ug/mL: central in mg, volume in L (1 mg/L = 1 ug/mL).
    Cc <- central / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot -
      (cl / vc) * central -
      vmax * Cc / (km + Cc) -
      (q / vc) * central +
      (q / vp) * peripheral1
    d/dt(peripheral1) <- (q / vc) * central - (q / vp) * peripheral1

    f(depot) <- fdepot

    Cc ~ add(addSd) + prop(propSd)
  })
}
