DAmbrosio_2024_vedolizumab <- function() {
  description <- paste(
    "Two-compartment (central blood, peripheral blood) vedolizumab PK model with",
    "first-order elimination from the PERIPHERAL compartment, a direct sigmoid Emax",
    "suppression of intestinal MAdCAM-1 by the peripheral concentration, and two",
    "log-linear regressions linking the central concentration to fecal Roseburia",
    "relative abundance and colonic mucosal permeability to FITC-dextran 4 kDa, in",
    "adults with ulcerative colitis or Crohn's disease (D'Ambrosio 2024).",
    "Deterministic model (no IIV, no residual error)."
  )
  reference <- paste(
    "D'Ambrosio A, Altomare A, Boscarino T, Gori M, Balestrieri P, Putignani L,",
    "Del Chierico F, Carotti S, Cicala M, Guarino MPL, Piemonte V. Mathematical",
    "Modeling of Vedolizumab Treatment's Effect on Microbiota and Intestinal",
    "Permeability in Inflammatory Bowel Disease Patients. Bioengineering (Basel).",
    "2024;11(7):710. doi:10.3390/bioengineering11070710 (PMID 39061792, PMC11274165)."
  )
  vignette <- "DAmbrosio_2024_vedolizumab"
  units <- list(time = "day", dosing = "mg", concentration = "mg/L")

  covariateData <- list()

  compartmentData <- list(
    central = list(analyte = "vedolizumab", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "vedolizumab", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 11L,
    n_studies = 1L,
    sex_female_pct = NA_real_,
    disease_state = paste(
      "Moderately to severely active inflammatory bowel disease: 7 ulcerative colitis",
      "and 4 Crohn's disease; 6 biologic-naive and 5 previously treated with anti-TNF",
      "agents (Table 2)."
    ),
    dose_range = paste(
      "Vedolizumab 300 mg IV at weeks 0, 2 and 6, then every 8 weeks to week 52.",
      "The published simulations start from a central concentration of 60 mg/L at time",
      "zero with no further doses."
    ),
    regions = "Italy (Fondazione Policlinico Universitario Campus Bio-Medico, Rome)",
    notes = paste(
      "The 11 patients (and 11 healthy controls) supplied only the Roseburia abundance and",
      "FD4 permeability means at weeks 0, 24 and 52 used for the two regressions",
      "(Equations 5 and 6; Tables 4-5, Figure 4). The PK and MAdCAM-1 parameters come",
      "from the Rosario 2015 population PK-PD model, Battat 2019 serum MAdCAM-1, and two",
      "values the authors set to fit published vedolizumab concentrations (Xie 2023) and",
      "MAdCAM-1 data (Battat 2019) (Table 3). Age, weight and sex are not reported."
    )
  )

  ini({
    # Table 3. The paper prints rate units as 'L/g' and 'g-1' (Italian 'giorno'): they are
    # per day, consistent with Rosario 2015 Q = 0.12 L/day and with the day axis of Figure 11.
    lq <- fixed(log(0.12)); label("Blood flow rate between central and peripheral blood, Qb (L/day)") # Table 3 'Blood flow rate Qb = 0.12', from Rosario 2015
    lvc <- fixed(log(3.12)); label("Central blood compartment volume, V1 (L)") # Table 3 'V1 = 3.12', from Rosario 2015
    lvp <- fixed(log(1.65)); label("Peripheral blood compartment volume, V2 (L)") # Table 3 'V2 = 1.65', from Rosario 2015
    lkel <- log(0.0368); label("First-order elimination rate constant from the peripheral compartment, K (1/day)") # Table 3 'Vedolizumab kinetic constant K = 0.0368', This Work

    # Equation 4 (MAdCAM-1 driven by the peripheral concentration C2)
    lrbase_madcam <- fixed(log(2.23e-2)); label("Drug-free intestinal MAdCAM-1 concentration, M0 (mg/L)") # Table 3 'M0 = 2.23e-2 mg/L', from Battat 2019 (baseline sMAdCAM-1 22.3 ng/mL)
    lemax <- fixed(log(0.956)); label("Maximum fractional suppression of MAdCAM-1, Emax (fraction)") # Table 3 'Emax = 0.956', from Rosario 2015
    lec50 <- fixed(log(0.093)); label("Peripheral concentration giving half-maximal MAdCAM-1 suppression, E50 (mg/L)") # Table 3 'E50 = 0.093 mg/L', from Rosario 2015
    hill <- 0.3512; label("Hill coefficient of MAdCAM-1 suppression, gamma (unitless)") # Table 3 'gamma = 0.3512', This Work

    # Equations 5 and 6: regressions on the natural log of the central concentration in mg/mL
    e0_roseburia <- 2.4967e-2; label("Roseburia relative abundance at a central concentration of 1 mg/mL (fraction)") # Eq. 5 intercept 2.4967e-2
    slope_drug_roseburia <- -0.5750e-3; label("Change in Roseburia relative abundance per unit ln(central concentration in mg/mL) (fraction)") # Eq. 5 slope -0.5750e-3
    e0_perm <- 0.9885e-6; label("Mucosal FD4 permeability at a central concentration of 1 mg/mL (cm^2/s)") # Eq. 6 intercept 0.9885e-6
    slope_drug_perm <- 0.0370e-6; label("Change in mucosal FD4 permeability per unit ln(central concentration in mg/mL) (cm^2/s)") # Eq. 6 slope 0.0370e-6
  })

  model({
    q <- exp(lq)
    vc <- exp(lvc)
    vp <- exp(lvp)
    kel <- exp(lkel)
    rbase_madcam <- exp(lrbase_madcam)
    emax <- exp(lemax)
    ec50 <- exp(lec50)

    # Vedolizumab concentrations in central (C1) and peripheral (C2) blood, mg/L
    Cc <- central / vc
    Cp <- peripheral1 / vp

    # Equations 2-3 written for amounts: dC1/dt = Qb/V1 (C2 - C1);
    # dC2/dt = Qb/V2 (C1 - C2) - K C2, so elimination leaves the peripheral compartment.
    d/dt(central) <- q * (Cp - Cc)
    d/dt(peripheral1) <- q * (Cc - Cp) - kel * peripheral1

    # Equation 4, printed as 'M(t) - 1 = M0 [...]'; the form that reproduces Figure 11c is
    # M(t) = M0 [1 - Emax C2^gamma / (E50^gamma + C2^gamma)] with C2 in mg/L.
    madcam <- rbase_madcam * (1 - emax * Cp^hill / (ec50^hill + Cp^hill))

    # Equations 5-6 use the natural log of C1 in mg/mL (Figure 12 rules out log10).
    roseburia <- e0_roseburia + slope_drug_roseburia * log(Cc / 1000)
    perm <- e0_perm + slope_drug_perm * log(Cc / 1000)
  })
}
