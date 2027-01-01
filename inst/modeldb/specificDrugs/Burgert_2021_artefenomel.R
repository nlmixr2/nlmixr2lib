Burgert_2021_artefenomel <- function() {
  description <- paste(
    "Population PK / PD model of the synthetic ozonide antimalarial artefenomel",
    "(OZ439) in malaria-naive adults inoculated with Plasmodium falciparum (3D7)",
    "blood-stage parasites (induced blood-stage malaria / volunteer infection",
    "study), after single oral doses of 100, 200 or 500 mg (Burgert 2021,",
    "cohorts 4-6; PK kindly provided by MMV). PK is two-compartment with",
    "first-order absorption and an absorption lag, plus an empirical power",
    "effect of the administered dose on apparent clearance. PD is the paper's",
    "exponential within-host growth model (model i): parasite density grows at a",
    "fixed net rate pgr and is reduced by a Hill-type drug-induced death rate",
    "driven by the plasma concentration. The paper's selected mechanistic model",
    "(model S, a discrete age-structured difference equation) cannot be",
    "expressed as an ODE and is not packaged; see the vignette."
  )
  reference <- paste(
    "Burgert L, Zaloumis S, Dini S, Marquart L, Cao P, Cherkaoui M, Gobeau N,",
    "McCarthy J, Simpson JA, Mohrle JJ, Penny MA. Parasite-Host Dynamics",
    "throughout Antimalarial Drug Development Stages Complicate the Translation",
    "of Parasite Clearance. Antimicrob Agents Chemother. 2021;65(5):e01539-20.",
    "doi:10.1128/AAC.01539-20."
  )
  vignette <- "Burgert_2021_antimalarial_clearance"
  units <- list(time = "h", dosing = "mg", concentration = "ug/mL")
  dosing <- "depot"

  compartmentData <- list(
    depot = list(analyte = "artefenomel", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "artefenomel", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "artefenomel", units = "mg", specimen = "tissue", verified = TRUE),
    parasites = list(
      analyte = "Plasmodium falciparum (3D7) blood-stage parasites (qPCR)",
      units = "parasites/mL",
      specimen = "whole blood",
      verified = TRUE
    )
  )

  covariateData <- list(
    DOSE_ARTEFENOMEL_MG = list(
      description = "Administered single oral artefenomel dose",
      units = "mg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-fixed per subject (100, 200 or 500 mg). Enters as an empirical",
        "power effect on apparent clearance,",
        "CL/F = 57.6 * (DOSE_ARTEFENOMEL_MG / 200)^cov_dose_cl, describing the",
        "dose-dependent exposure of OZ439. The Monolix reference dose is 200 mg",
        "(the balanced-design median of the 24 single-dose subjects), so lcl is",
        "CL/F at 200 mg; this differs from the 500 mg reference the McCarthy",
        "2016 / Andrews 2021 artefenomel models use."
      ),
      source_name = "DOSELEVEL"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 24L,
    n_studies = 1L,
    disease_state = paste(
      "Malaria-naive healthy adults inoculated intravenously with about",
      "1,800-2,800 P. falciparum (3D7)-infected erythrocytes (induced",
      "blood-stage malaria / volunteer infection study)"
    ),
    dose_range = paste(
      "Single oral dose 7-9 days after inoculation: 100 mg (n = 8, cohort 4),",
      "200 mg (n = 8, cohort 5) or 500 mg (n = 8, cohort 6)"
    ),
    regions = "Australia (QIMR Berghofer, Brisbane; ACTRN12612000814875)",
    notes = paste(
      "Drug-effect parameters were estimated in a Bayesian hierarchical",
      "framework (RStan) with the individual parasite-growth and PK parameters",
      "fixed. Parasite growth (model i) was calibrated on 177 volunteers in 27",
      "cohorts (McCarthy / QIMR VIS). PK and PD were fitted sequentially, the PD",
      "with the individual PK parameters; measurements below the 111 parasites/mL",
      "LLOQ were handled with the M3 method."
    )
  )

  ini({
    # ---- PK: OZ439 (Supplemental Data Set S1, OZ439 population estimates) ---
    lka <- log(0.207); label("First-order absorption rate constant ka (1/h)") # OZ439_pop 'ka_pop' = 0.207 (RSE 6.67%)
    lcl <- log(57.6); label("Apparent clearance CL/F at the 200 mg reference dose (L/h)") # OZ439_pop 'CL_pop' = 57.6 (RSE 7.05%); reference dose 200 mg
    cov_dose_cl <- -0.371; label("Power coefficient of administered dose on apparent clearance (unitless)") # OZ439_pop 'beta_CL_tDOSELEVEL' = -0.371 (RSE 26.5%); CL/F = CL_pop * (DOSE/200)^cov_dose_cl
    lvc <- log(139); label("Apparent central volume V1 (L)") # OZ439_pop 'V1_pop' = 139 (RSE 9.13%)
    lq <- log(9.89); label("Apparent intercompartmental clearance Q (L/h)") # OZ439_pop 'Q1_pop' = 9.89 (RSE 5.42%)
    lvp <- log(768); label("Apparent peripheral volume V2 (L)") # OZ439_pop 'V2_pop' = 768 (RSE 10.8%)
    ltlag <- log(0.416); label("Absorption lag time Tlag1 (h)") # OZ439_pop 'Tlag1_pop' = 0.416 (RSE 3.09%)

    # ---- PD: exponential growth model i (equations 10-12) ------------------
    lkgrow <- fixed(log(0.0649)); label("Net exponential parasite growth rate pgr (1/h)") # Figure 3b / Results 'growth rate rp of 0.0649 (1/h) (0.0620 to 0.0678)'; fixed in the drug-effect step
    lec50 <- fixed(log(0.003)); label("Artefenomel concentration at half-maximal parasite death EC50 (ug/mL)") # Figure S12b population median (digitised by the maintainers); approx 0.003 ug/mL
    lemax <- fixed(log(0.155)); label("Maximum drug-induced parasite death rate Emax (1/h)") # Figure S12b population median (digitised by the maintainers); approx 0.155 1/h
    hill <- fixed(5); label("Hill coefficient gamma of the concentration-death relationship (unitless)") # Table S3: OZ439 model i, direct effect, hill = 5 selected by WAIC (807)
    lrbase_parasites <- fixed(log(1800 / 5000)); label("Parasite density at inoculation, time 0 (parasites/mL)") # Table 1 inoculum 1,800 viable parasites in about 5 L blood (5e9 RBCs/mL)

    # ---- IIV: variance = omega^2 (Monolix lognormal SDs) -------------------
    etalka ~ 0.046656 # OZ439_pop 'omega_ka' = 0.216; 0.216^2
    etalcl ~ 0.103684 # OZ439_pop 'omega_CL' = 0.322; 0.322^2
    etalvp ~ 0.142884 # OZ439_pop 'omega_V2' = 0.378; 0.378^2 (IIV on the peripheral volume)
    etaltlag ~ 0.015376 # OZ439_pop 'omega_Tlag1' = 0.124; 0.124^2

    # ---- Residual error ----------------------------------------------------
    propSd <- 0.2; label("Proportional residual error on artefenomel concentration (fraction)") # NOT reported for OZ439 (no error row in Data Set S1); nominal value, see vignette Errata
    expSd_parasites <- 0.5; label("Log-scale additive residual error on parasite density, SD in natural-log units (unitless)") # NOT reported for model i (M3 Bayesian fit); nominal value, see vignette Errata
  })
  model({
    # ---- Individual PK parameters ------------------------------------------
    ka <- exp(lka + etalka)
    cl <- exp(lcl + cov_dose_cl * log(DOSE_ARTEFENOMEL_MG / 200) + etalcl)
    vc <- exp(lvc)
    q <- exp(lq)
    vp <- exp(lvp + etalvp)
    tlag <- exp(ltlag + etaltlag)

    # ---- Individual PD parameters ------------------------------------------
    kgrow <- exp(lkgrow)
    ec50 <- exp(lec50)
    emax <- exp(lemax)
    rbase_parasites <- exp(lrbase_parasites)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # ---- PK: first-order absorption with lag -------------------------------
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    alag(depot) <- tlag

    # Dose in mg and volume in L give mg/L = ug/mL, matching the EC50 units.
    Cc <- central / vc

    # ---- PD: exponential growth minus Hill-type kill (model i, eq. 10-12) ---
    #   dP/dt = (pgr - E) * P ;  E = Emax * C^gamma / (EC50^gamma + C^gamma)
    #   P(0) = inoculum / blood volume at the time of inoculation
    netkill <- emax * Cc^hill / (ec50^hill + Cc^hill)
    d/dt(parasites) <- (kgrow - netkill) * parasites
    parasites(0) <- rbase_parasites

    Cc ~ prop(propSd)
    parasites ~ lnorm(expSd_parasites)
  })
}
