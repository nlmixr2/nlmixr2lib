Wolie_2026_amoxicillin <- function() {
  description <- paste(
    "One-compartment population PK model for amoxicillin in healthy adult volunteers given a",
    "single 3 g oral dose with and without 1 g oral probenecid (Wolie 2026; n = 8, crossover):",
    "zero-order absorption directly into the central compartment after a lag time, oral",
    "bioavailability F = 0.77, linear elimination, and an exponential probenecid effect that",
    "lowers clearance from 18.71 to 11.12 L/h. Log-normal IIV on lag time, absorption duration,",
    "V and CL; proportional residual error. Oral doses are placed in `central` with rate = -2",
    "and ROUTE_ORAL = 1; intravenous infusions go into `central` with ROUTE_ORAL = 0, which",
    "switches off F and the lag. Under the fitted model V and CL are systemic (not apparent)",
    "values; the paper's intravenous target-attainment table additionally divides them by F",
    "(see the vignette).",
    sep = " "
  )
  reference <- paste(
    "Wolie ZT, Roberts JA, Wallis SC, Assefa GM, Seaton RA, Gilchrist M, Sime FB.",
    "Optimizing intravenous amoxicillin for outpatient parenteral antimicrobial therapy.",
    "JAC Antimicrob Resist. 2026;8(4):dlag165. doi:10.1093/jacamr/dlag165",
    "(Table 1 and Supplementary information S1). Concentration data from Barbhaiya R, Thin R,",
    "Turner P et al. Clinical pharmacological studies of amoxycillin: effect of probenecid.",
    "Br J Vener Dis. 1979;55:211-3. doi:10.1136/sti.55.3.211",
    sep = " "
  )
  vignette <- "Wolie_2026_amoxicillin"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  covariateData <- list(
    CONMED_PROBENECID = list(
      description = "Probenecid co-administration (1) vs amoxicillin alone (0)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (amoxicillin alone)",
      notes = paste(
        "Wolie 2026 treatment-group covariate G: G = 1 when a single 1 g oral probenecid dose",
        "was co-administered with the 3 g oral amoxicillin dose, G = 0 for amoxicillin alone",
        "(Results, CL equation). It enters clearance only, as CL = CLpop * exp(beta * G); the",
        "paper tested V as well but retained the CL effect only (Supplementary information S1).",
        "Per-occasion in the source crossover design (each subject contributed one period of each",
        "arm in alternating weeks). The paper's dosing simulations apply G = 1 for 1 g probenecid",
        "once daily throughout; a 2 g once-daily scenario was simulated outside the fitted model",
        "(see the vignette).",
        sep = " "
      ),
      source_name = "G (treatment group)"
    ),
    ROUTE_ORAL = list(
      description = "Oral dose (1) vs intravenous infusion (0)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (intravenous infusion into central; F = 1, no lag)",
      notes = paste(
        "The fitted data were oral only, so ROUTE_ORAL = 1 reproduces the estimation model:",
        "bioavailability F and the absorption lag apply to the dose placed in `central`, and a",
        "rate = -2 dose record reads the modelled zero-order duration. ROUTE_ORAL = 0 is the",
        "intravenous use the paper simulates (Table 2): F = 1 and no lag, with the infusion",
        "duration taken from the dose record. Not a source column -- the paper switches route",
        "by the Simulx administration. Hold it constant within a subject.",
        sep = " "
      ),
      source_name = "(route of administration; not a source data column)"
    )
  )

  compartmentData <- list(
    central = list(analyte = "amoxicillin", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 8,
    n_studies = 1,
    age_range = "22-26 years",
    weight_range = "60-80 kg",
    disease_state = "healthy adult volunteers",
    dose_range = paste(
      "single 3 g oral amoxicillin dose alone and with 1 g oral probenecid, in alternating weeks",
      sep = " "
    ),
    notes = paste(
      "Individual concentration-time data were taken from the previously published crossover",
      "study of Barbhaiya 1979 (Wolie 2026 Methods, 'Data sources and study population'):",
      "eight participants, each receiving amoxicillin alone and amoxicillin plus probenecid,",
      "8 samples per period between 0.5 and 8 h (128 concentrations). Sex and race are not",
      "reported.",
      sep = " "
    )
  )

  ini({
    # Structural parameters, Wolie 2026 Table 1 'Population estimates'.
    ltlag <- log(0.22); label("Absorption lag time (h)") # Table 1 'Tlag_pop' = 0.22
    ld1 <- log(2.68); label("Zero-order absorption duration (h)") # Table 1 'Tk0_pop (h)' = 2.68
    # Table 1 'F_pop' = 0.77; logit-normal in Monolix (Supplementary information S1)
    logitfdepot <- log(0.77 / (1 - 0.77)); label("Oral bioavailability, logit scale (unitless)")
    # Table 1 labels V and CL 'V_pop/F' and 'Cl_pop/F', but F was estimated as a
    # separate parameter that scales the oral dose; the Figure 3a population
    # predictions reproduce only with F applied on top of these values, so they
    # are systemic volume and clearance (see the vignette).
    lvc <- log(49.23); label("Volume of distribution (L)") # Table 1 'V_pop/F (L)' = 49.23
    lcl <- log(18.71); label("Clearance, amoxicillin alone (L/h)") # Table 1 'Cl_pop/F(G = 0) (L/h)' = 18.71
    # Table 1 'Cl_pop/F(G = 1) (L/h)' = 11.12; beta = log(11.12 / 18.71) = -0.5203
    cov_conmed_probenecid_cl <- log(11.12 / 18.71); label("Probenecid effect on log CL (unitless)")

    # IIV. Monolix reports omega as the SD of the log-scale random effect, so the
    # variances are the squares. No IIV on F was estimated.
    etaltlag ~ 0.2209 # Table 1 'IIV_ Tlag' = 0.47; 0.47^2
    etald1 ~ 0.0676 # Table 1 'IIV_Tko' = 0.26; 0.26^2
    etalvc ~ 0.0841 # Table 1 'IIV_V' = 0.29; 0.29^2
    etalcl ~ 0.01 # Table 1 'IIV_CL' = 0.1; 0.1^2

    propSd <- 0.14; label("Proportional residual error (fraction)") # Table 1 'Proportional (b)' = 0.14
  })

  model({
    tlag <- exp(ltlag + etaltlag)
    d1 <- exp(ld1 + etald1)
    fdepot <- expit(logitfdepot)
    vc <- exp(lvc + etalvc)
    # Results: CLj = CLpop * exp(beta_CL,GROUP * G) * exp(eta_CL)
    cl <- exp(lcl + cov_conmed_probenecid_cl * CONMED_PROBENECID + etalcl)
    kel <- cl / vc

    d/dt(central) <- -kel * central

    # Oral (ROUTE_ORAL = 1): Monolix zero-order input of F * dose straight into
    # the central compartment over d1, starting tlag after the dose; give the
    # dose record rate = -2 so that dur() is read. Intravenous (ROUTE_ORAL = 0):
    # the full dose with no lag, infused at the rate on the dose record.
    f(central) <- ROUTE_ORAL * fdepot + (1 - ROUTE_ORAL)
    alag(central) <- ROUTE_ORAL * tlag
    dur(central) <- d1

    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
