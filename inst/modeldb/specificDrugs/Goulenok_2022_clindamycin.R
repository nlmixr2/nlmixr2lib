Goulenok_2022_clindamycin <- function() {
  description <- paste(
    "Two-compartment population PK model with first-order absorption and linear",
    "elimination for oral clindamycin before and during rifampin",
    "co-administration in adults with staphylococcal osteoarticular infections",
    "(DALARI trial, NCT02782078; Goulenok 2022, PAGE 30 Abstr 10185). Oral",
    "clindamycin (1800 or 2400 mg/day in 3 divided doses q8h) was sampled on",
    "Day 2 (without rifampin, OCC = 1) and Day 14 (with rifampin started 36 h",
    "after clindamycin, OCC = 2). Rifampin co-administration increases apparent",
    "clearance CL/F by exp(2.7) ~= 14.9-fold and intercompartmental clearance",
    "Q/F by exp(1.1) ~= 3.0-fold. Between-subject variability is carried on ka,",
    "V2/F, and CL/F (with ka-CL correlation -0.73), between-occasion variability",
    "on V1/F, Q/F, and CL/F, and combined additive plus proportional residual",
    "error."
  )
  reference <- paste(
    "Goulenok T, Seurat J, De la Selle A, Jullien V, Leflon-Guibout V,",
    "Grall N, Lescure FX, Lepeule R, Bertrand J, Fantin B, Burdet C,",
    "Lefort A. Rifampin co-administration with clindamycin can result in",
    "failure to reach the PKPD targets in staphylococcal osteoarticular",
    "infections. PAGE 30 (2022) Abstr 10185",
    "[www.page-meeting.org/?abstract=10185]."
  )
  vignette <- "Goulenok_2022_clindamycin"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    depot = list(
      analyte = "clindamycin",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "clindamycin",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "clindamycin",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list(
    CONMED_RIFAMPICIN = list(
      description = "Concomitant rifampin (rifampicin) administration indicator (1 = with rifampin, 0 = without rifampin)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (without rifampin)",
      notes = paste(
        "Time-varying across occasions: 0 on Day 2 (before rifampin",
        "introduction) and 1 on Day 14 (after rifampin was introduced 36 h",
        "after oral clindamycin start). Enters log-linearly on CL/F and Q/F",
        "per the poster Statistical Model box:",
        "log(theta_pik) = log(mu_p) + eta_pi + eta_pik + beta_p_RIFAM * I_RIFAM_ik."
      ),
      source_name = "I_RIFAM"
    ),
    OCC = list(
      description = "Integer pharmacokinetic sampling-occasion index (1 = Day 2 without rifampin, 2 = Day 14 with rifampin) for between-occasion variability on V1/F, Q/F, and CL/F",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = paste(
        "Time-varying within subject, constant within each sampling occasion.",
        "Each patient in the DALARI trial was their own control across two",
        "sampling occasions: OCC = 1 on Day 2 (without rifampin) and OCC = 2",
        "on Day 14 (with rifampin). Single-occasion simulations may hold",
        "OCC = 1 (or OCC = 2) throughout."
      ),
      source_name = "occasion (k)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 19L,
    n_studies = 1L,
    age_range = "adults (exact age range not reported in abstract or poster)",
    weight_range = "not reported in abstract or poster",
    sex_female_pct = NA_real_,
    race_ethnicity = "not reported in abstract or poster",
    disease_state = "Adults with staphylococcal osteoarticular infections (OAI) enrolled in the DALARI clinical trial (NCT02782078)",
    dose_range = "Oral clindamycin 1800 mg/day (low dose, 600 mg q8h) or 2400 mg/day (high dose, 800 mg q8h) in 3 daily administrations after initial IV antibiotic therapy; rifampin added 36 h after oral clindamycin start",
    regions = "France (three hospitals, 2017-2018; AP-HP sponsored)",
    sampling = "Plasma clindamycin measured on Day 2 (without rifampin, starting at dose 4) and Day 14 (with rifampin) at 0 (pre-dose), 1, 2, 4, and 6 h post-dose; assay LOQ = 0.05 mg/L.",
    mic_summary = "Median observed staphylococcal MIC = 0.047 mg/L (poster Results).",
    notes = paste(
      "Source is PAGE 30 (2022) Abstr 10185 and its accompanying poster",
      "(Monolix 2020R1, SAEM). Baseline demographic covariates (age, body",
      "weight, sex, renal/hepatic function) are not reported in the abstract",
      "or poster. A later full journal article on this interaction was",
      "published in Int J Antimicrob Agents 2023;62(2):106885",
      "(doi:10.1016/j.ijantimicag.2023.106885); this model implements the",
      "PAGE 2022 poster Table 2 estimates."
    )
  )

  ini({
    # Structural PK parameters (poster Table 2; reference = without rifampin).
    # All doses were oral with no bioavailability parameter F estimated, so
    # CL, V1, Q, and V2 are apparent parameters (CL/F, V1/F, Q/F, V2/F).
    lka <- log(1.2); label("First-order absorption rate constant ka (1/h)")                     # Poster Table 2, 'ka (h-1)' = 1.2 (RSE 16%)
    lvc <- log(60);  label("Apparent central volume of distribution V1/F (L)")                  # Poster Table 2, 'V1 (L)' = 60 (RSE 14%)
    lq  <- log(13);  label("Apparent intercompartmental clearance Q/F without rifampin (L/h)")  # Poster Table 2, 'Q (L/h)' = 13 (RSE 28%)
    lvp <- log(180); label("Apparent peripheral volume of distribution V2/F (L)")               # Poster Table 2, 'V2 (L)' = 180 (RSE 60%)
    lcl <- log(15);  label("Apparent clearance CL/F without rifampin (L/h)")                    # Poster Table 2, 'CL (L/h)' = 15 (RSE 13%)

    # Rifampin co-administration covariate effects (poster Table 2 & Statistical
    # Model box: log(theta_pik) = log(mu_p) + eta_pi + eta_pik + beta_p * I_RIFAM).
    # exp(2.7) = 14.88 (~factor 15 on CL); exp(1.1) = 3.00 (~factor 3 on Q).
    cov_conmed_rifampicin_q  <- 1.1; label("Rifampin co-administration log-scale effect on Q/F (unitless)")  # Poster Table 2, 'beta_Q_RIFAM' = 1.1 (RSE 36%)
    cov_conmed_rifampicin_cl <- 2.7; label("Rifampin co-administration log-scale effect on CL/F (unitless)") # Poster Table 2, 'beta_CL_RIFAM' = 2.7 (RSE 5%)

    # Between-subject variability (poster Table 2; reported in % CV, converted
    # to log-scale variances via omega^2 = log(1 + CV^2)).
    # Retained on ka, CL/F (correlated, r = -0.73), and V2/F; no IIV on V1/F or Q/F.
    # var_ka = log(1 + 0.64^2) = 0.343306; var_cl = log(1 + 0.40^2) = 0.148420;
    # cov(ka, CL) = -0.73 * sqrt(0.343306 * 0.148420) = -0.164782.
    etalka + etalcl ~ c(
      0.343306,
      -0.164782, 0.148420
    )                                # Poster Table 2, 'omega_ka (%)' = 64 (RSE 20%), 'omega_CL (%)' = 40 (RSE 24%), 'corr(ka, CL)' = -0.73 (RSE 26%)
    etalvp ~ 1.726776                # Poster Table 2, 'omega_V2 (%)' = 215 (RSE 24%); log(1 + 2.15^2)

    # Between-occasion variability (poster Table 2; reported in % CV, converted
    # to log-scale variances via gamma^2 = log(1 + CV^2)).
    # Retained on V1/F, Q/F, and CL/F across the two DALARI occasions (OCC = 1
    # Day 2 without rifampin; OCC = 2 Day 14 with rifampin); no IOV on ka or V2/F.
    etaiov_vc_1 ~ 0.207339           # Poster Table 2, 'gamma_V1 (%)' = 48 (RSE 21%); log(1 + 0.48^2), occasion 1
    etaiov_vc_2 ~ fixed(0.207339)    # Poster Table 2, 'gamma_V1 (%)' = 48; shared variance for occasion 2
    etaiov_q_1  ~ 0.455905           # Poster Table 2, 'gamma_Q (%)' = 76 (RSE 23%); log(1 + 0.76^2), occasion 1
    etaiov_q_2  ~ fixed(0.455905)    # Poster Table 2, 'gamma_Q (%)' = 76; shared variance for occasion 2
    etaiov_cl_1 ~ 0.141586           # Poster Table 2, 'gamma_CL (%)' = 39 (RSE 15%); log(1 + 0.39^2), occasion 1
    etaiov_cl_2 ~ fixed(0.141586)    # Poster Table 2, 'gamma_CL (%)' = 39; shared variance for occasion 2

    # Combined additive + proportional residual variability (poster Table 2).
    addSd  <- 0.03; label("Additive residual error (mg/L)")        # Poster Table 2, 'sigma_add (mg/L)' = 0.03 (RSE 39%)
    propSd <- 0.11; label("Proportional residual error (fraction)") # Poster Table 2, 'sigma_prop (%)' = 11 (RSE 15%)
  })

  model({
    # 1. Occasion indicators and between-occasion variability terms
    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    iov_vc <- oc1 * etaiov_vc_1 + oc2 * etaiov_vc_2
    iov_q  <- oc1 * etaiov_q_1  + oc2 * etaiov_q_2
    iov_cl <- oc1 * etaiov_cl_1 + oc2 * etaiov_cl_2

    # 2. Individual PK parameters (poster Statistical Model box)
    ka <- exp(lka + etalka)
    vc <- exp(lvc + iov_vc)
    q  <- exp(lq  + iov_q  + cov_conmed_rifampicin_q  * CONMED_RIFAMPICIN)
    vp <- exp(lvp + etalvp)
    cl <- exp(lcl + etalcl + iov_cl + cov_conmed_rifampicin_cl * CONMED_RIFAMPICIN)

    # 3. Micro-constants
    kel <- cl / vc
    k12 <- q  / vc
    k21 <- q  / vp

    # 4. Two-compartment ODE system with first-order oral absorption
    d/dt(depot)       <- -ka * depot
    d/dt(central)     <-  ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <-                               k12 * central - k21 * peripheral1

    # 5. Plasma concentration (mg / L = mg/L) and combined residual error
    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
