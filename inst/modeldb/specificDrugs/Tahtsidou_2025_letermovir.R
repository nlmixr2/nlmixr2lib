Tahtsidou_2025_letermovir <- function() {
  description <- paste(
    "Two-compartment population PK model with first-order absorption,",
    "absorption lag time, and linear elimination for orally administered",
    "letermovir in real-world adult allogeneic hematopoietic cell",
    "transplantation (allo-HSCT) recipients, adapted from Prohn et al.",
    "(2021). Relative oral bioavailability is anchored at 1 without",
    "concomitant cyclosporine A (CsA) and scales with CsA coadministration",
    "(+145%) and acute gastrointestinal graft-versus-host disease (GI GvHD,",
    "-76.5%), while clearance decreases by 30.2% with CsA. Apparent central",
    "volume (V1/F = 8.36 L), the GI GvHD effect on bioavailability, and",
    "proportional residual error (30.1%) were estimated on real-world TDM",
    "data; all other structural parameters and between-subject/between-occasion",
    "variabilities were carried from Prohn et al. (2021).",
    sep = " "
  )
  reference <- "Tahtsidou C, Kraus S, Klinker H, Isberner N, Scherf-Clavel O. Population pharmacokinetics of orally administered letermovir in real world allogeneic hematopoietic cell transplantation recipients. PAGE 33 (2025) Abstr 11693 [www.page-meeting.org/?abstract=11693]."
  vignette <- "Tahtsidou_2025_letermovir"
  # Poster Figures 1 and 2 plot observed, predicted, and prediction-corrected
  # concentrations in mg/L (Figure 3 plots observed Cmin in ng/mL = 1000 * mg/L).
  # Doses in mg and apparent volumes in L yield Cc directly in mg/L.
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")
  dosing <- c("depot")

  # Neither the PAGE abstract nor the poster explicitly states whether the 247
  # real-world TDM samples were assayed in plasma or serum. Specimen is set to
  # "plasma" following the parent model Prohn_2021_letermovir_hsct.R with
  # verified = FALSE for the systemic compartments.
  compartmentData <- list(
    depot = list(analyte = "letermovir", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "letermovir", units = "mg", specimen = "plasma", verified = FALSE),
    peripheral1 = list(analyte = "letermovir", units = "mg", specimen = "plasma", verified = FALSE)
  )

  covariateData <- list(
    CONMED_CSA = list(
      description = "Concomitant cyclosporine A (ciclosporin, CsA) coadministration indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no concomitant cyclosporine A)",
      notes = paste(
        "Poster Eq. 1 and 2 carry both CsA effects fixed from Prohn et al.",
        "(2021): CL = CL_pop * (1 + beta_CL,CsA * CsA) with beta_CL,CsA =",
        "-0.302 (30.2% reduction, matching Prohn's 3.38/4.84 - 1 = -0.3017),",
        "and F = F_pop * (1 + beta_F,CsA * CsA) * (1 + beta_F,GI_GvHD * GI_GvHD)",
        "with beta_F,CsA = +1.45 (+145%, matching Prohn's 0.849/0.346 - 1 =",
        "+1.454). Because F_pop is anchored at 1 (rather than Prohn's absolute",
        "0.346) to describe relative bioavailability F_rel in the real-world",
        "cohort, typical F_rel with CsA and no GI GvHD is 2.45 (245%), as",
        "reflected in Poster Figure 3 (right panel, estimated F_rel up to ~225%).",
        "Clinically, oral letermovir is dosed at 480 mg once daily without CsA",
        "and 240 mg once daily with CsA.",
        sep = " "
      ),
      source_name = "CsA"
    ),
    AGVHD_INTESTINE = list(
      description = "Acute gastrointestinal graft-versus-host disease (GI GvHD) indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no acute GI GvHD)",
      notes = paste(
        "Time-varying binary indicator: 1 = acute GI GvHD present, 0 = absent.",
        "Four of the 51 adult allo-HSCT recipients developed GI GvHD during",
        "letermovir treatment (Poster Methods; Figure 3 shows paired pre- and",
        "post-onset Cmin and estimated F_rel). Poster Table 1 (Covariate model)",
        "and Eq. 2 estimate beta_F,GI_GvHD = -0.765 (7.18% RSE; 95% CI -87.2%",
        "to -65.7%; Wald test p < 0.001), reducing relative bioavailability by",
        "76.5% (multiplier 0.235). Note that the earlier PAGE 2025 abstract",
        "reported a 71.2% reduction (8.36% RSE) from a preliminary model that",
        "also included posaconazole on CL/F; the poster Table 1 covariate model",
        "is the later and sole complete parameter set.",
        sep = " "
      ),
      source_name = "GI GvHD"
    ),
    OCC = list(
      description = "Integer-valued occasion index for inter-occasion variability on relative bioavailability",
      units = "(count)",
      type = "categorical",
      reference_category = "no reference category; 0 or any value outside 1-8 zeroes all occasion indicators",
      notes = paste(
        "IOV on F_rel is fixed to SD 0.444 on the log scale (variance 0.1971,",
        "matching Prohn et al. 2021 variance 0.197; Poster Table 1). Eight",
        "occasion slots (OCC = 1..8) are multiplexed via binary indicators",
        "oc1..oc8, following the idiom used in Prohn_2021_letermovir_hsct.R",
        "and Royston_2025_letermovir.R (mean ~4.8 samples per patient across",
        "247 samples in 51 patients). Setting OCC = 0 zeroes IOV and yields",
        "IIV-only simulations.",
        sep = " "
      ),
      source_name = "OCC"
    )
  )

  # Covariates investigated in the exploratory covariate search or reported in
  # the earlier PAGE abstract but NOT present in the final poster covariate
  # model (Table 1 and Equations 1-2).
  covariatesDataExcluded <- list(
    CONMED_POSACONAZOLE = list(
      description = "Concomitant posaconazole coadministration indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no concomitant posaconazole)",
      notes = paste(
        "The earlier PAGE 2025 abstract text reported that posaconazole",
        "comedication reduced CL/F by 23.3% (15.4% RSE; 95% CI 16.3-30.3%;",
        "delta OFV -10.22; Wald test p = 8.7e-11) alongside a 71.2% GI GvHD",
        "reduction on F_rel and base V1/F = 6.81 L. However, the later PAGE",
        "2025 poster (Table 1 Covariate model, Equations 1-2, Figures 2-3)",
        "does NOT include posaconazole and is the only complete, internally",
        "consistent parameter set on disk (providing final V1/F = 8.36 L,",
        "beta_F,GI_GvHD = -0.765, all IIV/IOV SDs, and proportional residual",
        "error = 0.301). Posaconazole is therefore excluded from model() and",
        "documented here and in the vignette Errata rather than grafted onto",
        "the poster parameter set.",
        sep = " "
      ),
      source_name = "posaconazole"
    ),
    AGVHD_LIVER = list(
      description = "Acute liver graft-versus-host disease indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no acute liver GvHD)",
      notes = "Screened in the exploratory covariate search (Abstract Methods and Poster Methods: 'occurrence of GI and liver GvHD'); not retained in the final model.",
      source_name = "liver GvHD"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 51L,
    n_observations = 247L,
    n_studies = 1L,
    age_range = "adult (range not reported in abstract or poster)",
    weight_range = "not reported in abstract or poster",
    sex_female_pct = NA_real_,
    race_ethnicity = "not reported in abstract or poster",
    disease_state = "Adult allogeneic hematopoietic stem cell transplantation (allo-HSCT) recipients receiving oral letermovir for CMV prophylaxis or off-label treatment of CMV reactivation; 4 of 51 patients developed acute GI GvHD during treatment.",
    dose_range = "Oral letermovir (labelled adult prophylaxis is 480 mg once daily without CsA and 240 mg once daily with CsA; exact dose counts not tabulated in the abstract or poster).",
    regions = "Germany (University Hospital Wuerzburg; pharmacometric analysis at Ludwig-Maximilians-Universitaet Muenchen).",
    notes = paste(
      "Retrospective real-world therapeutic drug monitoring (TDM) cohort:",
      "247 oral letermovir concentration samples from 51 adult allo-HSCT",
      "recipients (including 4 patients who developed acute GI GvHD during",
      "treatment). Fitted in Monolix 2024R1 using SAEM, adapting the phase III",
      "HSCT popPK model of Prohn et al. (2021) (see modellib('Prohn_2021_letermovir_hsct')).",
      "Demographic distributions (age, weight, sex, race) and dose counts are",
      "not tabulated in the PAGE 2025 abstract or poster. A subsequent full",
      "journal article on this cohort appeared in J Antimicrob Chemother 2026;",
      "81(1) (doi:10.1093/jac/dkaf427); this entry encodes the PAGE 2025",
      "poster covariate model.",
      sep = " "
    )
  )

  ini({
    # ------------------------------------------------------------------
    # Structural PK parameters -- Poster Table 1, 'Covariate model' column.
    # Parameters marked * were held constant at Prohn et al. (2021) values;
    # F(rel) marked ** was held at 1 to anchor relative bioavailability in
    # patients without CsA. Only V1/F was estimated among structural PK terms.
    # ------------------------------------------------------------------
    ltlag <- fixed(log(0.674))
    label("Absorption lag time, from Prohn 2021 (h)")  # Poster Table 1 'Tlag (h)' 0.674*
    lfdepot <- fixed(log(1))
    label("Relative oral bioavailability without CsA or GI GvHD (fraction)")  # Poster Table 1 'F(rel)' 1**
    lka <- fixed(log(0.150))
    label("First-order absorption rate constant, from Prohn 2021 (1/h)")  # Poster Table 1 'ka (h-1)' 0.150*
    lcl <- fixed(log(4.84))
    label("Apparent clearance without CsA, from Prohn 2021 (L/h)")  # Poster Table 1 'CL/F (L/h)' 4.84*
    lvc <- log(8.36)
    label("Apparent central volume of distribution V1/F (L)")  # Poster Table 1 'V1/F (L)' Covariate model 8.36 (22.0% RSE)
    lq <- fixed(log(1.54))
    label("Apparent intercompartmental clearance Q/F, from Prohn 2021 (L/h)")  # Poster Table 1 'Q/F (L/h)' 1.54*
    lvp <- fixed(log(25.8))
    label("Apparent peripheral volume of distribution V2/F, from Prohn 2021 (L)")  # Poster Table 1 'V2/F (L)' 25.8*

    # ------------------------------------------------------------------
    # Covariate effects -- Poster Table 1 and Equations 1-2.
    # Both CsA fractional shifts are carried from Prohn et al. (2021):
    #   beta_CL,CsA = 3.38/4.84 - 1 = -0.302
    #   beta_F,CsA  = 0.849/0.346 - 1 = +1.45
    # The acute GI GvHD fractional shift on F_rel was estimated.
    # ------------------------------------------------------------------
    cov_csa_cl <- fixed(-0.302)
    label("Fractional shift in CL with concomitant CsA, from Prohn 2021 (unitless)")  # Poster Table 1 'beta_CL CsA' -0.302* and Eq. 1
    cov_csa_fdepot <- fixed(1.45)
    label("Fractional shift in Frel with concomitant CsA, from Prohn 2021 (unitless)")  # Poster Table 1 'beta_F CsA' 1.45* and Eq. 2
    cov_agvhd_intestine_fdepot <- -0.765
    label("Fractional shift in Frel with acute GI GvHD (unitless)")  # Poster Table 1 'beta_F GI GvHD' -0.765 (7.18% RSE) and Eq. 2

    # ------------------------------------------------------------------
    # Inter-individual and inter-occasion variability -- Poster Table 1,
    # 'Standard deviation of random effects'. All five terms were carried
    # from Prohn et al. (2021) as log-scale standard deviations (square
    # roots of Prohn Table 3 variances 0.137, 0.719, 0.0605, 0.229, 0.197)
    # and are squared here to variances for rxode2/nlmixr2.
    # ------------------------------------------------------------------
    etalfdepot ~ fixed(0.370^2)  # Poster Table 1 'IIV on F(rel)' SD 0.370* (variance 0.1369)
    etalka ~ fixed(0.848^2)      # Poster Table 1 'IIV on ka' SD 0.848* (variance 0.7191)
    etalcl ~ fixed(0.246^2)      # Poster Table 1 'IIV on CL' SD 0.246* (variance 0.06052)
    etalvp ~ fixed(0.479^2)      # Poster Table 1 'IIV on V2' SD 0.479* (variance 0.2294)

    # Inter-occasion variability on F(rel), SD 0.444 on log scale, shared
    # across eight occasion slots (matching Prohn_2021_letermovir_hsct.R).
    etaiov_fdepot_1 ~ fixed(0.444^2)  # Poster Table 1 'IOV on F(rel)' SD 0.444* (variance 0.1971), occasion 1
    etaiov_fdepot_2 ~ fixed(0.444^2)  # Poster Table 1 'IOV on F(rel)' SD 0.444*, occasion 2
    etaiov_fdepot_3 ~ fixed(0.444^2)  # Poster Table 1 'IOV on F(rel)' SD 0.444*, occasion 3
    etaiov_fdepot_4 ~ fixed(0.444^2)  # Poster Table 1 'IOV on F(rel)' SD 0.444*, occasion 4
    etaiov_fdepot_5 ~ fixed(0.444^2)  # Poster Table 1 'IOV on F(rel)' SD 0.444*, occasion 5
    etaiov_fdepot_6 ~ fixed(0.444^2)  # Poster Table 1 'IOV on F(rel)' SD 0.444*, occasion 6
    etaiov_fdepot_7 ~ fixed(0.444^2)  # Poster Table 1 'IOV on F(rel)' SD 0.444*, occasion 7
    etaiov_fdepot_8 ~ fixed(0.444^2)  # Poster Table 1 'IOV on F(rel)' SD 0.444*, occasion 8

    # ------------------------------------------------------------------
    # Residual error -- Poster Table 1, 'Residual error (% RSE)',
    # Covariate model column (proportional error only).
    # ------------------------------------------------------------------
    propSd <- 0.301
    label("Proportional residual error (fraction)")  # Poster Table 1 'Proportional error' Covariate model 0.301 (8.55% RSE)
  })

  model({
    # 1. Occasion indicators for IOV multiplexing on relative bioavailability.
    # OCC = 1..8 selects the matching per-occasion eta; OCC = 0 or any value
    # outside 1..8 zeroes IOV and yields IIV-only trajectories.
    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    oc3 <- (OCC == 3)
    oc4 <- (OCC == 4)
    oc5 <- (OCC == 5)
    oc6 <- (OCC == 6)
    oc7 <- (OCC == 7)
    oc8 <- (OCC == 8)
    iov_fdepot <- oc1 * etaiov_fdepot_1 + oc2 * etaiov_fdepot_2 +
      oc3 * etaiov_fdepot_3 + oc4 * etaiov_fdepot_4 +
      oc5 * etaiov_fdepot_5 + oc6 * etaiov_fdepot_6 +
      oc7 * etaiov_fdepot_7 + oc8 * etaiov_fdepot_8

    # 2. Individual PK parameters (Poster Table 1, Equations 1 and 2)
    tlag <- exp(ltlag)
    ka <- exp(lka + etalka)
    cl <- exp(lcl + etalcl) * (1 + cov_csa_cl * CONMED_CSA)
    vc <- exp(lvc)
    q <- exp(lq)
    vp <- exp(lvp + etalvp)
    fdepot <- exp(lfdepot + etalfdepot + iov_fdepot) *
      (1 + cov_csa_fdepot * CONMED_CSA) *
      (1 + cov_agvhd_intestine_fdepot * AGVHD_INTESTINE)

    # 3. Micro-constants
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # 4. Two-compartment oral PK ODE system
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # 5. Relative bioavailability and absorption lag time
    f(depot) <- fdepot
    alag(depot) <- tlag

    # 6. Observation and residual error (mg / L = mg/L)
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
