Ajayi_2024_ivermectin <- function() {
  description <- paste(
    "One-compartment population PK model with first-order absorption (no lag)",
    "and first-order elimination for oral ivermectin co-administered with",
    "albendazole in adolescents infected with Trichuris trichiura in Cote",
    "d'Ivoire and Tanzania (Ajayi 2024, PAGE 32 Abstr 11002). Apparent",
    "clearance and central volume are allometrically scaled to 50 kg with",
    "fixed theory-based exponents (0.75 on CL/F, 1 on V/F)."
  )
  reference <- paste(
    "Ajayi D, Orherhe OM, Pillai G, Mouksassi S, Steffens B, Bram D,",
    "Sprecher V, Hoffmann D, Buettcher M, Coulibaly JT, Ali SM, Keiser J,",
    "Pfister M. Pharmacometric modelling to describe pharmacokinetics and",
    "exposure-response of ivermectin in adolescent patients infected with",
    "Trichuris trichiura. PAGE 32 (2024) Abstr 11002",
    "[www.page-meeting.org/?abstract=11002].",
    sep = " "
  )
  vignette <- "Ajayi_2024_ivermectin"
  units <- list(time = "h", dosing = "ug", concentration = "ug/L")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-fixed (single-dose study). Allometric scaling referenced to",
        "50 kg on V/F (exponent 1) and CL/F (exponent 0.75) per Poster Table 1."
      ),
      source_name = "WT"
    )
  )

  covariatesDataExcluded <- list(
    REGION_TANZANIA = list(
      description = "Study site indicator (1 = Tanzania, 0 = Cote d'Ivoire)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (Cote d'Ivoire)",
      notes = paste(
        "Primary objective of the analysis was to compare ivermectin PK across",
        "Tanzania (Pemba Island, n = 16) and Cote d'Ivoire (n = 8). PK",
        "parameters did not differ significantly between study sites (abstract",
        "and poster Conclusions), so study site was not retained in the final",
        "PK model."
      ),
      source_name = "Study site"
    )
  )

  compartmentData <- list(
    depot = list(
      analyte = "ivermectin",
      units = "ug",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "ivermectin",
      units = "ug",
      specimen = "plasma",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 24L,
    n_observations = 110L,
    n_studies = 1L,
    age_range = paste(
      "Adolescents; mean 15.21 +/- 2.04 years (non-cured, n = 14) and",
      "15.90 +/- 1.60 years (cured, n = 10); pooled mean 15.5 years (Poster Table 2)"
    ),
    weight_range = paste(
      "mean 46.41 +/- 10.61 kg (non-cured, n = 14) and",
      "51.37 +/- 8.29 kg (cured, n = 10); pooled mean 48.5 kg (Poster Table 2)"
    ),
    sex_female_pct = 33.3,
    disease_state = "Adolescents infected with Trichuris trichiura (whipworm)",
    dose_range = paste(
      "Single oral dose of 200 ug/kg ivermectin co-administered with albendazole",
      "(simulations also evaluated 400 and 600 ug/kg)"
    ),
    regions = "Cote d'Ivoire (n = 8) and Tanzania, Pemba Island (n = 16)",
    co_medication = "Albendazole (combination therapy)",
    notes = paste(
      "110 microsamples from 24 adolescents in a randomized controlled trial",
      "across Cote d'Ivoire and Tanzania; developed in Monolix 2023R1",
      "(PAGE 32, 2024, Abstr 11002 and accompanying poster, Table 1 and Table 2).",
      "16 male (66.7%) and 8 female (33.3%) participants."
    )
  )

  ini({
    # Structural PK parameters at 50 kg reference body weight (Poster Table 1, Abstract Results)
    lka <- log(0.26);   label("Absorption rate constant ka (1/h)")                          # Poster Table 1 row 'Ka (h-1)' = 0.26 (11.7% RSE); Abstract Results: 0.26 h^-1
    lvc <- log(162.43); label("Apparent central volume of distribution V/F at 50 kg (L)")   # Poster Table 1 row 'V/F (L)' = 162.43 (9.7% RSE) x (WT/50); Abstract Results: 162.43 L
    lcl <- log(7.82);   label("Apparent clearance CL/F at 50 kg (L/h)")                     # Poster Table 1 row 'Cl/F (Lh-1)' = 7.82 (4.9% RSE) x (WT/50)^0.75; Abstract Results: 7.82 L/h

    # Allometric scaling exponents (theory-based, reported without %RSE in Poster Table 1)
    cov_wt_vc <- fixed(1);    label("Allometric exponent of body weight on V/F (unitless)")   # Poster Table 1: V/F ... x (WT/50), exponent 1
    cov_wt_cl <- fixed(0.75); label("Allometric exponent of body weight on CL/F (unitless)")  # Poster Table 1: Cl/F ... x (WT/50)^0.75, exponent 0.75

    # Inter-individual variability (Poster Table 1 'Inter-individual variability (IIV, %)').
    # Converted from %CV to log-normal variance via omega^2 = log((CV/100)^2 + 1).
    # Poster Table 1 holds IIV ka constant at 10.0% CV (no %RSE reported).
    etalka ~ fixed(0.009950)  # Poster Table 1 row 'IIV ka' = 10.0%; var = log(0.10^2 + 1) = 0.009950
    etalvc ~ 0.08075          # Poster Table 1 row 'IIV V/F' = 29.0% (23.7% RSE); var = log(0.29^2 + 1) = 0.08075
    etalcl ~ 0.02783          # Poster Table 1 row 'IIV Cl/F' = 16.8% (42.0% RSE); var = log(0.168^2 + 1) = 0.02783

    # Residual error (Poster Table 1 'Residual error', Monolix combined1 parameterization).
    # Units for additive error are not printed in Table 1; inferred as ug/L (= ng/mL) from Figures 1-3.
    addSd  <- 3.21; label("Additive residual error SD; units inferred from Figures 1-3 (ug/L)")  # Poster Table 1 row 'Additive error' = 3.21 (42.6% RSE)
    propSd <- 0.18; label("Proportional residual error SD (fraction)")                         # Poster Table 1 row 'Proportional error' = 0.18 (32.2% RSE)
  })

  model({
    # 1. Individual PK parameters (allometric scaling centered at 50 kg)
    ka <- exp(lka + etalka)
    vc <- exp(lvc + etalvc) * (WT / 50)^cov_wt_vc
    cl <- exp(lcl + etalcl) * (WT / 50)^cov_wt_cl

    # 2. Micro-constant
    kel <- cl / vc

    # 3. One-compartment oral ODE system without lag
    d/dt(depot)   <- -ka * depot
    d/dt(central) <-  ka * depot - kel * central

    # 4. Observation and residual error (ug / L = ug/L = ng/mL)
    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd) + combined1()
  })
}
