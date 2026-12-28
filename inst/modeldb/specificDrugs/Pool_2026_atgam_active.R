Pool_2026_atgam_active <- function() {
  description <- "Two-compartment linear population PK model for intravenous active (lymphocyte-binding) horse anti-thymocyte globulin (ATGAM) in adult patients with immune-mediated aplastic anemia (Pool 2026)."
  reference <- "Pool ES, Pothast CR, Gennesse SM, van Egmond EHM, Giezen JM, Veld SAJ, Toes REM, Koning F, Halkes CJM, Heemskerk MHM, Moes DJAR, Tjon JML. Selective lymphodepletion underlies the efficacy of horse anti-thymocyte globulin-based immunosuppressive therapy in aplastic anemia. Haematologica. 2026;111(7):2353-2365. doi:10.3324/haematol.2025.300002"
  vignette <- "Pool_2026_atgam"
  units <- list(time = "day", dosing = "mg", concentration = "AU/mL")

  # Residual-error parameters stratified by concentration threshold (60 AU/mL),
  # following the shipped precedent in Hussein_2005_levocetirizine and
  # Singu_2024_gentamicin.
  paper_specific_residual_sds <- c("propSdLow", "propSdHigh")

  compartmentData <- list(
    central = list(
      analyte = "equine anti-thymocyte globulin (active lymphocyte-binding fraction)",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "equine anti-thymocyte globulin (active lymphocyte-binding fraction)",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    )
  )

  covariateData <- list()

  covariatesDataExcluded <- list(
    WT = list(
      description = "Body weight at diagnosis",
      units = "kg",
      type = "continuous",
      notes = "Screened as a power covariate on CL and Vc (Online Supplementary Table S2 Model 6: CL = THETA1 * (WT/MWT)^THETA5, Vc = THETA2 * (WT/MWT)^THETA6); increased OFV by +0.80 vs final Model 5 and was not retained. Figure 1E-F confirm no correlation between weight and eta CL (R^2 = 0.0024, P = 0.75) or eta Vc (R^2 = 0.0033, P = 0.71). Cohort median 80 kg (range 51-120 kg; Table 1)."
    ),
    AGE = list(
      description = "Age at diagnosis",
      units = "years",
      type = "continuous",
      notes = "Screened visually via eta CL and eta Vc vs covariate plots (Online Supplementary Figure S13: eta CL R^2 = 0.00035, P = 0.9; eta Vc R^2 = 0.042, P = 0.18); not retained. Cohort median 54 years (range 20-79 years; Table 1)."
    ),
    SEXF = list(
      description = "Sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "categorical",
      notes = "Screened visually via eta CL and eta Vc vs sex plots (Online Supplementary Figure S13); no effect observed and not retained. Cohort 18 female / 26 male (40.9% female; Table 1)."
    ),
    LYMPH_ABS = list(
      description = "Absolute peripheral-blood lymphocyte count prior to ATGAM infusion",
      units = "10^6 cells/L",
      type = "continuous",
      notes = "Screened as a linear covariate on CL (Online Supplementary Table S2 Model 7: CL = THETA1 * (1 + (LYMPH/MLYMPH)*THETA5)); increased OFV by +2.108 vs final Model 5 and was not retained. Online Supplementary Figure S13 confirms no correlation with eta CL (R^2 = 0.00063, P = 0.87) or eta Vc (R^2 = 0.0014, P = 0.81). Cohort median 1375 x 10^6/L (range 260-2890 x 10^6/L, missing in 2 patients; Table 1)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 44L,
    n_studies = 1L,
    n_observations = 381L,
    age_range = "20-79 years",
    age_median = "54 years",
    weight_range = "51-120 kg",
    weight_median = "80 kg",
    bmi_range = "17.6-34.3 kg/m^2",
    bmi_median = "24.7 kg/m^2",
    height_range = "156-198 cm",
    height_median = "176 cm",
    sex_female_pct = 40.9,
    race_ethnicity = "Not reported",
    disease_state = "Treatment-naive adult immune-mediated aplastic anemia (7 non-severe, 23 severe, 14 very severe AA); baseline median total lymphocyte count 1375 x 10^6/L (range 260-2890 x 10^6/L, n = 42)",
    dose_range = "40 mg/kg/day IV infused over 12 hours for 4 consecutive days (standard Dutch guideline regimen; exceptions: one patient 2 days ATGAM, UPN9 4 days with 2-day break after day 2), combined with oral ciclosporin 5 mg/kg/day for at least 6 months",
    regions = "The Netherlands (Leiden University Medical Center, Leiden)",
    notes = "Table 1 and Online Supplementary Methods/Tables S2, S4, S6 of Pool 2026. Active (lymphocyte-binding) ATGAM plasma concentrations quantified by flow cytometry in arbitrary units (AU/mL; 1 mg/mL ATGAM arbitrarily set to 1000 AU/mL, so 1 mg/L = 1 AU/mL; LLoQ 0.02 AU/mL). Samples collected before each infusion and up to 82 days after first infusion (median 9, range 4-13 samples/patient). Fitted in NONMEM v7.4.4 (FOCE+I)."
  )

  ini({
    # Structural PK parameters (Online Supplementary Table S4 and NONMEM control stream, pp. 10, 13).
    # Dose in mg, volume in L -> central/vc in mg/L = AU/mL since 1 mg/mL ATGAM = 1000 AU/mL (p. 3).
    lcl <- log(6.97); label("Clearance of active ATGAM (L/day)")                    # Table S4 Mean CL = 6.97 L/day (RSE 11%, bootstrap median 7.02, 95% CI 5.07-9.80); Supp p. 13 THETA(1) = 6.97
    lvc <- log(1.51); label("Central volume of distribution of active ATGAM (L)")   # Table S4 Mean Vc = 1.51 L (RSE 17%, bootstrap median 1.51, 95% CI 0.88-2.86); Supp p. 13 THETA(2) = 1.51
    lq  <- log(3.2);  label("Intercompartmental clearance of active ATGAM (L/day)") # Table S4 Mean Q = 3.2 L/day (RSE 38%, bootstrap median 3.32, 95% CI 1.32-9.18); Supp p. 13 THETA(3) = 3.2
    lvp <- log(11.2); label("Peripheral volume of distribution of active ATGAM (L)") # Table S4 Mean Vp = 11.2 L (RSE 12%, bootstrap median 11.56, 95% CI 6.51-22.94); Supp p. 13 THETA(4) = 11.2

    # Inter-individual variability (Online Supplementary p. 14 $OMEGA BLOCK(2) and $OMEGA;
    # Table S4 reports IIV% as 100 * sqrt(omega^2): sqrt(0.186) = 43.1%, sqrt(0.27) = 52.0%,
    # sqrt(2.05) = 143.2%; off-diagonal cov(CL,Vc) = 0.18 corresponds to r = 0.803).
    etalcl + etalvc ~ c(0.186,
                        0.18, 0.27) # Supp p. 14 '$OMEGA BLOCK(2)': var(CL)=0.186 (Table S4 IIV CL 43.1%, RSE 13%, shrinkage 9%), cov(CL,Vc)=0.18 (r=0.803; Table S4 bootstrap CL~Vc 39.26%), var(Vc)=0.27 (Table S4 IIV Vc 52%, RSE 16%, shrinkage 22%)
    etalq ~ 2.05                    # Supp p. 14 '$OMEGA': var(Q)=2.05 (Table S4 IIV Q 143.2%, RSE 17%, shrinkage 8%)

    # Residual variability (Online Supplementary Table S2 Model 5, Table S4, and p. 13 $ERROR/$THETA).
    # The NONMEM control stream switches proportional SD at 60 AU/mL (THETA(5) = 0.3 for >= 60 AU/mL,
    # THETA(7) = 0.579 for < 60 AU/mL; Table S4 tabulates only 0.3) with additive SD fixed to 0.0001 AU/mL.
    propSd_high <- 0.3;          label("Proportional residual SD for active ATGAM >= 60 AU/mL (fraction)") # Table S4 'Proportional error (CV%)' = 0.3 (RSE 12%, bootstrap 0.30 [0.23-0.57]); Supp p. 13 THETA(5) = 0.3
    propSd_low  <- 0.579;        label("Proportional residual SD for active ATGAM < 60 AU/mL (fraction)")  # Supp p. 13 THETA(7) = 0.579; Table S2 Model 5 'different proportional error >=60AU/mL and <60AU/mL'
    addSd      <- fixed(0.0001); label("Additive residual SD for active ATGAM; AU/mL (unitless)")         # Table S4 'Additional error (AU/mL)' = 0.0001 fixed; Supp p. 13 THETA(6) = (0.0001) FIX
  })

  model({
    # Individual PK parameters (Online Supplementary p. 12 $PK)
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    q  <- exp(lq + etalq)
    vp <- exp(lvp)

    # Micro-rate constants (Online Supplementary p. 12 $PK)
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Two-compartment linear ODE system (Online Supplementary p. 12 $DES, Figure S7)
    d/dt(central)     <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <-  k12 * central - k21 * peripheral1

    # Central concentration in AU/mL (dose in mg, vc in L; 1 mg/L = 1 AU/mL)
    Cc <- central / vc

    # Concentration-stratified combined residual error. NONMEM $ERROR switches on
    # observed DV (< 60 vs >= 60 AU/mL); for forward simulation in rxode2/nlmixr2,
    # the threshold is evaluated on predicted Cc.
    low_bin <- (Cc < 60)
    propSd  <- propSd_low * low_bin + propSd_high * (1 - low_bin)
    Cc ~ add(addSd) + prop(propSd)
  })
}
