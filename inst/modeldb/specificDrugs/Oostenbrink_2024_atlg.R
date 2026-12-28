Oostenbrink_2024_atlg <- function() {
  description <- "Two-compartment population PK model with parallel linear and Michaelis-Menten elimination and saturable central-to-peripheral distribution for intravenous active anti-T-lymphocyte globulin (ATLG, Grafalon) in pediatric acute lymphoblastic leukemia patients undergoing hematopoietic stem cell transplantation (Oostenbrink 2024)"
  reference <- "Oostenbrink LVE, von Asmuth EGJ, Jol-van der Zijde CM, Jansen-Hoogendijk AM, Vervat C, Bredius RGM, van Tol MJD, Schilham MW, Sedlacek P, Ifversen M, Balduzzi A, Bader P, Peters C, Moes DJAR, Lankester AC; FORUM study group. Anti-T-lymphocyte globulin exposure is associated with acute graft-versus-host disease and relapse in pediatric acute lymphoblastic leukemia patients undergoing hematopoietic stem cell transplantation: a multinational prospective study. Haematologica. 2024;109(9):2854-2863. doi:10.3324/haematol.2023.284632"
  vignette <- "Oostenbrink_2024_atlg"
  units <- list(time = "day", dosing = "mg", concentration = "AU/mL")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Baseline body weight; allometrically scaled with population median reference weight 30.3 kg (Online Supplementary Appendix p. 32, MWT = WT/30.3; Table S2 median 30.3 kg, range 5.6-111.0 kg).",
      source_name = "WT"
    )
  )

  compartmentData <- list(
    central = list(
      analyte = "anti-T-lymphocyte globulin (active ATLG)",
      units = "mg",
      specimen = "serum",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "anti-T-lymphocyte globulin (active ATLG)",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 121L,
    n_studies = 1L,
    age_range = "0.6-18.6 years",
    age_median = "9.7 years",
    weight_range = "5.6-111.0 kg",
    weight_median = "30.3 kg",
    sex_female_pct = 38,
    race_ethnicity = "Not reported",
    disease_state = "Pediatric high-risk acute lymphoblastic leukemia (ALL) in complete morphological remission undergoing allogeneic hematopoietic stem cell transplantation (HSCT), predominantly from a matched unrelated donor (83% MUD in N=121; 100% MUD in N=101)",
    dose_range = "ATLG (Grafalon) IV cumulative dose mean 42.5 mg/kg (range 15-45 mg/kg; protocol recommended 45 mg/kg divided over 3 consecutive days starting day -3 pre-HSCT)",
    regions = "Europe and Israel (Germany n=40, Denmark n=16, Austria n=15, Czech Republic n=15, Switzerland n=12, Italy n=11, Israel n=8, Slovakia n=4; Online Supplementary Table S1)",
    n_observations = 812L,
    notes = "FORUM phase III add-on study (NCT01949129, Sept 2014-July 2020). PK cohort N=121 (812 samples, median 6/patient, range 3-13, up to 68 days post-HSCT; Online Supplementary Tables S1-S2); clinical outcome subset N=101 (38% female, median age 9.2 years, median weight 30.2 kg; main Table 2). Active ATLG assayed in serum by HUT-78 T-cell flow cytometry (LLOQ 0.1 AU/mL, LOD 0.01 AU/mL). Screened covariates not retained: baseline lymphocyte count (median 0.05 x 10^9/L, range 0.0-9.1), anti-ATLG antibodies, age, conditioning regimen (TBI+VP16 vs treosulfan/busulfan chemotherapy), and baseline nucleated cell count."
  )

  ini({
    # Structural parameters: Table 1 final estimates and Online Supplementary
    # Appendix pp. 32-34 NONMEM control stream ($PK, $DES, $THETA).
    # Dosing is in mg of ATLG (Grafalon) and central volume vc is in L; Cc = central / vc
    # has numerical units mg/L (= ug/mL), corresponding to active ATLG in AU/mL on the
    # HUT-78 assay reference scale (1 ug/mL Thymoglobulin = 1 AU/mL active ATG).
    lcl <- log(5.26); label("Linear clearance at the 30.3 kg reference weight (L/day)") # Supplement p. 33 THETA(1) = 5.26 (Table 1 prints '526' missing decimal; bootstrap median 5.24, 95% CI 4.64-5.97; Supplement p. 6 base CL 5.25 L/day)
    lvc <- log(28.9); label("Central volume of distribution at the 30.3 kg reference weight (L)") # Table 1 'V1, L' = 28.9 (RSE 5%); Supplement p. 33 THETA(2) = 28.9
    lk21 <- log(0.0459); label("Peripheral-to-central first-order transfer rate constant (1/day)") # Table 1 'K21' = 0.0459 (RSE 10%); Supplement p. 33 THETA(3) = 0.0459
    lvmax_peripheral1 <- log(1790); label("Maximum rate of saturable central-to-peripheral1 distribution; Table 1 printed AU/day (mg/day)") # Table 1 'Tmax, AU/day' = 1,790 (RSE 58%; fixed in bootstrap); Supplement p. 33 THETA(4) = 1790
    lkm_peripheral1 <- log(3540); label("Michaelis-Menten constant for saturable central-to-peripheral1 distribution; AU/mL equivalent, Table 1 printed AU/L (mg/L)") # Table 1 'Tm, AU/L' = 3,540 (RSE 56%; fixed in bootstrap); Supplement p. 33 THETA(5) = 3540
    lvmax <- log(3.95); label("Maximum rate of saturable Michaelis-Menten elimination; Table 1 printed AU/day (mg/day)") # Table 1 'Vmax, AU/day' = 3.95 (RSE 23%); Supplement p. 33 THETA(6) = 3.95
    lkm <- log(0.261); label("Michaelis-Menten constant for saturable elimination; AU/mL equivalent, Table 1 printed AU/L (mg/L)") # Table 1 'Km, AU/L' = 0.261 (RSE 18%); Supplement p. 34 THETA(7) = 0.261

    # Allometric body-weight exponents referenced to median weight 30.3 kg
    cov_wt_cl <- 0.788; label("Allometric body-weight power exponent on linear clearance (unitless)") # Table 1 'Theta 10' = 0.788 (RSE 13%); Supplement p. 34 THETA(10) = 0.788
    cov_wt_vc <- 0.583; label("Allometric body-weight power exponent on central volume (unitless)") # Table 1 'Theta 11' = 0.583 (RSE 16%); Supplement p. 34 THETA(11) = 0.583

    # Inter-individual variability from Table 1 final CV% via omega^2 = log(1 + CV^2).
    # CL-V1 covariance uses the $OMEGA BLOCK(2) structure (Supplement p. 34) with the
    # Table 1 bootstrap correlation 'CL ~ V1' = 49.3% (r = 0.493; final-model cell is '-');
    # cov = 0.493 * sqrt(0.29695 * 0.20036) = 0.12025. Supplement $OMEGA values
    # (0.783, 0.27, 0.339, 1.13, 0.512, 3.06) are un-updated initial estimates.
    etalcl + etalvc ~ c(0.29695, 0.12025, 0.20036) # Table 1 'CL, CV%' = 58.8% (log(1+0.588^2)=0.29695), 'V1, CV%' = 47.1% (log(1+0.471^2)=0.20036), bootstrap 'CL ~ V1' = 49.3% (r=0.493)
    etalkm_peripheral1 ~ 0.48009 # Table 1 'Tm, CV%' = 78.5% -> log(1 + 0.785^2) = 0.48009
    etalvmax ~ 0.08453 # Table 1 'Vmax, CV%' = 29.7% -> log(1 + 0.297^2) = 0.08453
    etalkm ~ 0.48204 # Table 1 'Km, CV%' = 78.7% -> log(1 + 0.787^2) = 0.48204

    # Combined proportional and additive residual error (Supplement p. 33 $ERROR:
    # W = SQRT(THETA(8)**2*IPRED**2 + THETA(9)**2), $SIGMA 1 FIX)
    propSd <- 0.324; label("Proportional residual error SD (fraction)") # Table 1 'Proportional, %' = 32.4% (RSE 4%, shrinkage 17%); Supplement p. 34 THETA(8) = 0.324
    addSd <- 0.0098; label("Additive residual error SD; AU/mL equivalent (mg/L)") # Table 1 'Additive' = 0.0098 (RSE 3%, shrinkage 17%); Supplement p. 34 THETA(9) = 0.0098
  })

  model({
    wt_ratio <- WT / 30.3

    cl <- exp(lcl + etalcl) * wt_ratio^cov_wt_cl
    vc <- exp(lvc + etalvc) * wt_ratio^cov_wt_vc
    k21 <- exp(lk21)
    vmax_peripheral1 <- exp(lvmax_peripheral1)
    km_peripheral1 <- exp(lkm_peripheral1 + etalkm_peripheral1)
    vmax <- exp(lvmax + etalvmax)
    km <- exp(lkm + etalkm)

    kel <- cl / vc
    Cc <- central / vc

    d/dt(central) <- -kel * central - (vmax * Cc) / (km + Cc) - (vmax_peripheral1 * Cc) / (km_peripheral1 + Cc) + k21 * peripheral1
    d/dt(peripheral1) <- (vmax_peripheral1 * Cc) / (km_peripheral1 + Cc) - k21 * peripheral1

    Cc ~ add(addSd) + prop(propSd)
  })
}
