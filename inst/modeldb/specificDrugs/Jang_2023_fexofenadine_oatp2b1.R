Jang_2023_fexofenadine_oatp2b1 <- function() {
  description <- paste(
    "One-compartment population PK model with first-order absorption and an",
    "absorption lag time for oral fexofenadine in healthy Japanese adult men",
    "genotyped for SLCO2B1 (OATP2B1) c.1457C>T (Jang 2023, 'OATP2B1 model';",
    "n = 14; single 60 mg oral dose). Carrying the 1457T allele (CT or TT)",
    "raises apparent volume by exp(0.66) (about 1.93-fold) and apparent",
    "clearance by 68% relative to 1457CC. IIV on Ka, tlag, V/F and CL/F with",
    "a correlated V/F-CL/F block; log-additive (lognormal) residual error.",
    "The model was fitted to pseudo-individual profiles digitised from",
    "published genotype-group mean +/- SD curves (Imanaga 2011), not to",
    "individual subject data, so its IIV describes the spread of those",
    "summary curves."
  )
  reference <- paste(
    "Jang JH, Jeong SH, Lee YB (2023).",
    "Quantitative assessment of the relevance of organic-anion-transporting-",
    "polypeptide 1B1 and 2B1 polymorphisms in fexofenadine pharmacokinetic",
    "variants via pharmacometrics.",
    "J Pharm Anal 13(6):660-672.",
    "doi:10.1016/j.jpha.2023.04.001.",
    "Parameter values are from Supplementary Table S7; the covariate",
    "equations are main-text Formulas 2 and 4. Source data: Imanaga J,",
    "Kotegawa T, Imai H et al. Pharmacogenet Genomics 2011;21:84-93",
    "(doi:10.1097/FPC.0b013e32834300cc).",
    sep = " "
  )
  vignette <- "Jang_2023_fexofenadine"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  compartmentData <- list(
    # Single oral 60 mg fexofenadine dose (Fig. 3 caption).
    depot = list(analyte = "fexofenadine", units = "mg", specimen = "administration site", verified = TRUE),
    # Plasma fexofenadine was the modelled analyte (Fig. 3 axis 'Plasma
    # concentration of fexofenadine (ng/mL)').
    central = list(analyte = "fexofenadine", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    SNP_SLCO2B1_RS2306168_T_CARRIER = list(
      description = "SLCO2B1 c.1457C>T (rs2306168, p.Ser486Phe) T-allele carrier indicator: 1 = 1457CT or 1457TT, 0 = 1457CC.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (1457CC, T-allele non-carrier)",
      notes = paste(
        "Time-fixed germline genotype. The paper groups subjects as CC",
        "(T allele non-carrier) versus CT/TT (carriers). Enters V/F as",
        "exp(dV/FdSLCO2B1 * (CT/TT = 1)) with 0.66 (Formula 2) and CL/F as",
        "(1 + dCL/FdSLCO2B1 * (CT/TT = 1)) with 0.68 (Formula 4); values",
        "from Supplementary Table S7. Source cohort: 5 CC, 5 CT and 4 TT",
        "(Supplementary Table S1). The rsID is not printed in the paper; it",
        "is the dbSNP identifier of SLCO2B1 c.1457C>T."
      ),
      source_name = "SLCO2B1 1457CT/TT (CT/TT = 1)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 14L,
    n_studies = 1L,
    age_range = "22.8-27.0 years (as printed in Supplementary Table S1)",
    weight_range = "62.8-67.5 kg (as printed in Supplementary Table S1)",
    height_range = "172.6-176.5 cm (as printed in Supplementary Table S1)",
    sex_female_pct = 0,
    race_ethnicity = c(Asian = 100),
    disease_state = "Healthy adult male volunteers.",
    dose_range = paste(
      "Single 60 mg oral dose. The paper's 180 mg single-dose and 180 mg",
      "q12h x 10 profiles (Figure 5, Tables 3 and 4) are simulations that",
      "rely on the reported dose linearity of fexofenadine over 10-800 mg."
    ),
    genotype = "SLCO2B1 c.1457C>T: 5 CC, 5 CT, 4 TT (Supplementary Table S1).",
    regions = "Japan (Supplementary Table S1: 'estimated to Japanese').",
    notes = paste(
      "Retrospective model fitted in Phoenix NLME 8.3 (FOCE-ELS with",
      "eta-epsilon interaction) to the published genotype-group mean +/- SD",
      "fexofenadine profiles of Imanaga 2011, digitised with",
      "WebPlotDigitizer; for each group the mean, the mean +/- SD and the",
      "25% / 75% points within the SD interval were taken as representative",
      "profiles (Methods 'Research process'). About 13 samples per profile up",
      "to 12 h (Supplementary Table S1)."
    )
  )

  ini({
    # All values: Supplementary Table S7, 'Estimate' column. Typical values
    # refer to the SLCO2B1 1457CC (T-allele non-carrier) reference.
    lka <- log(1.48);   label("Absorption rate constant (1/h)")                # Table S7, tvKa = 1.48 (SE 0.21, RSE 13.99%)
    lvc <- log(146.90); label("Apparent volume of distribution V/F, SLCO2B1 1457CC (L)") # Table S7, tvV/F = 146.90 (SE 13.37, RSE 9.10%)
    lcl <- log(35.69);  label("Apparent clearance CL/F, SLCO2B1 1457CC (L/h)") # Table S7, tvCL/F = 35.69 (SE 3.82, RSE 10.71%)
    ltlag <- log(0.27); label("Absorption lag time (h)")                       # Table S7, tvtlag = 0.27 (SE 0.01, RSE 3.12%)

    # Genotype effects (Formulas 2 and 4). Table S7 labels the V/F row
    # 'dV/FdSLCO2B1 CC', but Formula 2 applies it to (CT/TT = 1), and only
    # that reading gives the larger V/F in carriers that Table 3 reports
    # (NCA V/F 334.45 L CT/TT vs 166.90 L CC; the text's '2.00-fold').
    cov_slco2b1_vc <- 0.66; label("Exponential coefficient of SLCO2B1 1457T carriage on V/F (unitless)") # Table S7, dV/FdSLCO2B1 = 0.66 (SE 0.13, RSE 19.39%)
    cov_slco2b1_cl <- 0.68; label("Fractional change in CL/F for SLCO2B1 1457T carriers (unitless)")    # Table S7, dCL/FdSLCO2B1 CT/TT = 0.68 (SE 0.20, RSE 29.91%)

    # IIV: exponential on Ka, tlag, V/F and CL/F with a V/F-CL/F covariance
    # (Table S5 model 7). The diagonal omega^2 values are taken as
    # (IIV% / 100)^2 from Table S7's 'IIV (%)' column (footnote a: 100 *
    # sqrt(omega^2)), which round back to every printed omega^2:
    #   Ka  : 0.4216^2 = 0.1777  -> 0.18
    #   V/F : 0.3233^2 = 0.1045  -> 0.10
    #   CL/F: 0.2927^2 = 0.08567 -> 0.09
    #   tlag: 0.0847^2 = 0.00717 -> 0.01
    # The covariance has no IIV% column and is used as printed (0.09),
    # giving a V/F-CL/F correlation of 0.95.
    etalka ~ 0.1777                    # Table S7, omega^2 Ka = 0.18 (RSE 37.56%, IIV 42.16%)
    etaltlag ~ 0.00717                 # Table S7, omega^2 tlag = 0.01 (RSE 37.73%, IIV 8.47%)
    etalvc + etalcl ~ c(
      0.1045,
      0.09, 0.08567
    )                                  # Table S7, omega^2 V/F = 0.10 (IIV 32.33%), omega^2 V/F-CL/F = 0.09, omega^2 CL/F = 0.09 (IIV 29.27%)

    # Log-additive residual error (Table S3 model 01-01-02, selected); Phoenix
    # reports the standard deviation of epsilon on the log scale.
    expSd <- 0.13; label("Log-additive residual error SD on the log scale (unitless)") # Table S7, epsilon = 0.13 (SE 0.01, RSE 7.13%)
  })

  model({
    # Formula 5: Ka = tvKa * exp(eta Ka)
    ka <- exp(lka + etalka)
    # Formula 6: tlag = tvtlag * exp(eta tlag)
    tlag <- exp(ltlag + etaltlag)
    # Formula 2: V/F = tvV/F * exp(dV/FdSLCO2B1 * (CT/TT = 1)) * exp(eta V/F)
    vc <- exp(lvc + etalvc + cov_slco2b1_vc * SNP_SLCO2B1_RS2306168_T_CARRIER)
    # Formula 4: CL/F = tvCL/F * (1 + dCL/FdSLCO2B1 * (CT/TT = 1)) * exp(eta
    # CL/F). The printed formula reads 'tvV/F' and 'eta V/F' on the
    # right-hand side, a typesetting slip shared with Formula 3.
    cl <- exp(lcl + etalcl) * (1 + cov_slco2b1_cl * SNP_SLCO2B1_RS2306168_T_CARRIER)

    kel <- cl / vc

    # One compartment, first-order absorption with lag time (Table S3
    # model 01-01 'Add tlag' selected).
    d/dt(depot) <- -ka * depot
    alag(depot) <- tlag
    d/dt(central) <- ka * depot - kel * central

    # mg / L = ug/mL; x 1000 gives ng/mL, the paper's concentration unit.
    Cc <- 1000 * central / vc
    Cc ~ lnorm(expSd)
  })
}
