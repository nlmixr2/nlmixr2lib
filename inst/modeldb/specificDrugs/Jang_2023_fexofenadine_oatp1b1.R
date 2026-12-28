Jang_2023_fexofenadine_oatp1b1 <- function() {
  description <- paste(
    "One-compartment population PK model with first-order absorption and no",
    "lag time for oral fexofenadine in healthy Caucasian adults genotyped for",
    "SLCO1B1 (OATP1B1) c.521T>C (Jang 2023, 'OATP1B1 model'; n = 20; single",
    "180 mg oral dose). The SLCO1B1 c.521T>C genotype acts on apparent",
    "clearance as a fractional change from the 521TT reference (-25% for",
    "521TC, -54% for 521CC). IIV on Ka, V/F and CL/F; log-additive (lognormal)",
    "residual error. The model was fitted to pseudo-individual profiles",
    "digitised from published genotype-group mean +/- SD curves (Niemi 2005),",
    "not to individual subject data, so its IIV describes the spread of those",
    "summary curves. Ka (0.28 1/h) is well below CL/F / V/F (about 1.16 1/h),",
    "so the terminal phase is absorption-rate limited (flip-flop)."
  )
  reference <- paste(
    "Jang JH, Jeong SH, Lee YB (2023).",
    "Quantitative assessment of the relevance of organic-anion-transporting-",
    "polypeptide 1B1 and 2B1 polymorphisms in fexofenadine pharmacokinetic",
    "variants via pharmacometrics.",
    "J Pharm Anal 13(6):660-672.",
    "doi:10.1016/j.jpha.2023.04.001.",
    "Parameter values are from Supplementary Table S6; the covariate",
    "equation is main-text Formula 3. Source data: Niemi M, Kivisto KT,",
    "Hofmann U et al. Br J Clin Pharmacol 2005;59:602-604",
    "(doi:10.1111/j.1365-2125.2005.02354.x).",
    sep = " "
  )
  vignette <- "Jang_2023_fexofenadine"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  compartmentData <- list(
    # Single oral 180 mg fexofenadine dose (Fig. 2 caption, Table 1 title).
    depot = list(analyte = "fexofenadine", units = "mg", specimen = "administration site", verified = TRUE),
    # Plasma fexofenadine was the modelled analyte (Fig. 2 axis 'Plasma
    # concentration of fexofenadine (ng/mL)').
    central = list(analyte = "fexofenadine", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    SNP_SLCO1B1_RS4149056_HET = list(
      description = "SLCO1B1 c.521T>C (rs4149056) heterozygous (521TC) indicator: 1 = 521TC, 0 = otherwise.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (521TT when SNP_SLCO1B1_RS4149056_HOM is also 0)",
      notes = paste(
        "Time-fixed germline genotype. Enters CL/F as the factor",
        "(1 + dCL/FdSLCO1B1TC * TC) with dCL/FdSLCO1B1TC = -0.25 (main-text",
        "Formula 3; Supplementary Table S6). Source cohort: 8 of 20 subjects",
        "were 521TC (Supplementary Table S1)."
      ),
      source_name = "SLCO1B1 521TC (TC = 1)"
    ),
    SNP_SLCO1B1_RS4149056_HOM = list(
      description = "SLCO1B1 c.521T>C (rs4149056) homozygous-variant (521CC) indicator: 1 = 521CC, 0 = otherwise.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (521TT when SNP_SLCO1B1_RS4149056_HET is also 0)",
      notes = paste(
        "Time-fixed germline genotype. Enters CL/F as the factor",
        "(1 + dCL/FdSLCO1B1CC * CC) with dCL/FdSLCO1B1CC = -0.54 (main-text",
        "Formula 3; Supplementary Table S6). Source cohort: 2 of 20 subjects",
        "were 521CC (Supplementary Table S1), so this effect rests on two",
        "digitised group-mean curves."
      ),
      source_name = "SLCO1B1 521CC (CC = 1)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 20L,
    n_studies = 1L,
    age_range = "28.0-32.4 years (as printed in Supplementary Table S1)",
    weight_range = "65.3-74.4 kg (as printed in Supplementary Table S1)",
    sex_female_pct = 55,
    race_ethnicity = c(White = 100),
    disease_state = "Healthy adult volunteers.",
    dose_range = paste(
      "Single 180 mg oral dose. The paper's 180 mg q12h x 10 multiple-dose",
      "profiles (Figure 2 bottom, Table 2) are simulations, not observations."
    ),
    genotype = "SLCO1B1 c.521T>C: 10 TT, 8 TC, 2 CC (Supplementary Table S1).",
    regions = "Germany (Supplementary Table S1: 'Caucasian (estimated to German)').",
    notes = paste(
      "Retrospective model fitted in Phoenix NLME 8.3 (FOCE-ELS with",
      "eta-epsilon interaction) to the published genotype-group mean +/- SD",
      "fexofenadine profiles of Niemi 2005, digitised with WebPlotDigitizer;",
      "for each group the mean, the mean +/- SD and the 25% / 75% points",
      "within the SD interval were taken as representative profiles",
      "(Methods 'Research process'). About 12 samples per profile up to 12 h",
      "(Supplementary Table S1). 9 male, 11 female."
    )
  )

  ini({
    # All values: Supplementary Table S6, 'Estimate' column. Typical values
    # refer to the SLCO1B1 521TT reference genotype.
    lka <- log(0.28);  label("Absorption rate constant (1/h)")             # Table S6, tvKa = 0.28 (SE 0.02, RSE 5.60%)
    lvc <- log(61.36); label("Apparent volume of distribution V/F (L)")    # Table S6, tvV/F = 61.36 (SE 6.28, RSE 10.23%)
    lcl <- log(70.99); label("Apparent clearance CL/F, SLCO1B1 521TT (L/h)") # Table S6, tvCL/F = 70.99 (SE 4.42, RSE 6.23%)

    # Fractional change in CL/F by SLCO1B1 c.521T>C genotype (Formula 3).
    cov_slco1b1_het_cl <- -0.25; label("Fractional change in CL/F for SLCO1B1 521TC (unitless)") # Table S6, dCL/FdSLCO1B1TC = -0.25 (SE 0.06, RSE 24.16%)
    cov_slco1b1_hom_cl <- -0.54; label("Fractional change in CL/F for SLCO1B1 521CC (unitless)") # Table S6, dCL/FdSLCO1B1CC = -0.54 (SE 0.06, RSE 10.57%)

    # IIV: exponential on Ka, V/F and CL/F (Formulas 1, 3, 5). The omega^2
    # column of Table S6 is rounded to two decimals; its 'IIV (%)' column is
    # 100 * sqrt(omega^2) (footnote a) to four significant figures, so the
    # variances are taken as (IIV% / 100)^2, which round back to every
    # printed omega^2:
    #   Ka  : 0.1281^2 = 0.01641 -> 0.02
    #   V/F : 0.2591^2 = 0.06713 -> 0.07
    #   CL/F: 0.1733^2 = 0.03003 -> 0.03
    etalka ~ 0.01641 # Table S6, omega^2 Ka = 0.02 (RSE 85.12%, IIV 12.81%)
    etalvc ~ 0.06713 # Table S6, omega^2 V/F = 0.07 (RSE 68.82%, IIV 25.91%)
    etalcl ~ 0.03003 # Table S6, omega^2 CL/F = 0.03 (RSE 32.98%, IIV 17.33%)

    # Log-additive residual error (Table S2 model 01-05, selected); Phoenix
    # reports the standard deviation of epsilon on the log scale.
    expSd <- 0.11; label("Log-additive residual error SD on the log scale (unitless)") # Table S6, epsilon = 0.11 (SE 0.01, RSE 10.79%)
  })

  model({
    # Formula 5: Ka = tvKa * exp(eta Ka)
    ka <- exp(lka + etalka)
    # Formula 1: V/F = tvV/F * exp(eta V/F)
    vc <- exp(lvc + etalvc)
    # Formula 3: CL/F = tvCL/F * (1 + dTC * (TC = 1)) * (1 + dCC * (CC = 1))
    # * exp(eta CL/F). The printed formula reads 'tvV/F' and 'eta V/F' on the
    # right-hand side, a typesetting slip: the Table S6 typical CL/F and the
    # Table 1 NCA CL/F by genotype (75.87 / 56.93 / 34.86 L/h) match tvCL/F.
    cl <- exp(lcl + etalcl) *
      (1 + cov_slco1b1_het_cl * SNP_SLCO1B1_RS4149056_HET) *
      (1 + cov_slco1b1_hom_cl * SNP_SLCO1B1_RS4149056_HOM)

    kel <- cl / vc

    # One compartment, first-order absorption, no lag time (Table S2
    # model 01 selected over 01-01 'Add tlag').
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # mg / L = ug/mL; x 1000 gives ng/mL, the paper's concentration unit.
    Cc <- 1000 * central / vc
    Cc ~ lnorm(expSd)
  })
}
