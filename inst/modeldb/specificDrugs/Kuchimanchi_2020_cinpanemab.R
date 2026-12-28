Kuchimanchi_2020_cinpanemab <- function() {
  description <- paste(
    "Three-compartment population PK model for intravenous cinpanemab",
    "(BIIB054), a human anti-aggregated-alpha-synuclein IgG1 antibody, in",
    "healthy volunteers (Kuchimanchi 2020): a two-compartment serum model with",
    "linear elimination from central plus a cerebrospinal-fluid (CSF)",
    "compartment linked to central by first-order rate constants, with",
    "estimated body-weight power effects on CL and V1.",
    sep = " "
  )
  reference <- paste(
    "Kuchimanchi M, Monine M, Kandadi Muralidharan K, Woodward C, Penner N.",
    "Phase II Dose Selection for Alpha Synuclein-Targeting Antibody",
    "Cinpanemab (BIIB054) Based on Target Protein Binding Levels in the",
    "Brain. CPT Pharmacometrics Syst Pharmacol. 2020;9(9):515.",
    "doi:10.1002/psp4.12538.",
    sep = " "
  )
  vignette <- "Kuchimanchi_2020_cinpanemab"
  units <- list(time = "h", dosing = "mg", concentration = "ug/mL")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power function (WT / 70)^exponent on CL (exponent 0.851) and V1",
        "(exponent 0.588), both estimated; reference 70 kg (Kuchimanchi 2020",
        "Methods 'PopPK modeling' and the supplementary control stream",
        "'(BW/70)**THETA'). Body weight was the only covariate tested.",
        sep = " "
      ),
      source_name = "BW"
    )
  )

  compartmentData <- list(
    central = list(analyte = "cinpanemab", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "cinpanemab", units = "mg", specimen = "serum", verified = TRUE),
    csf = list(analyte = "cinpanemab", units = "mg", specimen = "CSF", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 34,
    n_studies = 1,
    age_range = "40-65 years (part 1 inclusion); mean 50 (SD 6.3) years",
    weight_range = "mean 76 (SD 10.5) kg",
    sex_female_pct = 38,
    disease_state = "healthy volunteers",
    dose_range = "single intravenous infusion of 1, 5, 15, 45, 90 or 135 mg/kg",
    regions = "not reported",
    notes = paste(
      "Part 1 (healthy volunteers) of the phase I single-ascending-dose study",
      "NCT02459886; part 2 (early Parkinson's disease) was still ongoing and",
      "was not included. 583 serum and 58 CSF concentrations were analysed;",
      "8 CSF samples below the 15 ng/mL limit of quantification (all in the",
      "1 and 5 mg/kg groups) were excluded. 62% of participants were men.",
      "Fitted in NONMEM 7.4 (FOCE-I, ADVAN6). Demographics are in",
      "Kuchimanchi 2020 Results, 'Summary of data for PopPK analysis'.",
      sep = " "
    )
  )

  ini({
    # Structural parameters: Kuchimanchi 2020 Table 1 'Estimate' column. The
    # supplementary control stream (final.ctl) carries initial estimates only;
    # its structure is followed, its numbers are not.
    lcl <- log(0.00465); label("Clearance CL for a 70 kg subject (L/h)")                                     # Table 1: tvCL 0.00465 L/h (RSE 5.1%)
    lvc <- log(2.43); label("Central volume V1 for a 70 kg subject (L)")                                    # Table 1: tvV1 2.43 L (RSE 2.9%)
    lq <- log(0.0183); label("Intercompartmental clearance Q (L/h)")                                        # Table 1: tvQ 0.0183 L/h (RSE 6.3%)
    lvp <- log(2.21); label("Peripheral volume V2 (L)")                                                     # Table 1: tvV2 2.21 L (RSE 3.0%)
    lv_csf <- fixed(log(0.175)); label("CSF compartment volume V3 (L)")                                      # Table 1: tvV3 0.175 L, no SE; Methods: 'V3 was fixed to 0.175 L'; final.ctl '0.175 FIX'
    lk_central_csf <- log(7.38e-7); label("Rate constant central to CSF, paper's K13 (1/h)")                # Table 1: tvK13 7.38E-07 1/h (RSE 10.2%)
    lk_csf_central <- log(0.00732); label("Rate constant CSF to central, paper's K31 (1/h)")                # Table 1: tvK31 0.00732 1/h (RSE 8.4%)

    cov_wt_cl <- 0.851; label("Power exponent of (WT/70) on CL (unitless)")                                   # Table 1: body-weight exponent on CL 0.851 (RSE 29.9%)
    cov_wt_vc <- 0.588; label("Power exponent of (WT/70) on V1 (unitless)")                                   # Table 1: body-weight exponent on V1 0.588 (RSE 36.8%)

    # IIV: Table 1 'IIV' rows report the OMEGA variance with the CV% (as
    # sqrt(omega^2)) in parentheses. Diagonal: no covariance is reported and
    # final.ctl has a diagonal $OMEGA. K31 and V3 carry no IIV (Methods).
    etalcl ~ 0.0645            # Table 1 IIV tvCL 0.0645 (25.4%)
    etalvc ~ 0.0192            # Table 1 IIV tvV1 0.0192 (13.9%)
    etalq ~ 0.0544             # Table 1 IIV tvQ 0.0544 (23.3%)
    etalvp ~ 0.0169            # Table 1 IIV tvV2 0.0169 (13.0%)
    etalk_central_csf ~ 0.2    # Table 1 IIV tvK13 0.2 (44.7%)

    # Residual error: final.ctl codes W = THETA(8)*IPRED (serum) and
    # W = THETA(9)*IPRED (CSF) with $SIGMA 1 FIX, so the Table 1 'Proportional
    # error' estimates are proportional SDs.
    propSd <- 0.0975; label("Proportional residual SD, serum Cc (fraction)")                                # Table 1: serum proportional error 0.0975 (RSE 3.3%)
    propSd_Ccsf <- 0.296; label("Proportional residual SD, CSF Ccsf (fraction)")                            # Table 1: CSF proportional error 0.296 (SE 4.04E-02)
  })

  model({
    # final.ctl $PK: TVCL = THETA(1)*(BW/70)**THETA(10);
    # TVV1 = THETA(2)*(BW/70)**THETA(11); all IIV exponential.
    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl
    vc <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc
    q <- exp(lq + etalq)
    vp <- exp(lvp + etalvp)
    v_csf <- exp(lv_csf)
    k_central_csf <- exp(lk_central_csf + etalk_central_csf)
    k_csf_central <- exp(lk_csf_central)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # final.ctl $DES (compartment 1 = central, 2 = peripheral, 3 = CSF)
    d/dt(central) <- -(kel + k12 + k_central_csf) * central + k21 * peripheral1 + k_csf_central * csf
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(csf) <- k_central_csf * central - k_csf_central * csf

    # Dose in mg and volumes in L give mg/L = ug/mL (the source data were in
    # ng/mL via S1 = V1/1000, S3 = V3/1000).
    Cc <- central / vc
    Ccsf <- csf / v_csf

    Cc ~ prop(propSd)
    Ccsf ~ prop(propSd_Ccsf)
  })
}
