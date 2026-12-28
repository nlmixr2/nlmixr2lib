Zhai_2024_cyclosporine <- function() {
  description <- paste(
    "Two-compartment population pharmacokinetic model for oral",
    "cyclosporine (Neoral) in adult kidney transplant recipients one week",
    "after transplantation (Zhai 2024, MECANO trial; 'multivariate model'",
    "of Table S1). Absorption runs through one transit compartment with",
    "the transfer rate equal to ka (depot -> transit1 -> central).",
    "Bioavailability is fixed at 0.5 and reduced by concomitant",
    "high-dose prednisolone (>= 20 mg/day). Clearance and central volume",
    "scale with body weight (reference 76 kg), and CYP3A4*22 carriers",
    "have lower clearance. Covariate equations follow the authors'",
    "published NONMEM code (Moes 2014)."
  )
  reference <- paste(
    "Zhai Q, Moes DJAR, van Gelder T, van der Lee M, Sanders JS, Bemelman",
    "FJ, de Fijter JW, Klein K, Schwab M, Swen JJ.",
    "The effect of genetic variants in the transcription factor TSPYL",
    "family on the CYP3A4 mediated cyclosporine metabolism in kidney",
    "transplant patients.",
    "Clin Transl Sci. 2024;17(2):e13729. doi:10.1111/cts.13729.",
    "Covariate equations and absorption structure from the authors'",
    "NONMEM control stream: Moes DJAR, Swen JJ, den Hartigh J, et al.",
    "Effect of CYP3A4*22, CYP3A5*3, and CYP3A combined genotypes on",
    "cyclosporine, everolimus, and tacrolimus pharmacokinetics in renal",
    "transplantation. CPT Pharmacometrics Syst Pharmacol. 2014;3:e100.",
    "doi:10.1038/psp.2013.78."
  )
  vignette <- "Zhai_2024_cyclosporine"
  units <- list(time = "h", dosing = "mg", concentration = "ug/L")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power model on CL and Vc centred at 76 kg:",
        "CL = exp(lcl) * (WT / 76)^0.496 and Vc = exp(lvc) * (WT / 76)^1.39",
        "(Zhai 2024 Table S1 exponents; the 76 kg reference is the",
        "MECANO-cohort median written in the authors' control stream,",
        "Moes 2014 Supplementary Model 1, 'TVCL=THETA(2)*(BW/76)**THETA(7)').",
        "Q and Vp are not weight-scaled."
      ),
      source_name = "BW"
    ),
    PRED_DOSE = list(
      description = paste(
        "Concomitant prednisolone daily dose (mg/day). Used only as the",
        "high-dose indicator PRED_DOSE >= 20 mg/day on bioavailability."
      ),
      units = "mg/day",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Zhai 2024 Table S1 row 'Prednisolon dose' = -0.547. The control",
        "stream (Moes 2014 Supplementary Model 1) defines",
        "'IF(DDPR.GE.20)HPR=1' and 'TVF1=THETA(6)*(1+THETA(9)*HPR)', so",
        "F = 0.5 * (1 - 0.547) = 0.2265 when PRED_DOSE >= 20 mg/day.",
        "In the MECANO protocol prednisolone was tapered from 50 mg twice",
        "daily (IV) to 10 mg once daily (oral), so the week-1 profiles",
        "analysed here are mostly in the high-dose stratum."
      ),
      source_name = "DDPR"
    ),
    SNP_CYP3A4_RS35599367 = list(
      description = paste(
        "CYP3A4*22 (rs35599367) carrier indicator: 1 = at least one *22",
        "allele, 0 = *1/*1."
      ),
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = paste(
        "Zhai 2024 Table S1 row 'CYP3A4*22' = -0.109; control stream",
        "'IF(CYP3A4.GT.1) COV1=THETA(14)' and 'CL = TVCL*(1+COV1)', so",
        "carriers have 10.9% lower CL. Cohort (Table 1): 258 *1/*1,",
        "32 *1/*22, 2 unknown (excluded from the multivariate model)."
      ),
      source_name = "CYP3A4"
    )
  )

  covariatesDataExcluded <- list(
    SNP_TSPYL1_RS3828743_HOM = list(
      description = paste(
        "TSPYL1 rs3828743 homozygous-variant (AA) indicator; 1 = AA,",
        "0 = GA or GG (recessive model)."
      ),
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = paste(
        "The paper's question. It was NOT a parameter of the population",
        "PK model: Table S1 has no rs3828743 coefficient. The effect was",
        "tested by Mann-Whitney U tests on the empirical-Bayes CL/F of the",
        "multivariate model (Table 3: AA median 28.72 L/h, n = 15, vs",
        "GA/GG 35.03 L/h, n = 228, p = 0.018), so it cannot be simulated",
        "from this model."
      ),
      source_name = "rs3828743"
    ),
    SEXF = list(
      description = "Female sex indicator (1 = female)",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = paste(
        "Used only for the sex-stratified post-hoc comparison of",
        "empirical-Bayes CL/F (Table 4, Figures S2-S3); not a model",
        "covariate."
      ),
      source_name = "gender"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "cyclosporine", units = "mg", specimen = "administration site", verified = TRUE),
    transit1 = list(analyte = "cyclosporine", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "cyclosporine", units = "mg", specimen = "whole blood", verified = TRUE),
    peripheral1 = list(analyte = "cyclosporine", units = "mg", specimen = "whole blood", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 244L,
    n_studies = 1L,
    age_range = "Women mean 50 (IQR 42-59) years; men mean 51 (IQR 42-61) years",
    weight_range = paste(
      "Not reported by Zhai 2024 (BMI women 25.4, IQR 22.2-29.0; men",
      "25.3, IQR 22.8-27.6 kg/m^2). The parent MECANO cyclosporine cohort",
      "(Moes 2014, n = 298) weighed 77 +/- 15 kg (range 41-141 kg)."
    ),
    sex_female_pct = 36,
    race_ethnicity = "About 90% of European descent",
    disease_state = paste(
      "Adult kidney transplant recipients in the MECANO trial (NTR1615),",
      "first pharmacokinetic occasion (1 week after transplantation)."
    ),
    dose_range = paste(
      "Oral cyclosporine started at 4 mg/kg twice daily, then adjusted by",
      "AUC0-12h-guided therapeutic drug monitoring."
    ),
    regions = "The Netherlands",
    co_medication = paste(
      "Basiliximab induction, mycophenolate sodium and tapering",
      "prednisolone (50 mg twice daily IV tapered to 10 mg daily oral)."
    ),
    notes = paste(
      "292 recipients were genotyped (105 women, 187 men; Table 1). The",
      "multivariate model used patients with both TSPYL and CYP3A4*22",
      "genotypes (244 in the univariate comparison; 243 in Table 3).",
      "Whole-blood concentrations by fluorescence polarization immunoassay",
      "at 0, 1, 2, 3, 4, 5 and 6 h post-dose. NONMEM 7.4.4."
    )
  )

  ini({
    # Structural parameters: Zhai 2024 Table S1, 'Multivariate model' column.
    # Table S1 heads these 'CL/F', 'Q/F', 'V3/F', 'V2/F' but also lists
    # 'F (fixed) 0.5'; they are the parameters that the fixed F divides
    # (Moes 2014 control stream: F1 = 0.5 * ..., K20 = CL/V2), so the
    # apparent clearance is exp(lcl) / F.
    lka <- log(1.59)
    label("Absorption and transit rate constant ka (1/h)")
    # Table S1 'Ka (h-1)' = 1.59 (RSE 16%)

    lcl <- log(8)
    label("Clearance CL at WT = 76 kg, CYP3A4*22 non-carrier (L/h)")
    # Table S1 'CL/F (l/h)' = 8 (RSE 9%)

    lvc <- log(34.1)
    label("Central volume Vc at WT = 76 kg (L)")
    # Table S1 'V2/F (l)' = 34.1 (RSE 9%)

    lq <- log(5.14)
    label("Intercompartmental clearance Q (L/h)")
    # Table S1 'Q/F (l/h)' = 5.14 (RSE 14%)

    lvp <- log(110)
    label("Peripheral volume Vp (L)")
    # Table S1 'V3/F (l)' = 110 (RSE 16%)

    lfdepot <- fixed(log(0.5))
    label("Oral bioavailability F, prednisolone < 20 mg/day (fraction)")
    # Table S1 'F (fixed)' = 0.5

    # Covariate effects: Zhai 2024 Table S1, functional forms from the
    # Moes 2014 control stream (Supplementary Model 1).
    cov_wt_cl <- 0.496
    label("Power exponent of WT/76 on CL (unitless)")
    # Table S1 'BW on CL/F' = 0.496 (RSE 22%)

    cov_wt_vc <- 1.39
    label("Power exponent of WT/76 on Vc (unitless)")
    # Table S1 'BW on V2/F' = 1.39 (RSE 16%)

    cov_pred_dose_high_f <- -0.547
    label("Fractional change in F for PRED_DOSE >= 20 mg/day (unitless)")
    # Table S1 'Prednisolon dose' = -0.547 (RSE 4%); acts on F, see vignette

    cov_snp_cyp3a4_rs35599367_cl <- -0.109
    label("Fractional change in CL for CYP3A4*22 carriers (unitless)")
    # Table S1 'CYP3A4*22' = -0.109 (RSE 54%)

    # IIV: Table S1 reports CV%; omega^2 = log(1 + CV^2). No covariance
    # is reported, so the etas are independent.
    etalka ~ 0.30925
    # Table S1 'IIV Ka (CV%)' = 60.2: log(1 + 0.602^2)
    etalcl ~ 0.07087
    # Table S1 'IIV CL/F (CV%)' = 27.1: log(1 + 0.271^2)
    etalvc ~ 0.06986
    # Table S1 'IIV Vc/F (CV%)' = 26.9: log(1 + 0.269^2)

    # Residual error: Table S1 'Proportional error' = 0.115, read as the
    # NONMEM SIGMA variance (see vignette); SD = sqrt(0.115).
    propSd <- 0.33912
    label("Proportional residual error (fraction)")
    # Table S1 'Proportional error' = 0.115 (variance); sqrt(0.115) = 0.33912
  })

  model({
    # High-dose prednisolone indicator (control stream: IF(DDPR.GE.20)HPR=1)
    pred_high <- (PRED_DOSE >= 20)

    ka <- exp(lka + etalka)
    cl <- exp(lcl + etalcl) * (WT / 76)^cov_wt_cl *
      (1 + cov_snp_cyp3a4_rs35599367_cl * SNP_CYP3A4_RS35599367)
    vc <- exp(lvc + etalvc) * (WT / 76)^cov_wt_vc
    q <- exp(lq)
    vp <- exp(lvp)
    fdepot <- exp(lfdepot) * (1 + cov_pred_dose_high_f * pred_high)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Control stream ADVAN5: dose compartment -> transit (K14 = KA) ->
    # central (K42 = K14), two-compartment disposition.
    d/dt(depot) <- -ka * depot
    d/dt(transit1) <- ka * depot - ka * transit1
    d/dt(central) <- ka * transit1 - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    f(depot) <- fdepot

    # Dose in mg, volume in L: central / vc is mg/L; x 1000 gives ug/L.
    Cc <- 1000 * central / vc
    Cc ~ prop(propSd)
  })
}
