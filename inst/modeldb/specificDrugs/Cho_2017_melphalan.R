Cho_2017_melphalan <- function() {
  description <- paste(
    "Two-compartment population PK model for high-dose intravenous melphalan",
    "in adults with multiple myeloma before autologous stem cell",
    "transplantation (Cho 2017). Final covariate model typical values; the",
    "covariate coefficients (creatinine clearance and hematocrit on CL,",
    "SLC7A5 rs4240803 on V2, allometric fat-free mass) were not published",
    "and are fixed(0) placeholders."
  )
  reference <- paste(
    "Cho YK, Sborov DW, Lamprecht M, Li J, Wang J, Hade EM, Gao Y, Tackett K,",
    "Williams N, Benson DM, Efebera YA, Rosko AE, Devine SM, Poi M,",
    "Hofmeister CC, Phelps MA. Associations of High-Dose Melphalan",
    "Pharmacokinetics and Outcomes in the Setting of a Randomized Cryotherapy",
    "Trial. Clin Pharmacol Ther. 2017;102(3):511-519. doi:10.1002/cpt.644.",
    sep = " "
  )
  vignette <- "Cho_2017_melphalan"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")
  dosing <- "central"

  compartmentData <- list(
    central = list(analyte = "melphalan", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "melphalan", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    FFM = list(
      description = "Fat-free mass (Janmahasatian 2005 formula from total body weight and BMI)",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Baseline. 'Allometric-scaled fat free mass' is retained in the final",
        "model (Supplementary Table 1, forward-addition dOFV -27.665,",
        "backward-elimination dOFV 28.039) but neither the allometric",
        "exponents, the parameters they apply to, nor the reference FFM are",
        "printed. Exponents are fixed(0) placeholders; reference 60 kg is the",
        "PK-cohort median (Supplementary Table 3: 59.9 kg) rounded, a",
        "maintainers' choice that has no numerical effect while the exponents",
        "are 0."
      ),
      source_name = "Fat free mass"
    ),
    CRCL = list(
      description = "Creatinine clearance (Cockcroft-Gault with total body weight) normalized to 1.73 m^2 body surface area",
      units = "mL/min/1.73 m^2",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Baseline. Retained on CL (Supplementary Table 1, forward-addition",
        "dOFV -51.043, backward-elimination dOFV 41.826); the functional form",
        "and coefficient are not printed. Power-form placeholder with",
        "exponent fixed(0); reference 90 mL/min/1.73 m^2 is a maintainers'",
        "rounded value (the normalized median is not reported)."
      ),
      source_name = "Creatinine clearance"
    ),
    HCT = list(
      description = "Hematocrit",
      units = "%",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Baseline. Retained on CL at the 0.05 backward-elimination cut-off",
        "(Supplementary Table 1, dOFV -4.808 / 4.808); the functional form and",
        "coefficient are not printed. Power-form placeholder with exponent",
        "fixed(0); reference 32.5 % is the PK-cohort median (Supplementary",
        "Table 3)."
      ),
      source_name = "Hematocrit"
    ),
    SNP_SLC7A5_RS4240803_A_COUNT = list(
      description = "SLC7A5 rs4240803 minor (A) allele count: 0 = GG, 1 = AG, 2 = AA",
      units = "(count)",
      type = "continuous",
      notes = paste(
        "Germline genotype. Retained on V2 (Supplementary Table 1,",
        "forward-addition dOFV -15.123, backward-elimination dOFV 10.958); the",
        "genotype coding used in the model (allele count, carrier or",
        "homozygous indicator), the functional form and the coefficient are",
        "not printed. Allele-count placeholder with coefficient fixed(0).",
        "Reference as the source reports it: 0 (GG, homozygous major allele)."
      ),
      source_name = "SLC7A5 genotype (rs4240803)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 118,
    n_studies = 1,
    age_range = "35-72 years",
    age_median = "59 years",
    weight_range = "45.41-145.33 kg",
    weight_median = "84.05 kg",
    sex_female_pct = 42,
    race_ethnicity = "87% White, 13% Other (randomized cohort of 146)",
    disease_state = "Multiple myeloma, high-dose melphalan conditioning before autologous stem cell transplantation",
    dose_range = "Single 30-minute IV infusion of 200 mg/m^2 (84%; median 392 mg, range 278-486 mg) or 140 mg/m^2 (16%; range 192-350 mg) on day -2",
    regions = "United States (The Ohio State University, single centre)",
    ffm_median = "59.9 kg (range 31.3-81.9)",
    hct_median = "32.5 % (range 20.6-44.6)",
    notes = paste(
      "Randomized non-inferiority trial of 2- vs 6-hour oral cryotherapy",
      "(NCT01653106). PK samples from 119 patients, one excluded, 118 in the",
      "population PK analysis (Supplementary Methods); PK-cohort",
      "characteristics from Supplementary Table 3 (male = 69, female = 50).",
      "SLC7A5 rs4240803 genotype available for 105 patients (GG 50, AG 47, AA 9)."
    )
  )

  ini({
    lcl <- log(29.0); label("Clearance (L/h)") # Table 3 covariate model CL = 29.0 L/hr (RSE 3.4%)
    lvc <- log(19.5); label("Central volume of distribution V1 (L)") # Table 3 covariate model V1 = 19.5 L (RSE 6.1%)
    lq <- log(28.6); label("Intercompartmental clearance (L/h)") # Table 3 covariate model Q = 28.6 L/hr (RSE 9.5%)
    lvp <- log(20.9); label("Peripheral volume of distribution V2 (L)") # Table 3 covariate model V2 = 20.9 L (RSE 5.7%)

    vp_eta_scale <- 1.31; label("Scale factor on the shared CL random effect for V2 (unitless)") # Table 3 covariate model 'Shared ETA Scale Factor' = 1.31 (RSE 9.8%); Results: IPVV2 = THETA(n) x IPVCL

    # Covariate coefficients retained in the final model but not printed in the
    # paper or its supplement (Supplementary Table 1 gives only the dOFV).
    cov_crcl_cl <- fixed(0); label("Power exponent of CRCL on CL; unreported in source (unitless)") # unreported in source; placeholder (Supplementary Table 1 'Creatinine clearance on CL')
    cov_hct_cl <- fixed(0); label("Power exponent of HCT on CL; unreported in source (unitless)") # unreported in source; placeholder (Supplementary Table 1 'Hematocrit on CL')
    cov_snp_slc7a5_rs4240803_vp <- fixed(0); label("Exponential effect per SLC7A5 rs4240803 minor allele on V2; unreported in source (unitless)") # unreported in source; placeholder (Supplementary Table 1 'SLC7A5 genotype on V2')
    cov_ffm_cl <- fixed(0); label("Allometric exponent of FFM on CL; unreported in source (unitless)") # unreported in source; placeholder (Supplementary Table 1 'Fat free mass in allometric scale')
    cov_ffm_vc <- fixed(0); label("Allometric exponent of FFM on V1; unreported in source (unitless)") # unreported in source; placeholder (Supplementary Table 1 'Fat free mass in allometric scale')
    cov_ffm_q <- fixed(0); label("Allometric exponent of FFM on Q; unreported in source (unitless)") # unreported in source; placeholder (Supplementary Table 1 'Fat free mass in allometric scale')
    cov_ffm_vp <- fixed(0); label("Allometric exponent of FFM on V2; unreported in source (unitless)") # unreported in source; placeholder (Supplementary Table 1 'Fat free mass in allometric scale')

    etalcl ~ 0.075999 # Table 3 covariate model IPVCL = 28.1 %CV; omega^2 = log(1 + 0.281^2); shared with V2 via vp_eta_scale
    etalvc ~ 0.070869 # Table 3 covariate model IPVV1 = 27.1 %CV; omega^2 = log(1 + 0.271^2)
    etalq ~ 0.259233 # Table 3 covariate model IPVQ = 54.4 %CV; omega^2 = log(1 + 0.544^2)

    propSd <- 0.23854; label("Proportional residual error (fraction)") # Table 3 covariate model epsilon (proportional) = 0.0569 read as the NONMEM SIGMA variance; SD = sqrt(0.0569)
  })
  model({
    # Covariate scaling; every exponent is a fixed(0) placeholder, so each
    # factor is 1 and the model returns the final-model typical values.
    ffm_ratio <- FFM / 60
    cov_cl <- ffm_ratio^cov_ffm_cl * (CRCL / 90)^cov_crcl_cl * (HCT / 32.5)^cov_hct_cl
    cov_vc <- ffm_ratio^cov_ffm_vc
    cov_q <- ffm_ratio^cov_ffm_q
    cov_vp <- ffm_ratio^cov_ffm_vp * exp(cov_snp_slc7a5_rs4240803_vp * SNP_SLC7A5_RS4240803_A_COUNT)

    cl <- exp(lcl + etalcl) * cov_cl
    vc <- exp(lvc + etalvc) * cov_vc
    q <- exp(lq + etalq) * cov_q
    vp <- exp(lvp + vp_eta_scale * etalcl) * cov_vp

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d / dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d / dt(peripheral1) <- k12 * central - k21 * peripheral1

    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
