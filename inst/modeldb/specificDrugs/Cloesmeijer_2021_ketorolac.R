Cloesmeijer_2021_ketorolac <- function() {
  description <- "Enantiomer-specific population PK model for IV racemic ketorolac pooled across infants, children and adults (Cloesmeijer 2021 BJCP): three-compartment model for S-ketorolac and two-compartment model for R-ketorolac, jointly fit with a full 6 x 6 IIV block across both enantiomers, fixed allometric body-weight scaling (reference 70 kg; exponent 0.75 on clearances, 1 on volumes) and no maturation function. Proportional residual error is estimated separately for the two Lynn infant studies and for the three adult/child studies."
  reference <- paste(
    "Cloesmeijer ME, van Esdonk MJ, Lynn AM, Smits A, Tibboel D, Daali Y,",
    "Olkkola KT, Allegaert K, Mian P. (2021).",
    "Impact of enantiomer-specific changes in pharmacokinetics between infants",
    "and adults on the target concentration of racemic ketorolac: A pooled",
    "analysis. Br J Clin Pharmacol 87(3):1443-1454.",
    "doi:10.1111/bcp.14547.",
    sep = " "
  )
  vignette <- "Cloesmeijer_2021_ketorolac"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")
  dosing <- c("central_s_enant", "central_r_enant")

  compartmentData <- list(
    central_s_enant = list(analyte = "S-ketorolac", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1_s_enant = list(analyte = "S-ketorolac", units = "mg", specimen = "tissue", verified = TRUE),
    peripheral2_s_enant = list(analyte = "S-ketorolac", units = "mg", specimen = "tissue", verified = TRUE),
    central_r_enant = list(analyte = "R-ketorolac", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1_r_enant = list(analyte = "R-ketorolac", units = "mg", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Allometric scaling of every PK parameter of both enantiomers with reference weight 70 kg and fixed exponents 0.75 on CL and Q, 1 on volumes (Cloesmeijer 2021 Methods, equation 1).",
      source_name = "BW"
    ),
    STUDY_LYNN = list(
      description = "1 = observation from one of the two Lynn et al. infant studies (Lynn 2007, Lynn 2011); 0 = observation from the Hamunen 1999, Ing Lorenzini 2011 or Valitalo 2017 studies.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (Hamunen 1999 / Ing Lorenzini 2011 / Valitalo 2017 adult and child studies)",
      notes = "Acts on the residual error only: the proportional residual SD of both enantiomers is estimated separately for the Lynn infant studies (Table 2, row 'sigma2 proportional error 11,12') and for the remaining studies (row 'sigma2 proportional error 13-15'). Set to 0 to simulate observations with the adult/child residual error.",
      source_name = "study"
    )
  )

  population <- list(
    n_subjects = 80L,
    n_studies = 5L,
    age_range = "infants median 0.83 y (IQR 0.56-1.03); children 8 and 14 y; adults median 30 y (IQR 26-36)",
    weight_range = "pooled median 56 kg [5.36-99]; infant studies 5.98 [5.58-6.66] and 9.4 [8.5-10.6] kg; adult studies 62-75 kg medians",
    sex_female_pct = NULL,
    race_ethnicity = NULL,
    disease_state = paste(
      "Pooled analysis of five single-dose IV racemic ketorolac studies:",
      "two in postoperative infants (Lynn et al. 2007 and 2011; n = 8 and 25),",
      "adults and two children (Hamunen et al. 1999; n = 20), healthy adults",
      "(Ing Lorenzini et al. 2011; n = 11) and adult women including women",
      "4-5 months postpartum (Valitalo et al. 2017; n = 16)."
    ),
    dose_range = paste(
      "Single IV dose of racemic ketorolac tromethamine: 0.5 or 1.0 mg/kg over",
      "10 min (infants), 0.5 mg/kg over 30 s (Hamunen), 20 mg (Ing Lorenzini)",
      "or 30 mg (Valitalo) over 30 s. Doses were modelled as ketorolac base",
      "(376.409 g/mol tromethamine salt = 255.273 g/mol base), half to each",
      "enantiomer; no interconversion."
    ),
    regions = "United States (Seattle), Finland, Switzerland, Belgium",
    notes = paste(
      "Cloesmeijer 2021 Table 1. 1020 S- and R-ketorolac plasma concentrations;",
      "data below the limit of detection were removed. Sex and race were not",
      "reported for the pooled dataset."
    )
  )

  ini({
    # S-ketorolac (3-compartment); Cloesmeijer 2021 Table 2, typical values for 70 kg.
    lcl_s_enant <- log(3.97); label("S-ketorolac clearance for 70 kg (L/h)") # Table 2, S CL = 3.97 L/h/70 kg (RSE 6%)
    lvc_s_enant <- log(4.03); label("S-ketorolac central volume for 70 kg (L)") # Table 2, S V1 = 4.03 L/70 kg (RSE 11%)
    lq_s_enant <- log(1.86); label("S-ketorolac intercompartmental clearance V1-V2 for 70 kg (L/h)") # Table 2, S Q2 = 1.86 L/h/70 kg (RSE 7%)
    lvp_s_enant <- log(43.3); label("S-ketorolac first peripheral volume (V2) for 70 kg (L)") # Table 2, S V2 = 43.3 L/70 kg (RSE 12%)
    lq2_s_enant <- log(19.7); label("S-ketorolac intercompartmental clearance V1-V3 for 70 kg (L/h)") # Table 2, S Q3 = 19.7 L/h/70 kg (RSE 11%)
    lvp2_s_enant <- log(5.90); label("S-ketorolac second peripheral volume (V3) for 70 kg (L)") # Table 2, S V3 = 5.90 L/70 kg (RSE 13%)

    # R-ketorolac (2-compartment); Cloesmeijer 2021 Table 2, typical values for 70 kg.
    lcl_r_enant <- log(1.45); label("R-ketorolac clearance for 70 kg (L/h)") # Table 2, R CL = 1.45 L/h/70 kg (RSE 6%)
    lvc_r_enant <- log(4.43); label("R-ketorolac central volume for 70 kg (L)") # Table 2, R V1 = 4.43 L/70 kg (RSE 11%)
    lq_r_enant <- log(1.90); label("R-ketorolac intercompartmental clearance for 70 kg (L/h)") # Table 2, R Q2 = 1.90 L/h/70 kg (RSE 7%)
    lvp_r_enant <- log(5.18); label("R-ketorolac peripheral volume for 70 kg (L)") # Table 2, R V2 = 5.18 L/70 kg (RSE 12%)

    # Fixed allometric exponents (Methods, equation 1), shared by both enantiomers.
    cov_wt_cl_q <- fixed(0.75); label("Allometric body-weight exponent on CL and Q of both enantiomers (unitless)") # Methods eq. 1, fixed to 0.75 for CL and Q
    cov_wt_vc_vp <- fixed(1); label("Allometric body-weight exponent on central and peripheral volumes of both enantiomers (unitless)") # Methods eq. 1, fixed to 1 for volumes

    # Full 6 x 6 IIV block (omega^2 on the diagonal from Table 2; off-diagonal
    # covariances from Supplemental Table 1 'Covariance coefficients').
    # Order: R-CL, R-V1, R-V2, S-CL, S-Q2, S-V3.
    etalcl_r_enant + etalvc_r_enant + etalvp_r_enant + etalcl_s_enant + etalq_s_enant + etalvp2_s_enant ~ c(
      0.112,
      0.0835, 0.158,
      0.0881, 0.132, 0.158,
      0.114, 0.126, 0.115, 0.221,
      0.0829, 0.0832, 0.109, 0.0519, 0.178,
      0.0709, 0.167, 0.114, 0.130, 0.0527, 0.195
    ) # Table 2 omega2 (R CL 0.112, R V1 0.158, R V2 0.158, S CL 0.221, S Q2 0.178, S V3 0.195); Supplemental Table 1 covariances

    # Proportional residual error (SD = sqrt(sigma^2), Table 2).
    propSd_s_enant <- 0.1300; label("S-ketorolac proportional residual SD, Hamunen/Ing Lorenzini/Valitalo studies (fraction)") # sqrt(0.0169); Table 2 'sigma2 proportional error 13-15', S = 0.0169 (RSE 11%)
    propSd_r_enant <- 0.1327; label("R-ketorolac proportional residual SD, Hamunen/Ing Lorenzini/Valitalo studies (fraction)") # sqrt(0.0176); Table 2 'sigma2 proportional error 13-15', R = 0.0176 (RSE 14%)
    propSd_s_enant_lynn <- 0.2739; label("S-ketorolac proportional residual SD, Lynn infant studies (fraction)") # sqrt(0.075); Table 2 'sigma2 proportional error 11,12', S = 0.075 (RSE 16%)
    propSd_r_enant_lynn <- 0.2419; label("R-ketorolac proportional residual SD, Lynn infant studies (fraction)") # sqrt(0.0585); Table 2 'sigma2 proportional error 11,12', R = 0.0585 (RSE 16%)
  })

  model({
    # Allometric scaling to a 70-kg reference (Methods, equation 1).
    wt_ref <- 70
    mult_wt_cl_q <- (WT / wt_ref)^cov_wt_cl_q
    cov_wt_v <- (WT / wt_ref)^cov_wt_vc_vp

    # S-ketorolac individual parameters: IIV on CL, Q2 and V3 (Table 2).
    cl_s_enant <- exp(lcl_s_enant + etalcl_s_enant) * mult_wt_cl_q
    vc_s_enant <- exp(lvc_s_enant) * cov_wt_v
    q_s_enant <- exp(lq_s_enant + etalq_s_enant) * mult_wt_cl_q
    vp_s_enant <- exp(lvp_s_enant) * cov_wt_v
    q2_s_enant <- exp(lq2_s_enant) * mult_wt_cl_q
    vp2_s_enant <- exp(lvp2_s_enant + etalvp2_s_enant) * cov_wt_v

    # R-ketorolac individual parameters: IIV on CL, V1 and V2 (Table 2).
    cl_r_enant <- exp(lcl_r_enant + etalcl_r_enant) * mult_wt_cl_q
    vc_r_enant <- exp(lvc_r_enant + etalvc_r_enant) * cov_wt_v
    q_r_enant <- exp(lq_r_enant) * mult_wt_cl_q
    vp_r_enant <- exp(lvp_r_enant + etalvp_r_enant) * cov_wt_v

    # S-ketorolac micro-constants and three-compartment ODEs (Figure S1, top).
    kel_s_enant <- cl_s_enant / vc_s_enant
    k12_s_enant <- q_s_enant / vc_s_enant
    k21_s_enant <- q_s_enant / vp_s_enant
    k13_s_enant <- q2_s_enant / vc_s_enant
    k31_s_enant <- q2_s_enant / vp2_s_enant

    d/dt(central_s_enant) <- -kel_s_enant * central_s_enant -
      k12_s_enant * central_s_enant + k21_s_enant * peripheral1_s_enant -
      k13_s_enant * central_s_enant + k31_s_enant * peripheral2_s_enant
    d/dt(peripheral1_s_enant) <- k12_s_enant * central_s_enant - k21_s_enant * peripheral1_s_enant
    d/dt(peripheral2_s_enant) <- k13_s_enant * central_s_enant - k31_s_enant * peripheral2_s_enant

    # R-ketorolac micro-constants and two-compartment ODEs (Figure S1, bottom).
    kel_r_enant <- cl_r_enant / vc_r_enant
    k12_r_enant <- q_r_enant / vc_r_enant
    k21_r_enant <- q_r_enant / vp_r_enant

    d/dt(central_r_enant) <- -kel_r_enant * central_r_enant -
      k12_r_enant * central_r_enant + k21_r_enant * peripheral1_r_enant
    d/dt(peripheral1_r_enant) <- k12_r_enant * central_r_enant - k21_r_enant * peripheral1_r_enant

    # Plasma concentrations (mg/L). Each racemic dose is split equally between
    # central_s_enant and central_r_enant (amounts in mg ketorolac base).
    Cc_s_enant <- central_s_enant / vc_s_enant
    Cc_r_enant <- central_r_enant / vc_r_enant

    # Study-group-specific proportional residual SD (Results; Table 2).
    propSd_s_i <- propSd_s_enant * (1 - STUDY_LYNN) + propSd_s_enant_lynn * STUDY_LYNN
    propSd_r_i <- propSd_r_enant * (1 - STUDY_LYNN) + propSd_r_enant_lynn * STUDY_LYNN

    Cc_s_enant ~ prop(propSd_s_i)
    Cc_r_enant ~ prop(propSd_r_i)
  })
}
