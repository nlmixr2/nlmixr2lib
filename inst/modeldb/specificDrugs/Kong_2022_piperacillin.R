Kong_2022_piperacillin <- function() {
  description <- paste(
    "Two-compartment population PK model for intravenous piperacillin",
    "(given as piperacillin-tazobactam) pooled from 13 published studies",
    "spanning infants to the very elderly (Kong 2022 PAGE poster). Linear",
    "elimination. Volumes scale linearly and the elimination and",
    "inter-compartmental clearances with exponent 0.75 on total body weight",
    "(70 kg reference). Elimination clearance carries a sigmoidal",
    "postmenstrual-age maturation function, an exponential",
    "postmenstrual-age decline, and an exponential serum-creatinine effect",
    "centred on a postmenstrual-age-standardised serum creatinine; the",
    "structural values are those of a 35-year-old, 70 kg reference patient.",
    "Dried blood spot concentrations are the plasma prediction times",
    "(1 - theta_DBS)."
  )
  reference <- paste(
    "Kong D, Koomen JV, Su H, Eleveld DJ, Struys MMRF, Colin PJ. A pooled",
    "pharmacokinetic analysis of piperacillin-tazobactam in different",
    "patient populations. PAGE 30 (2022) Abstr 10193",
    "[www.page-meeting.org/?abstract=10193]."
  )
  vignette <- "Kong_2022_piperacillin"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  paper_specific_parameters <- c("ltdec50", "lratio_dried_blood_spot_plasma")

  compartmentData <- list(
    central = list(analyte = "piperacillin", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "piperacillin", units = "mg", specimen = "plasma", verified = TRUE)
  )

  dosing <- "central"

  covariateData <- list(
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Allometric size factor FSIZE = WT/70 (poster Eq. 5), exponent 1 on",
        "V1 and V2 (Eqs. 1, 3) and 0.75 on CL and Q (Eqs. 2, 4). Pooled",
        "range 0.473-200 kg, median 63 kg (poster Table 1)."
      ),
      source_name = "WT"
    ),
    PAGE = list(
      description = "Postmenstrual age",
      units = "months",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Drives the maturation (poster Eq. 6) and decline (Eq. 7) functions",
        "on CL and the standardised serum creatinine of Eq. 8, all of which",
        "the poster writes in postmenstrual YEARS (ME50 and DE50 in years);",
        "model() converts with PAGE / 12. Pooled range 0.485-94.77",
        "postmenstrual years, median 39.77 (poster Table 1)."
      ),
      source_name = "PMA"
    ),
    CREAT = list(
      description = "Serum creatinine",
      units = "mg/dL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Exponential effect on CL, F_SCR = exp(-E_CR * (SCR - STCR))",
        "(poster Eq. 9), with STCR the postmenstrual-age-standardised serum",
        "creatinine of Eq. 8. Units pinned by the dL/mg units of E_CR",
        "(poster Table 2). Pooled range 0.17-6.1 mg/dL, median 0.653",
        "(poster Table 1)."
      ),
      source_name = "SCR"
    ),
    SAMPLE_DBS = list(
      description = "Per-observation dried-blood-spot sample indicator (1 = dried blood spot; 0 = plasma)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (plasma)",
      notes = paste(
        "Multiplies the plasma prediction by (1 - theta_DBS) = 0.354",
        "(poster Eqs. 10-11). Dried blood spot and plasma observations share",
        "one residual error model. The dried blood spot samples came from",
        "the Cohen-Wolkowiez 2014 infant study (poster reference 6)."
      ),
      source_name = "DBS"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 435,
    n_studies = 13,
    age_range = "Postmenstrual age 0.485-94.77 years (median 39.77)",
    weight_range = "0.473-200 kg (median 63)",
    height_range = "29-198 cm (median 167)",
    creatinine_range = "Serum creatinine 0.17-6.1 mg/dL (median 0.653)",
    sex_female_pct = 40.7,
    disease_state = paste(
      "Pooled individual data from 13 of 58 published piperacillin-",
      "tazobactam PK studies identified by a PubMed search (poster",
      "references 4-16), mostly patients with severe infection, including",
      "critically ill adults and children, infants, and febrile",
      "haematological-malignancy patients (Sime 2014)."
    ),
    dose_range = "Intravenous piperacillin-tazobactam as per the component studies",
    regions = "Multinational; pooled from 13 published studies",
    notes = paste(
      "177 females and 258 males (poster Table 1). Plasma and dried blood",
      "spot piperacillin concentrations. Tazobactam and unbound",
      "piperacillin concentrations were not modelled in this analysis."
    )
  )

  ini({
    # Structural parameters for a 70 kg, 35-year-old reference (abstract:
    # 'for a 35-year-old, 70-kg patient with a serum creatinine level of
    # 0.83 mg dL-1'); see the vignette for the reference normalisation.
    lvc <- log(9.02); label("Central volume V1 at the reference (L)")                     # Poster Table 2 'V1 (L (70 kg)-1)' = 9.02
    lcl <- log(10.8); label("Elimination clearance CL at the reference (L/h)")            # Poster Table 2 'CL (L (h 70 kg)-1)' = 10.8
    lvp <- log(12.7); label("Peripheral volume V2 at the reference (L)")                  # Poster Table 2 'V2 (L (70 kg)-1)' = 12.7
    lq <- log(18.7); label("Inter-compartmental clearance Q at the reference (L/h)")     # Poster Table 2 'Q (L (h 70 kg)-1)' = 18.7

    # Allometric exponents, not estimated (poster Eqs. 1-4).
    cov_wt_cl <- fixed(0.75); label("Allometric exponent of body weight on CL (unitless)")  # Poster Eq. 2 (FSIZE)^0.75
    cov_wt_vc <- fixed(1); label("Allometric exponent of body weight on V1 and V2 (unitless)") # Poster Eqs. 1 and 3 FSIZE
    cov_wt_q <- fixed(0.75); label("Allometric exponent of body weight on Q (unitless)")   # Poster Eq. 4 (FSIZE)^0.75

    # Maturation and decline of CL with postmenstrual age (years).
    lhill_mat <- log(3.10); label("Hill shape factor gamma1 for CL maturation (unitless)")           # Poster Table 2 gamma1 = 3.10; Eq. 6
    ltmat50 <- log(1.18); label("Postmenstrual age at 50% CL maturation ME50 (year)")                # Poster Table 2 ME50 = 1.18 yr; Eq. 6
    ltdec50 <- log(83.1); label("Postmenstrual age at which the CL decline factor is 50% DE50 (year)") # Poster Table 2 DE50 = 83.1 yr; Eq. 7

    # Serum creatinine effect.
    cov_creat_cl <- 0.336; label("Exponential serum-creatinine coefficient on CL (dL/mg)")  # Poster Table 2 E_CR = 0.336 dL/mg; Eq. 9

    # Dried blood spot to plasma ratio, 1 - theta_DBS.
    lratio_dried_blood_spot_plasma <- log(1 - 0.646); label("Ratio of dried-blood-spot to plasma piperacillin concentration (fraction)") # Poster Table 2 theta_DBS = 64.6%; Eq. 11

    # IIV: log-normal variances from the poster's CV%, omega^2 = log(1 + CV^2).
    etalvc ~ 0.12571   # Poster Table 2 IIV V1 = 36.6%
    etalcl ~ 0.18967   # Poster Table 2 IIV CL = 45.7%
    etalvp ~ 0.34876  # Poster Table 2 IIV V2 = 64.6%
    etalq ~ 0.07600    # Poster Table 2 IIV Q = 28.1%

    # Residual error, Y = IPRED * (1 + eps_prop) + eps_add (poster Eqs.
    # 10-11). The poster's sigma values are read as NONMEM SIGMA variances;
    # the SDs are their square roots (see vignette Errata).
    propSd <- 0.30968; label("Proportional residual SD, plasma and DBS (fraction)")  # Poster Table 2 sigma_prop = 0.0959 (variance); sqrt = 0.3097
    addSd <- 0.17720; label("Additive residual SD, plasma and DBS (mg/L)")           # Poster Table 2 sigma_add = 0.0314 (variance); sqrt = 0.1772
  })

  model({
    # Postmenstrual age in years and the 35-year-old reference (35 years of
    # postnatal age plus 40 weeks of gestation).
    pma <- PAGE / 12
    rpma <- 35 + 40 / 52

    fsize <- WT / 70

    # Maturation (Eq. 6) and decline (Eq. 7), each normalised to the
    # reference patient so that the typical values are those of the
    # 35-year-old reference.
    hill_mat <- exp(lhill_mat)
    tmat50 <- exp(ltmat50)
    tdec50 <- exp(ltdec50)
    fmat <- pma^hill_mat / (pma^hill_mat + tmat50^hill_mat)
    fmat_ref <- rpma^hill_mat / (rpma^hill_mat + tmat50^hill_mat)
    fdec <- exp(-log(2) * pma / tdec50)
    fdec_ref <- exp(-log(2) * rpma / tdec50)

    # Standardised serum creatinine (Eq. 8), PMA in years; 1.45, 1.19 and
    # 0.206 are published constants, not fitted here.
    creat_std <- exp(1.45 - 1.19 * (pma / 100)^(-0.5) - 0.206 * (pma / 100)^(-0.5) * log(pma / 100))
    f_scr <- exp(-cov_creat_cl * (CREAT - creat_std))

    vc <- exp(lvc + etalvc) * fsize^cov_wt_vc
    cl <- exp(lcl + etalcl) * fsize^cov_wt_cl * (fmat / fmat_ref) * (fdec / fdec_ref) * f_scr
    vp <- exp(lvp + etalvp) * fsize^cov_wt_vc
    q <- exp(lq + etalq) * fsize^cov_wt_q

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -(kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Dose in mg and volumes in L give mg/L. Cc is the plasma concentration,
    # or the dried blood spot concentration on records with SAMPLE_DBS = 1.
    ratio_dried_blood_spot_plasma <- exp(lratio_dried_blood_spot_plasma)
    Cc <- central / vc * (1 + (ratio_dried_blood_spot_plasma - 1) * SAMPLE_DBS)
    Cc ~ add(addSd) + prop(propSd)
  })
}
