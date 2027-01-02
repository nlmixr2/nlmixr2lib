Sime_2020_tazobactam <- function() {
  description <- paste(
    "Plasma and cerebrospinal-fluid population PK model for UNBOUND tazobactam",
    "in ten critically ill adults with an indwelling external ventricular drain,",
    "after a single 1-h intravenous infusion of 3.0 g ceftolozane-tazobactam",
    "(2:1). Fitted non-parametrically with NPAG in Pmetrics 1.5.2. Plasma is a",
    "two-compartment model (central clearance linear in measured urinary",
    "creatinine clearance normalised to 129 mL/min/1.73 m^2, central volume",
    "linear in body weight normalised to 74 kg; distribution parameterised as",
    "the rate constants Kcp and Kpc). The CSF arm is a PARALLEL input that does",
    "not draw drug from plasma: a fraction Fcsf of each dose enters the CSF",
    "after a lag Tlag_csf by first-order penetration Kp_csf and is eliminated",
    "from CSF with Ke_csf; the apparent CSF volume is linear in body weight.",
    "Each dose must therefore be given TWICE: once as the infusion into",
    "'central' and once as a bolus into 'depot', the CSF-arm input that carries",
    "Fcsf and Tlag_csf. Every parameter carries IIV taken from the mean and SD",
    "of the NPAG support-point distribution. See",
    "modellib('Sime_2020_ceftolozane') for the partner component.",
    sep = " "
  )
  reference <- paste(
    "Sime FB, Lassig-Smith M, Starr T, Stuart J, Pandey S, Parker SL, Wallis SC,",
    "Lipman J, Roberts JA. Cerebrospinal fluid penetration of",
    "ceftolozane-tazobactam in critically ill patients with an indwelling",
    "external ventricular drain. Antimicrob Agents Chemother.",
    "2020;65(1):e01698-20. doi:10.1128/AAC.01698-20. PMCID: PMC7927828.",
    "Structural and variability estimates are Table 2, 'Tazobactam' block;",
    "covariate and residual-error equations are the Results narrative; the",
    "model structure is supplemental Figure S3.",
    sep = " "
  )
  vignette <- "Sime_2020_ceftolozane_tazobactam"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  # The assay measured UNBOUND concentrations directly (Methods,
  # 'Ceftolozane-tazobactam assay': free fractions isolated by ultrafiltration
  # at 37 C before UHPLC-MS/MS), and the full administered milligram amount
  # was dosed, so vc and vcsf are apparent volumes relating drug amount to
  # UNBOUND concentration. No fu parameter exists or is needed.
  #
  # 'depot' is not an absorption site in the oral sense: it holds the
  # fraction Fcsf of an intravenous dose on its way into CSF (supplemental
  # Figure S3 draws the CSF input as a dotted arrow from 'Dose' carrying
  # Fcsf, Tlag_csf and Kp_csf). It is a model-construct input, not a
  # physiological space, and it holds drug that is ALSO counted in central.
  compartmentData <- list(
    central = list(analyte = "tazobactam", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "tazobactam", units = "mg", specimen = "plasma", verified = TRUE),
    depot = list(analyte = "tazobactam", units = "mg", specimen = "not applicable", verified = TRUE),
    csf = list(analyte = "tazobactam", units = "mg", specimen = "CSF", verified = TRUE)
  )

  covariateData <- list(
    CRCL = list(
      description = paste(
        "MEASURED urinary creatinine clearance from a timed urine collection,",
        "body-surface-area normalised to 1.73 m^2. Not a Cockcroft-Gault or",
        "CKD-EPI estimate"
      ),
      units = "mL/min/1.73 m^2",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Results: 'CLplasma = CL x (CLCRurinary/129), where CL is the typical",
        "value of clearance and CLCRurinary is measured urinary creatinine",
        "clearance'. Linear proportionality, no exponent. The divisor 129 is",
        "printed and is the arithmetic mean of the ten Table 1 values (1291/10 =",
        "129.1; the Results call it 'the study population average'). Table 1",
        "range 37-199, median 108.5 mL/min/1.73 m^2. Patients on renal",
        "replacement therapy or with estimated creatinine clearance below 10",
        "mL/min were excluded."
      ),
      source_name = "CLCRurinary"
    ),
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Results: 'Vc = Vc x (wt/74) and VCSFcompartment = VCSF x (wt/74)'.",
        "Linear proportionality on both the central and the CSF volume. The",
        "divisor 74 is printed and is the rounded arithmetic mean of the ten",
        "Table 1 weights (738/10 = 73.8 kg). Table 1 range 50-95 kg."
      ),
      source_name = "wt"
    )
  )

  # Methods, 'Population pharmacokinetic model building': 'Available
  # covariates selected for screening included age, sex, weight, height,
  # albumin concentration, serum creatinine, urinary creatinine clearance,
  # volume of CSF collected from the ventricular drain, APACHE II score, SOFA
  # score, and the presence of CNS infection.' Only urinary creatinine
  # clearance and weight were retained.
  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Screened and not retained. Table 1 median 60.5 years (IQR 53.5-64.75)."
    ),
    SEXF = list(
      description = "Biological sex, 1 = female",
      units = "(binary)",
      type = "binary",
      notes = "Screened and not retained. Table 1: 7 of 10 female."
    ),
    HT = list(
      description = "Height",
      units = "cm",
      type = "continuous",
      notes = "Screened and not retained. Not tabulated in Table 1."
    ),
    ALB = list(
      description = "Serum albumin",
      units = "g/L",
      type = "continuous",
      notes = paste(
        "Screened and not retained. Table 1 median 24 g/L (IQR 21.25-25.75).",
        "The analysis was on directly measured unbound concentrations."
      )
    ),
    CREAT = list(
      description = "Serum creatinine",
      units = "umol/L",
      type = "continuous",
      notes = "Screened and not retained. Table 1 median 48.5 umol/L (IQR 42.25-57.75)."
    ),
    CSF_DRAIN_VOL = list(
      description = "Volume of CSF collected from the external ventricular drain during the 8-h sampling period",
      units = "mL",
      type = "continuous",
      notes = "Screened and not retained. Values not reported."
    ),
    APACHE_II = list(
      description = "Acute Physiology and Chronic Health Evaluation II score",
      units = "(score)",
      type = "continuous",
      notes = "Screened and not retained. Table 1 median 17.5 (IQR 14-22.5)."
    ),
    SOFA = list(
      description = "Sequential Organ Failure Assessment score",
      units = "(score)",
      type = "continuous",
      notes = "Screened and not retained. Table 1 median 3 (IQR 3-4.5)."
    ),
    CNS_INFECTION = list(
      description = "Confirmed or suspected central-nervous-system infection (ventriculitis), 1 = yes",
      units = "(binary)",
      type = "binary",
      notes = paste(
        "Screened and not retained. Five of ten patients (Table 1). The",
        "Discussion reports 'no significant difference in parameter estimates",
        "between patients with and without CNS infections', although the",
        "posterior CSF exposures (Figure 4B) were higher in the CNS group."
      )
    )
  )

  population <- list(
    species = "human",
    n_subjects = 10L,
    n_studies = 1L,
    age_range = "25-84 years (median 60.5, IQR 53.5-64.75)",
    weight_range = "50-95 kg (median 75, IQR 65-87)",
    sex_female_pct = 70,
    race_ethnicity = "Not reported",
    disease_state = paste(
      "Critically ill adults in a quaternary referral ICU with an indwelling",
      "external ventricular drain. Site of infection: CNS confirmed in 2 and",
      "suspected in 3 (all ventriculitis), lung 3, urinary tract 1, unknown 1.",
      sep = " "
    ),
    renal_function = paste(
      "Measured urinary creatinine clearance 37-199 mL/min/1.73 m^2 (median",
      "108.5); serum creatinine 34-140 umol/L. Renal replacement therapy and",
      "estimated creatinine clearance below 10 mL/min were exclusions.",
      sep = " "
    ),
    dose_range = paste(
      "Single dose of 3.0 g ceftolozane-tazobactam (2000 mg ceftolozane + 1000",
      "mg tazobactam) as a 1-h intravenous infusion.",
      sep = " "
    ),
    regions = "Australia (Royal Brisbane and Women's Hospital, single centre)",
    severity = "APACHE II median 17.5 (IQR 14-22.5); SOFA median 3 (IQR 3-4.5)",
    notes = paste(
      "Baseline demographics from Table 1. Plasma (arterial) sampled pre-dose",
      "and at 0.25, 0.75, 1.25, 2, 3, 4, 5, 6, 7, 8 and 24 h; CSF from the",
      "drain pre-dose and at 2, 4, 6, 8 and 24 h. ESTIMATION was",
      "NONPARAMETRIC (Pmetrics NPAG); Table 2 gives the mean, SD and median of",
      "each marginal of the support-point distribution. The joint distribution",
      "and parameter correlations are not recoverable from the publication.",
      sep = " "
    )
  )

  paper_specific_parameters <- c("lk_depot_csf")

  ini({
    # STRUCTURAL PARAMETERS -- Table 2, 'Tazobactam' block, 'Mean' column.
    # Each mean is carried as the median of a log-normal marginal, following
    # Sime_2019_ceftolozane.R (same group, same Pmetrics workflow); the
    # paper's derived numbers ('mean systemic CL was ... 16.6', 'average lag time
    # ... 4.8', 'about ... 18% ... penetrated into the CSF') quote these means.
    lcl <- log(16.563)
    label("Plasma clearance at CRCL = 129 mL/min/1.73 m^2 (L/h)") # Table 2 CL mean 16.563 (SD 6.539, median 14.771)
    lvc <- log(23.001)
    label("Central volume of distribution at WT = 74 kg (L)") # Table 2 Vc mean 23.001 (SD 6.647, median 22.162)
    lk12 <- log(0.521)
    label("Transfer rate constant central -> peripheral1, Kcp (1/h)") # Table 2 Kcp mean 0.521 (SD 0.323, median 0.506)
    lk21 <- log(0.308)
    label("Transfer rate constant peripheral1 -> central, Kpc (1/h)") # Table 2 Kpc mean 0.308 (SD 0.38, median 0.076)

    # CSF arm (supplemental Figure S3).
    lfdepot <- log(0.18)
    label("Fraction of each dose entering the CSF arm, Fcsf (unitless)") # Table 2 Fcsf mean 0.18 (SD 0.068, median 0.19)
    ltlag <- log(4.801)
    label("Lag time for penetration into CSF, Tlag_csf (h)") # Table 2 Tlag_csf mean 4.801 (SD 1.973, median 5.652)
    lk_depot_csf <- log(0.846)
    label("First-order penetration rate constant into CSF, Kp_csf (1/h)") # Table 2 Kp_csf mean 0.846 (SD 0.761, median 0.467)
    lkel_csf <- log(0.694)
    label("Elimination rate constant from CSF, Ke_csf (1/h)") # Table 2 Ke_csf mean 0.694 (SD 0.283, median 0.662)
    lv_csf <- log(127.308)
    label("Apparent CSF volume of distribution at WT = 74 kg (L)") # Table 2 VCSF mean 127.308 (SD 38.851, median 114.213)

    # IIV -- CV = SD/mean of each Table 2 marginal, omega^2 = log(CV^2 + 1),
    # independent marginals (the NPAG joint density is not published).
    etalcl ~ 0.144848 # Table 2 CL: CV 6.539/16.563 = 39.5%
    etalvc ~ 0.080209 # Table 2 Vc: CV 6.647/23.001 = 28.9%
    etalk12 ~ 0.325232 # Table 2 Kcp: CV 0.323/0.521 = 62.0%
    etalk21 ~ 0.925123 # Table 2 Kpc: CV 0.38/0.308 = 123.4%
    etalfdepot ~ 0.133408 # Table 2 Fcsf: CV 0.068/0.18 = 37.8%
    etaltlag ~ 0.15605 # Table 2 Tlag_csf: CV 1.973/4.801 = 41.1%
    etalk_depot_csf ~ 0.592857 # Table 2 Kp_csf: CV 0.761/0.846 = 90.0%
    etalkel_csf ~ 0.153824 # Table 2 Ke_csf: CV 0.283/0.694 = 40.8%
    etalv_csf ~ 0.089046 # Table 2 VCSF: CV 38.851/127.308 = 30.5%

    # RESIDUAL ERROR -- Results: assay SD = 0.5 x [Obs] + 0.01 (plasma) and
    # 0.5 x [Obs] + 0.1 (CSF); total error = (SD^2 + 0.8)^0.5, with 0.8 printed
    # inside the square root (lambda^2 = 0.8). Encoded as combined2,
    # sd = sqrt(addSd^2 + (propSd * f)^2), with addSd = sqrt(C0^2 + 0.8); the
    # cross term 2 * C0 * 0.5 * f of the squared polynomial is dropped (see
    # the vignette Assumptions and deviations). The assay-polynomial slope is
    # a fixed input in Pmetrics, so propSd is fixed(); the additive part is
    # dominated by the estimated lambda and is left unfixed.
    propSd <- fixed(0.5)
    label("Proportional residual SD, plasma (fraction)") # Results: plasma assay SD slope 0.5
    addSd <- 0.894483
    label("Additive residual SD, plasma (mg/L)") # Results: sqrt(0.01^2 + 0.8); lambda estimated, C0 fixed
    propSd_Ccsf <- fixed(0.5)
    label("Proportional residual SD, CSF (fraction)") # Results: CSF assay SD slope 0.5
    addSd_Ccsf <- 0.9
    label("Additive residual SD, CSF (mg/L)") # Results: sqrt(0.1^2 + 0.8); lambda estimated, C0 fixed
  })

  model({
    # Results: CLplasma = CL x (CLCRurinary/129); Vc = Vc x (wt/74);
    # VCSF = VCSF x (wt/74).
    cl <- exp(lcl + etalcl) * (CRCL / 129)
    vc <- exp(lvc + etalvc) * (WT / 74)
    kcp <- exp(lk12 + etalk12)
    kpc <- exp(lk21 + etalk21)
    fcsf <- exp(lfdepot + etalfdepot)
    tlag <- exp(ltlag + etaltlag)
    k_depot_csf <- exp(lk_depot_csf + etalk_depot_csf)
    kel_csf <- exp(lkel_csf + etalkel_csf)
    v_csf <- exp(lv_csf + etalv_csf) * (WT / 74)

    # Distribution routed through q and vp, as in Sime_2019_ceftolozane.R,
    # so rxode2 keeps the explicit ODEs.
    q <- kcp * vc
    vp <- q / kpc
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Plasma: full dose into central (1-h infusion in the event table).
    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # CSF arm: a second dose record of the same amount into depot; Fcsf and
    # Tlag_csf apply to it, and it reaches CSF by first-order penetration.
    d/dt(depot) <- -k_depot_csf * depot
    d/dt(csf) <- k_depot_csf * depot - kel_csf * csf
    f(depot) <- fcsf
    alag(depot) <- tlag

    Cc <- central / vc
    Ccsf <- csf / v_csf

    Cc ~ add(addSd) + prop(propSd) + combined2()
    Ccsf ~ add(addSd_Ccsf) + prop(propSd_Ccsf) + combined2()
  })
}
