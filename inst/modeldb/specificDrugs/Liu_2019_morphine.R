Liu_2019_morphine <- function() {
  description <- "Three-compartment population PK model of enteral (oral) morphine in late-preterm and term neonates with neonatal abstinence syndrome (Liu 2019), extending the earlier diluted-tincture-of-opium model. First-order absorption; disposition parameters, allometric weight scaling (exponent 3/4 on clearances, 1 on volumes), a sigmoid postmenstrual-age maturation of CL and a postnatal-age birth excess in central volume are fixed from the literature. A sigmoid postnatal-age effect on intrinsic clearance (66% lower at birth, half-recovered at 2.88 days) multiplies systemic CL and the presystemic extraction ratio, so oral bioavailability F = 1 - E * (PNA effect) falls from about 73% at birth to 19% once the effect matures. Log-normal IIV on CL and on the postnatal age at half maturation; proportional residual error."
  reference <- "Liu T, Lewis TR, Moore JN, Kraft WK, Gauda EB, Sartori D, Moody DE, Gobburu JVS, Ivaturi V. Could Postnatal Age-Related Uridine Diphosphate Glucuronic Acid Be a Rate-Limiting Factor in the Metabolism of Morphine During the First Week of Life? CPT Pharmacometrics Syst Pharmacol. 2019;8(7):469-477. doi:10.1002/psp4.12407"
  vignette <- "Liu_2019_morphine"
  units <- list(time = "h", dosing = "ug", concentration = "ug/L")
  dosing <- "depot"

  compartmentData <- list(
    depot = list(analyte = "morphine", units = "ug", specimen = "administration site", verified = TRUE),
    central = list(analyte = "morphine", units = "ug", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "morphine", units = "ug", specimen = "plasma", verified = TRUE),
    peripheral2 = list(analyte = "morphine", units = "ug", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Allometric size scaling standardised to 70 kg: exponent 0.75 on CL, Qcp and Qcd, exponent 1 on Vc, Vp and Vd (Supplementary Material Eq. 7-12; PML stparm lines).",
      source_name = "WT"
    ),
    PAGE = list(
      description = "Postmenstrual age",
      units = "weeks",
      type = "continuous",
      reference_category = NULL,
      notes = "Declared in WEEKS (not the register default of months) because the fixed CL maturation midpoint CLmat50 = 58.3 weeks is on that scale. The PML code carries PMA in days and divides by 7 (stparm Cl, '(PMA/7)**3.6'). Time-varying.",
      source_name = "PMA"
    ),
    PNA = list(
      description = "Postnatal age",
      units = "months",
      type = "continuous",
      reference_category = NULL,
      notes = "Canonical units are months; the paper's postnatal-age effect (PNA50 = 2.88 days) and central-volume birth effect are in DAYS (PML column AGE, divided by 365.25 for the years-scaled Tvol), so model() converts with PNA * 30.4375 days per month. Must be time-varying: the PNA effect on intrinsic clearance changes several-fold over the first week of life.",
      source_name = "AGE"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 81L,
    n_studies = 3L,
    n_observations = 348L,
    age_range = "Gestational age 32-40 weeks; enrolled in the first days of life and followed through 2-4 weeks of treatment",
    age_median = "Baseline PNA mean 2.0 (JHU-DTO), 2.71 (JHU-Morphine) and 1.06 (TJU-Morphine) days; baseline PMA mean 39.1, 38.2 and 39.5 weeks",
    weight_range = "Baseline WT mean +/- SD 2.9 +/- 0.4, 2.79 +/- 0.60 and 2.98 +/- 0.40 kg in the three trials",
    disease_state = "Neonatal abstinence syndrome (in utero opioid exposure, mostly methadone; 3 neonates with ICU-acquired iatrogenic withdrawal) requiring enteral morphine therapy",
    dose_range = "Oral morphine sulfate solution: JHU-Morphine 80 ug every 4 h titrated up to 360 ug every 3 h; TJU-Morphine 0.07 mg/kg every 4 h, maximum 1.25 mg/kg/day; JHU-DTO oral diluted tincture of opium",
    regions = "United States (Johns Hopkins University and Thomas Jefferson University)",
    notes = "Pooled JHU-DTO (N = 34, 88 samples), JHU-Morphine (N = 18, 51 samples) and TJU-Morphine/BBORN (N = 29, 209 samples) trials (Results; Table 1). In utero methadone exposure 88.2%, 83.3% and 93.1%; breastfeeding 0%, 0% and 27.6%. Sex distribution not reported."
  )

  ini({
    # Absorption and presystemic extraction (estimated; Table 2 FOCE-I).
    lka <- log(0.666); label("First-order absorption rate constant (1/h)") # Table 2 'Ka' = 0.666 1/hour
    eh <- 0.808; label("Presystemic extraction ratio at mature PNA effect, PNA >= 7 days (fraction)") # Table 2 'E' = 0.808

    # Disposition for a 70 kg adult, fixed from the literature (Table 2 footnote a; PML freeze).
    lcl <- fixed(log(75.3)); label("Clearance for a 70 kg adult at full maturation, CLstd (L/h)") # Table 2 'CLstd' = 75.3 L/hour (fixed); PML tvCl freeze 75.3
    lvc <- fixed(log(17.8)); label("Central volume for a 70 kg adult, Vc,std (L)") # Table 2 'Vc,std' = 17.8 L (fixed); PML tvV freeze 17.8
    lvp <- fixed(log(87.3)); label("Peripheral volume for a 70 kg adult, Vp,std (L)") # Table 2 'Vp,std' = 87.3 L (fixed); PML tvV2 freeze 87.3
    lq <- fixed(log(136)); label("Central-peripheral intercompartmental clearance for a 70 kg adult, Qcp,std (L/h)") # Table 2 'Qcp,std' = 136 L/hour (fixed); PML tvCl2 freeze 136
    lvp2 <- fixed(log(199)); label("Deep peripheral volume for a 70 kg adult, Vd,std (L)") # Table 2 'Vd,std' = 199 L (fixed); PML tvV3 freeze 199
    lq2 <- fixed(log(19.5)); label("Central-deep peripheral intercompartmental clearance for a 70 kg adult, Qcd,std (L/h)") # Table 2 'Qcd,std' = 19.5 L/hour (fixed); PML tvCl3 freeze 19.5

    # Allometric exponents (fixed; Methods 'Original DTO model', Supplementary Eq. 7-12).
    cov_wt_cl <- fixed(0.75); label("Allometric exponent of WT on CL, Qcp and Qcd (unitless)") # Supplementary Eq. 7, 9, 10 exponent 0.75; PML '(WT/70)**0.75'
    cov_wt_vc <- fixed(1); label("Allometric exponent of WT on Vc, Vp and Vd (unitless)") # Supplementary Eq. 8, 11, 12 exponent 1; PML '(WT/70)'

    # Sigmoid postmenstrual-age maturation of CL (fixed; Supplementary Eq. 7).
    tmat50 <- fixed(58.3); label("Postmenstrual age at 50% CL maturation, CLmat50 (week)") # Table 2 'CLmat50' = 58.3 week (fixed); PML CLmat50 freeze 58.3
    hill_mat <- fixed(3.6); label("Hill coefficient of the PMA maturation of CL, HillCL (unitless)") # Table 2 'HillCL' = 3.6 (fixed); PML '(PMA/7)**3.6'

    # Postnatal-age birth excess in Vc (fixed; Supplementary Eq. 8). The PML code
    # carries more digits than Table 2 (0.614, 0.185 years); the code values are used.
    vc_pna_famp <- fixed(0.613995); label("Fractional excess of Vc over its mature value at birth, betaVol (fraction)") # Table 2 'betaVol' = 0.614 (fixed); PML BetaV freeze 0.613995
    lvc_pna_kdes <- fixed(log(log(2) / (0.185467 * 365.25))); label("Postnatal-age decay rate of the excess Vc; of PNA (1/day)") # Table 2 'Tvol' = 0.185 year half-time (fixed); PML Tvol freeze 0.185467; rate = ln(2) / (Tvol * 365.25 days)

    # Postnatal-age effect on intrinsic clearance (Eq. 5; estimated, Table 2 FOCE-I).
    # PNA effect = 1 + cl_pna_famp * PNA50^gamma / (PNA50^gamma + PNA^gamma), which is the
    # paper's 1 - Delta * (1 - PNA^gamma / (PNA50^gamma + PNA^gamma)) with cl_pna_famp = -Delta.
    cl_pna_famp <- -0.660; label("Signed fractional change of intrinsic CL at birth vs its mature value, -Delta (fraction)") # Table 2 'Delta' = 0.660, stored as -0.660; PML 'fraction'
    lpna50 <- log(2.88); label("Postnatal age at half recovery of the PNA effect, PNA50 (day)") # Table 2 'PNA50' = 2.88 day
    hill <- 2.21; label("Sigmoid shape factor of the PNA effect, gamma (unitless)") # Table 2 'gamma' = 2.21

    # IIV (Phoenix ranef diag). Table 2 BSV% = 100 * sqrt(omega^2): the printed CIs
    # are symmetric on the omega^2 scale (CL: 0.203^2 and 0.376^2 average 0.0913;
    # PNA50: 0.283^2 and 0.657^2 average 0.2559), which the log(1 + CV^2) reading does not give.
    etalcl ~ 0.0912 # Table 2 'CLstd' BSV 30.2% (20.3-37.6%); omega^2 = 0.302^2
    etalpna50 ~ 0.256 # Table 2 'PNA50' BSV 50.6% (28.3-65.7%); omega^2 = 0.506^2

    # Residual error (Supplementary Eq. 14; PML error(CEps) is an SD).
    propSd <- 0.392; label("Proportional residual error (fraction)") # Table 2 'Proportional residual errors' = 0.392
  })

  model({
    # Covariate unit conversion: PNA from canonical months to days.
    pna_d <- PNA * 30.4375

    # Size and maturation (Supplementary Eq. 7-12).
    fsize_cl <- (WT / 70)^cov_wt_cl
    fsize_vc <- (WT / 70)^cov_wt_vc
    fmat_cl <- PAGE^hill_mat / (PAGE^hill_mat + tmat50^hill_mat)
    vc_pna_kdes <- exp(lvc_pna_kdes)
    fage_vc <- 1 + vc_pna_famp * exp(-vc_pna_kdes * pna_d)

    # Postnatal-age effect on intrinsic clearance (Eq. 5); 1 + cl_pna_famp at birth, 1 when mature.
    pna50 <- exp(lpna50 + etalpna50)
    pna_eff <- 1 + cl_pna_famp * pna50^hill / (pna50^hill + pna_d^hill)

    ka <- exp(lka)
    cl <- exp(lcl + etalcl) * fsize_cl * fmat_cl
    vc <- exp(lvc) * fsize_vc * fage_vc
    vp <- exp(lvp) * fsize_vc
    vp2 <- exp(lvp2) * fsize_vc
    q <- exp(lq) * fsize_cl
    q2 <- exp(lq2) * fsize_cl

    # Eq. 1-4: the PNA effect multiplies systemic CL.
    kel <- cl * pna_eff / vc
    k12 <- q / vc
    k21 <- q / vp
    k13 <- q2 / vc
    k31 <- q2 / vp2

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1 - k13 * central + k31 * peripheral2
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(peripheral2) <- k13 * central - k31 * peripheral2

    # Eq. 6: the same PNA effect scales the presystemic extraction.
    fdepot <- 1 - eh * pna_eff
    f(depot) <- fdepot

    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
