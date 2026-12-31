Kunz_2025_NG004 <- function() {
  description <- paste(
    "Preclinical (cynomolgus monkey). Population PK model for the anti-Nogo-A",
    "human monoclonal antibody NG004 following repeated intrathecal (lumbar",
    "cerebrospinal-fluid) bolus injection in Macaca fascicularis (Kunz 2025).",
    "Structure: a 1-compartment CSF model coupled to a 2-compartment systemic",
    "(serum) model. Drug leaves the CSF into a chain of three transit",
    "compartments that impose the observed delay between CSF disappearance and",
    "serum appearance; the terminal transit compartment feeds the central",
    "(serum) compartment, which has linear elimination and a peripheral",
    "distribution compartment. A slow first-order backflow from serum to CSF",
    "(~10,000-fold slower than CSF-to-serum transport) reproduces the observed",
    "accumulation of CSF trough levels. Systemic volumes and clearances scale",
    "allometrically with body weight relative to a 2.5 kg reference (fixed",
    "literature exponents); the CSF volume and its body-weight exponent are",
    "fixed from the literature. Proportional residual error is estimated",
    "separately for CSF and serum."
  )
  reference <- paste(
    "Kunz PB, Maurer MA, Vollmer J, Machacek M, Klisic J, Weinmann O, Schwab ME.",
    "Intrathecal administration of Anti-Nogo-A antibody in macaque monkeys:",
    "Pharmacokinetics, tissue penetration and target interaction.",
    "Neurotherapeutics. 2025;22(1):e00484. doi:10.1016/j.neurot.2024.e00484",
    sep = " "
  )
  vignette <- "Kunz_2025_NG004"
  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "ug/mL"
  )
  dosing <- "csf"

  # Issue #482: what each ODE state holds, in what amount units, in what
  # biological matrix. The three transit compartments are empirical
  # delay states (no physical matrix) carrying NG004 in transit between
  # CSF and serum. Amount units are ug (dose in mg x f(csf) = 1000).
  # verified = FALSE means NOT checked against the source paper.
  paper_specific_parameters <- c("lk_csf_transit")

  compartmentData <- list(
    csf = list(analyte = "NG004", units = "ug", specimen = "CSF", verified = FALSE),
    transit1 = list(analyte = "NG004", units = "ug", specimen = "not applicable", verified = FALSE),
    transit2 = list(analyte = "NG004", units = "ug", specimen = "not applicable", verified = FALSE),
    transit3 = list(analyte = "NG004", units = "ug", specimen = "not applicable", verified = FALSE),
    central = list(analyte = "NG004", units = "ug", specimen = "serum", verified = FALSE),
    peripheral1 = list(analyte = "NG004", units = "ug", specimen = "serum", verified = FALSE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Reference body weight 2.5 kg (Kunz 2025 Eq. 11 and Table 2).",
        "Allometric power scaling (BW/2.5)^beta is applied to the systemic",
        "central volume V1 (beta = 1), peripheral volume V2 (beta = 1),",
        "inter-compartmental clearance Q (beta = 0.67), systemic clearance",
        "Cl (beta = 0.8), and the CSF volume V1csf (beta = 0.475). No",
        "body-weight dependency is applied to the CSF transport rate",
        "constants (kcsf,out, kcsf,in) or the transit rate (kdelay).",
        "Measured animal weights ranged 2.26-2.92 kg (Supplementary",
        "Information Table 1)."
      ),
      source_name = "BW"
    )
  )

  population <- list(
    species = "cynomolgus monkey (Macaca fascicularis)",
    n_subjects = 12L,
    n_studies = 1L,
    age_range = "30 to 33 months",
    weight_range = "2.26 to 2.92 kg",
    sex_female_pct = 50,
    disease_state = "Healthy naive non-human primates (toxicology / PK study)",
    dose_range = "75 or 150 mg NG004 per injection, intrathecal lumbar bolus, every 5 days for 6 injections",
    administration_routes = "Intrathecal lumbar-puncture bolus into the CSF",
    regions = "Preclinical (GLP non-human-primate study; animals of Asian/Vietnamese origin)",
    notes = paste(
      "18 macaques total (N = 18, n = 6/group, sex ratio 1:1): placebo, 75 mg",
      "and 150 mg NG004 per injection. The population PK model was fit to the",
      "12 NG004-treated animals (serum and CSF NG004 concentrations;",
      "Supplementary Information Tables 3 and 4). CSF was sampled by lumbar",
      "puncture before each dose and from the cisterna magna at necropsy;",
      "serum additionally at 1, 6, 24, 48 and 72 h after the first and sixth",
      "dose. Estimated with MonolixSuite 2024R1 (Lixoft). The CSF half-life",
      "was 6.4 h and the systemic terminal half-life 13.7 days."
    )
  )

  ini({
    # ---- Structural parameters: final-model typical values for a 2.5 kg
    #      reference body weight (Kunz 2025 Table 2). CSF transport and
    #      transit rate constants are converted to 1/h inside model();
    #      systemic clearances are converted to mL/h inside model().

    # CSF transport rate constants (Table 2 reports kcsf,out and kcsf,in in 1/d)
    lk_csf_transit  <- log(2.58);     label("Transfer rate out of CSF kcsf,out; CSF -> transit chain (1/day)")      # Kunz 2025 Table 2: kcsf,out = 2.58 1/d (CV 20%, RSE 8.5%)
    lk_central_csf  <- log(0.00028);  label("Backflow rate serum -> CSF kcsf,in (1/day)")                           # Kunz 2025 Table 2: kcsf,in = 0.00028 1/d (CV 42%, RSE 16%)

    # Transit (delay) rate constant (Table 2 reports kdelay in 1/h)
    lktr            <- log(2.98);     label("Transit rate between/from delay compartments kdelay (1/h)")          # Kunz 2025 Table 2: kdelay = 2.98 1/h (CV 33%, RSE 11%)

    # Systemic disposition
    lvc    <- log(110);               label("Systemic central volume of distribution V1 (mL)")                   # Kunz 2025 Table 2: V1 = 110 mL (no IIV, RSE 4.9%)
    lvp    <- fixed(log(68.9));       label("Systemic peripheral volume of distribution V2 (mL)")                # Kunz 2025 Table 2: V2 = 68.9 mL (Fixed, based on ref. 34)
    lq     <- fixed(log(60));         label("Systemic inter-compartmental clearance Q (mL/day)")                    # Kunz 2025 Table 2: Q = 60 mL/d (Fixed, based on ref. 34)
    lcl    <- log(9.24);              label("Systemic clearance Cl (mL/day)")                                       # Kunz 2025 Table 2: Cl = 9.24 mL/d (CV 27%, RSE 8.8%)
    lv_csf  <- fixed(log(9.7));        label("CSF volume V1csf (mL)")                                              # Kunz 2025 Table 2: V1csf = 9.7 mL (no IIV, Fixed, based on ref. 36)

    # ---- Body-weight allometric exponents (Kunz 2025 Table 2 covariate
    #      coefficients; Eq. 11 power model phi * (BW/2.5)^beta). All fixed.
    cov_wt_vc    <- fixed(1);      label("Allometric exponent of (BW/2.5) on V1 (unitless)")       # Kunz 2025 Table 2: betaV1_logtBW = 1 (Fixed, based on refs. 34,35)
    cov_wt_vp    <- fixed(1);      label("Allometric exponent of (BW/2.5) on V2 (unitless)")       # Kunz 2025 Table 2: betaV2_logtBW = 1 (Fixed, based on ref. 34)
    cov_wt_q     <- fixed(0.67);   label("Allometric exponent of (BW/2.5) on Q (unitless)")        # Kunz 2025 Table 2: betaQ_logtBW = 0.67 (Fixed, based on ref. 34)
    cov_wt_cl    <- fixed(0.8);    label("Allometric exponent of (BW/2.5) on Cl (unitless)")       # Kunz 2025 Table 2: betaCl_logtBW = 0.8 (Fixed, based on refs. 34,35)
    cov_wt_v_csf  <- fixed(0.475);  label("Allometric exponent of (BW/2.5) on V1csf (unitless)")    # Kunz 2025 Table 2: betaV1csf_logtBW = 0.475 (Fixed, based on ref. 36)

    # ---- IIV (Kunz 2025 Table 2 'Standard deviations'; Eq. 9 phi_i =
    #      phi_pop * exp(eta), eta ~ N(0, omega). Reported omega is the SD,
    #      so the ini() variance is omega^2.
    etalk_csf_transit ~ 0.038809  # omega_kcsf   = 0.197 -> 0.197^2 (Kunz 2025 Table 2)
    etalk_central_csf ~ 0.159201  # omega_kserum = 0.399 -> 0.399^2 (Kunz 2025 Table 2)
    etalktr           ~ 0.104976  # omega_kdelay = 0.324 -> 0.324^2 (Kunz 2025 Table 2)
    etalcl            ~ 0.072900  # omega_Cl     = 0.27  -> 0.27^2  (Kunz 2025 Table 2)

    # ---- Residual unexplained variability (Kunz 2025 Table 2; Eq. 10
    #      yobs = ypred + (b*ypred)*eps, so b is the proportional SD).
    propSd       <- 0.217; label("Serum NG004 proportional residual SD bSerum (fraction)")  # Kunz 2025 Table 2: bSerum = 0.217 (RSE 5.3%)
    propSd_Ccsf  <- 0.233; label("CSF NG004 proportional residual SD bCSF (fraction)")       # Kunz 2025 Table 2: bCSF = 0.233 (RSE 9.4%)
  })

  model({
    # Reference body weight 2.5 kg (Kunz 2025 Eq. 11).
    wt_ratio <- WT / 2.5

    # Individual structural parameters. Rate constants reported in 1/d are
    # converted to 1/h (/ 24); clearances reported in mL/d are converted to
    # mL/h (/ 24). kdelay is already 1/h. The transit and CSF transport
    # rates carry no body-weight dependency.
    k_csf_transit <- exp(lk_csf_transit + etalk_csf_transit) / 24 # 1/d -> 1/h
    k_central_csf <- exp(lk_central_csf + etalk_central_csf) / 24 # 1/d -> 1/h
    ktr           <- exp(lktr + etalktr)                          # 1/h

    vc   <- exp(lvc)          * wt_ratio^cov_wt_vc    # mL
    vp   <- exp(lvp)          * wt_ratio^cov_wt_vp    # mL
    q    <- exp(lq) / 24      * wt_ratio^cov_wt_q     # mL/d -> mL/h
    cl   <- exp(lcl + etalcl) / 24 * wt_ratio^cov_wt_cl # mL/d -> mL/h
    v_csf <- exp(lv_csf)        * wt_ratio^cov_wt_v_csf  # mL

    # Concentrations (ug/mL): amount [ug] / volume [mL].
    Ccsf <- csf     / v_csf
    Cc   <- central / vc

    # Structural ODE system (Kunz 2025 Eqs. 1-6). Intrathecal bolus dose
    # enters csf (cmt = "csf"). Drug leaves CSF into the transit chain
    # (kcsf,out), which feeds the central/serum compartment after a delay
    # (kdelay). Serum has linear elimination (Cl), a peripheral
    # distribution compartment (Q), and a slow backflow into CSF (kcsf,in).
    d/dt(csf)         <- -k_csf_transit * csf + k_central_csf * central
    d/dt(transit1)    <-  k_csf_transit * csf - ktr * transit1
    d/dt(transit2)    <-  ktr * transit1 - ktr * transit2
    d/dt(transit3)    <-  ktr * transit2 - ktr * transit3
    d/dt(central)     <-  ktr * transit3 - k_central_csf * central -
      (q / vc) * central + (q / vp) * peripheral1 - (cl / vc) * central
    d/dt(peripheral1) <-  (q / vc) * central - (q / vp) * peripheral1

    # Intrathecal dose unit conversion: input dose in mg, csf state in ug,
    # so csf [ug] / vcsf [mL] yields concentrations in ug/mL.
    f(csf) <- 1000

    Cc   ~ prop(propSd)
    Ccsf ~ prop(propSd_Ccsf)
  })
}
