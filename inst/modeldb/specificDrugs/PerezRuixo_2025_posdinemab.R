PerezRuixo_2025_posdinemab <- function() {
  description <- "Mechanism-based population PK-PD model with full TMDD for the anti-tau monoclonal antibody posdinemab in serum, CSF, and ISF (Perez-Ruixo 2025): two-compartment serum disposition with linear elimination, distribution into a CSF compartment and a downstream ISF compartment, explicit second-order binding of free posdinemab to free p217+tau in CSF and to tau seeds in ISF, internalization of free target and drug-target complex, and Alzheimer's-disease-vs-healthy effect on baseline p217+tau."
  reference <- paste(
    "Perez-Ruixo C, Li L, Galpern WR, Perez-Ruixo JJ. Mechanistic Population",
    "Pharmacokinetic-Pharmacodynamic Model of the Tau-Targeted Antibody",
    "Posdinemab in Healthy Participants and Participants with Alzheimer's",
    "Disease. Clin Pharmacol Ther. 2026;119(4):979-989. doi:10.1002/cpt.70173.",
    sep = " "
  )
  vignette <- "PerezRuixo_2025_posdinemab"
  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "pmol/L"
  )

  # Issue #482: what molecule each compartment holds, in what units, in what
  # biological matrix. Verified against Perez-Ruixo 2025 Methods / Figure 1.
  paper_specific_parameters <- c("lkdeg", "lqisf", "aff_isf_ratio", "seed_ratio")

  compartmentData <- list(
    central = list(analyte = "posdinemab", units = "pmol", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "posdinemab", units = "pmol", specimen = "serum", verified = TRUE),
    csf = list(analyte = "posdinemab", units = "pmol", specimen = "CSF", verified = TRUE),
    isf = list(analyte = "posdinemab", units = "pmol", specimen = "brain ISF", verified = TRUE),
    target = list(analyte = "p217+tau (free)", units = "pmol", specimen = "CSF", verified = TRUE),
    complex = list(analyte = "posdinemab-p217+tau complex", units = "pmol", specimen = "CSF", verified = TRUE),
    target_isf = list(analyte = "tau seeds (free)", units = "pmol", specimen = "brain ISF", verified = TRUE),
    complex_isf = list(analyte = "posdinemab-tau-seed complex", units = "pmol", specimen = "brain ISF", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-fixed per subject. Allometric scaling exponents fixed at 0.75 for clearances (CL, Q, QCSF, QISF) and 1.00 for volumes (V1, V2, VCSF, VISF), normalised to 70 kg.",
      source_name = "WT"
    ),
    DIS_AD = list(
      description = "Alzheimer's disease patient indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (healthy participant)",
      notes = "Multiplicative log-shift on baseline free p217+tau in CSF (R0): exp(cov_ad_rbase_target) = 5.995 / 0.793 = 7.56-fold higher in AD vs healthy. No PK-parameter effects.",
      source_name = "STATUS"
    )
  )

  population <- list(
    n_subjects = 69L,
    n_studies = 1L,
    study = "Phase 1 first-in-human dose-escalation, NCT03375697 (Galpern 2024)",
    age_range = "55-78 years (median 67)",
    height_range = "150-192 cm (median 169)",
    weight_range = "51-106 kg (median 75)",
    sex_female_pct = 46.4,
    race_ethnicity = "98.6% White (98.5% Caucasian, 1.5% Hispanic of White), 1.4% Asian (Table 1)",
    disease_state = "Healthy adults (n = 56, 81.2%) and adults with Alzheimer's disease (n = 13, 18.8%)",
    dose_range = "Single ascending dose 1, 3, 10, 30, 60 mg/kg IV (healthy); multiple ascending dose 5, 15, 30, or 50 mg/kg IV every 28 days for 13 weeks (5 and 50 mg/kg in healthy; 15 and 30 mg/kg in AD); placebo n = 16",
    regions = "Multinational Phase 1 (Galpern 2024)",
    notes = "53 active-treatment participants contributed 907 serum and 169 CSF posdinemab concentration observations; all 69 contributed 294 CSF p217+tau observations (free + total combined). Analysis used FOCE in NONMEM 7.3.0."
  )

  ini({
    # ----- Posdinemab serum PK (Table 2; allometrically scaled to 70 kg) -----
    lcl    <- log(9.21e-3);  label("Posdinemab clearance from central; 70 kg ref (L/h)")            # Table 2: 9.21 x 10^-3 L/h
    lvc    <- log(3.14);     label("Posdinemab central volume of distribution; 70 kg ref (L)")      # Table 2: 3.14 L
    lq     <- log(24.9e-3);  label("Posdinemab intercompartmental clearance central<->peripheral1; 70 kg ref (L/h)") # Table 2: 24.9 x 10^-3 L/h
    lvp    <- log(2.87);     label("Posdinemab peripheral1 volume of distribution; 70 kg ref (L)")   # Table 2: 2.87 L

    # ----- Posdinemab CSF / ISF distribution (Table 2; allometric) -----------
    lq_csf  <- log(4.02e-6);  label("Posdinemab intercompartmental clearance central<->CSF; 70 kg ref (L/h)") # Table 2: 4.02 x 10^-6 L/h
    lv_csf  <- log(229e-3);   label("Posdinemab CSF volume of distribution; 70 kg ref (L)")        # Table 2: 229 x 10^-3 L = 0.229 L
    lqisf  <- log(1.83e-3);  label("Posdinemab intercompartmental clearance CSF<->ISF; 70 kg ref (L/h)") # Table 2: 1.83 x 10^-3 L/h
    lvisf  <- log(43.4e-3);  label("Posdinemab ISF volume of distribution; 70 kg ref (L)")        # Table 2: 43.4 x 10^-3 L = 0.0434 L

    # ----- Allometric exponents (Results: fixed; Germovsek 2021 priors) ------
    cov_wt_cl_q  <- fixed(0.75);  label("Allometric WT exponent shared across all clearance-like terms CL, Q, QCSF, QISF; Results: estimating exponents did not improve MOFV (unitless)")
    cov_wt_vc_vp <- fixed(1.00);  label("Allometric WT exponent shared across all volume-like terms Vc, Vp, VCSF, VISF; Results (unitless)")

    # ----- Mechanistic p217+tau / tau-seed parameters (Table 2) --------------
    lrbase_target    <- log(0.793);                  label("Baseline free p217+tau in CSF, healthy (pmol/L)") # Table 2: R0 healthy 0.793 pmol/L
    cov_ad_rbase_target <- log(5.995/0.793);           label("Log-shift on R0 for AD, additive on the log scale; exp = 7.56-fold higher (unitless)") # Table 2: R0 AD 5.995 pmol/L => log(5.995/0.793) = 2.023
    lkdeg    <- log(0.040);                  label("First-order elimination of free p217+tau / tau seeds (1/h)") # Table 2: 0.040 1/h
    lkint  <- log(0.299);                  label("First-order elimination of free posdinemab in CSF and posdinemab-target complex (1/h)") # Table 2: 0.299 1/h

    # kon reported in Table 2 as 264 nmol/mL^-1 /h. Converting to (pmol/L)^-1 / h:
    # 1 nmol/mL = 10^6 pmol/L => kon[(pmol/L)^-1/h] = 264 * 10^-6 = 2.64e-4
    # Sanity check: kd = koff/kon = 0.224 / 2.64e-4 = 848.5 pmol/L (matches Discussion: 848.5 pM).
    lkon   <- log(2.64e-4);                label("Posdinemab-p217+tau second-order association rate kon in CSF on the log scale; converted from 264 per nmol/mL per h (1/pM/h)") # Table 2: 264 (nmol/mL)^-1 h^-1
    lkoff  <- log(0.224);                  label("Posdinemab-p217+tau dissociation rate in CSF (1/h)") # Table 2: 0.224 1/h

    # Fixed mechanistic assumptions (Methods, "Mechanism-based popPK-PD model"):
    aff_isf_ratio <- fixed(20); label("Affinity ratio kd_CSF/kd_ISF; Methods: ISF binds tau seeds with 20-fold higher affinity (unitless)")
    seed_ratio    <- fixed(10); label("Baseline ISF tau seed to CSF p217+tau ratio; Methods: ISF tau seed levels 10-fold higher than CSF (unitless)")

    # MW for mg-to-pmol dose conversion. Posdinemab is a humanized IgG1 ~148 kDa
    # (Discussion: "13,805 pmol of posdinemab (148 kDa)").
    mw_da <- 148000; label("Posdinemab molecular weight; used for dose mg-to-pmol conversion only (Da)")

    # ----- IIV (Table 2; CV% -> omega^2 = log(1 + CV^2)) ---------------------
    etalcl   ~ log(1 + 0.234^2)  # CL CV 23.4%
    etalvc   ~ 0.03012  # V1 CV 17.5%
    etalq    ~ log(1 + 0.449^2)  # Q  CV 44.9%
    etalvp   ~ 0.04764  # V2 CV 22.1%
    etalq_csf ~ 0.08300  # QCSF CV 29.4%
    etalv_csf ~ log(1 + 0.255^2)  # VCSF CV 25.5%
    etalvisf ~ log(1 + 0.91^2)  # VISF CV 91.0%
    etalrbase_target   ~ log(1 + 0.677^2)  # R0   CV 67.7%
    etalkdeg   ~ 0.26156  # kc   CV 54.7%
    etalkint ~ log(1 + 0.382^2)  # kint CV 38.2%

    # ----- Residual unexplained variability (Table 2) ------------------------
    # Paper Methods: "an additive error model after natural logarithmic
    # transformation was used", which is lnorm(). Table 2
    # sigma values match the IIV CV% column convention (bare percentages).
    expSd         <- 0.0873; label("Residual SD on the log scale, serum posdinemab; sigma_1 = 8.73 (unitless)")        # Table 2: sigma_1 8.73
    expSd_Ccsf      <- 0.164;  label("Residual SD on the log scale, CSF posdinemab; sigma_2 = 16.4 (unitless)")          # Table 2: sigma_2 16.4
    expSd_Tau_total  <- 0.112;  label("Residual SD on the log scale, CSF total p217+tau; sigma_3 = 11.2 (unitless)")      # Table 2: sigma_3 11.2
    expSd_Tau_unbound   <- 0.133;  label("Residual SD on the log scale, CSF free p217+tau; sigma_4 = 13.3 (unitless)")       # Table 2: sigma_4 13.3
  })

  model({
    # Allometric scaling to 70 kg (Results: fixed exponents).
    wt_cl <- (WT / 70)^cov_wt_cl_q
    wt_v  <- (WT / 70)^cov_wt_vc_vp

    # Individual structural parameters.
    cl    <- exp(lcl   + etalcl)   * wt_cl
    vc    <- exp(lvc   + etalvc)   * wt_v
    q     <- exp(lq    + etalq)    * wt_cl
    vp    <- exp(lvp   + etalvp)   * wt_v
    q_csf  <- exp(lq_csf + etalq_csf) * wt_cl
    v_csf  <- exp(lv_csf + etalv_csf) * wt_v
    qisf  <- exp(lqisf)            * wt_cl
    visf  <- exp(lvisf + etalvisf) * wt_v

    # Mechanistic parameters.
    kdeg    <- exp(lkdeg   + etalkdeg)
    kint  <- exp(lkint + etalkint)
    kon   <- exp(lkon)
    koff  <- exp(lkoff)
    R0    <- exp(lrbase_target + cov_ad_rbase_target * DIS_AD + etalrbase_target)

    # ISF binding rate constants implementing the 20-fold higher ISF affinity
    # (kd_ISF = kd_CSF / aff_isf_ratio). Decomposition: hold kon constant
    # (mAb-target on-rates are typically near the diffusion limit) and reduce
    # koff by aff_isf_ratio. See vignette "Assumptions and deviations".
    kon_isf  <- kon
    koff_isf <- koff / aff_isf_ratio

    # Endogenous p217+tau / tau-seed production rates (pmol/L/h). The paper's
    # printed equation uses one symbol "ksyn" for both compartments but the
    # initial condition RISF(0) = 10 * R(0) requires that ksyn for ISF be 10x
    # larger than for CSF so that the system is in baseline steady state.
    # See vignette "Errata".
    ksyn_csf <- kdeg * R0
    R0_isf   <- seed_ratio * R0
    ksyn_isf <- kdeg * R0_isf

    # Concentrations (pmol/L). Drug compartments are tracked in pmol so that
    # central / vc yields pmol/L directly. csf and isf are the canonical
    # nlmixr2lib physiologic compartment names (paper notation ACSF / AISF).
    Cc   <- central    / vc
    Cp   <- peripheral1 / vp
    Ccsf <- csf        / v_csf
    Cisf <- isf        / visf

    # ODE system. Drug compartments (central, peripheral1, csf, isf) are in
    # pmol; target species (target, complex in CSF; target_isf, complex_isf
    # in ISF) are concentrations in pmol/L. Equations 4 and 7 of the
    # supplement are implemented in their mass-balanced form (see vignette
    # "Errata"); equations 1-3, 5, 6, 8 are printed correctly. Compartment
    # names follow the canonical nlmixr2lib convention: lowercase physiologic
    # compartments (csf, isf) with target_<loc> / complex_<loc> for target
    # species in the physiologic compartment.
    d/dt(central)    <- -cl * Cc - q * Cc + q * Cp - q_csf * Cc + q_csf * Ccsf
    d/dt(peripheral1) <-  q * Cc - q * Cp
    d/dt(csf)        <-  q_csf * Cc - q_csf * Ccsf - qisf * Ccsf + qisf * Cisf -
                          kon * target * csf + koff * complex * v_csf
    d/dt(isf)        <-  qisf * Ccsf - qisf * Cisf -
                          kon_isf * target_isf * isf + koff_isf * complex_isf * visf

    # Free p217+tau in CSF (pmol/L).
    d/dt(target)     <-  ksyn_csf - kdeg * target - kon * target * Ccsf + koff * complex

    # Posdinemab-p217+tau complex in CSF (pmol/L).
    d/dt(complex)    <-  kon * target * Ccsf - (koff + kint) * complex

    # Free tau seeds in ISF (pmol/L).
    d/dt(target_isf) <-  ksyn_isf - kdeg * target_isf - kon_isf * target_isf * Cisf + koff_isf * complex_isf

    # Posdinemab-tau seed complex in ISF (pmol/L).
    d/dt(complex_isf) <- kon_isf * target_isf * Cisf - (koff_isf + kint) * complex_isf

    # Initial conditions for the target species. Drug compartments default to 0;
    # IV bolus places the dose into central via f(central) below.
    target(0)     <- R0
    target_isf(0) <- R0_isf

    # Bioavailability used as a unit-conversion factor: input dose in mg,
    # central state in pmol. 1 mg of posdinemab = 1e9 / mw_da pmol.
    f(central) <- 1e9 / mw_da

    # Outputs (pmol/L).
    Tau_total <- target + complex
    Tau_unbound  <- target

    Cc       ~ lnorm(expSd)
    Ccsf     ~ lnorm(expSd_Ccsf)
    Tau_total ~ lnorm(expSd_Tau_total)
    Tau_unbound  ~ lnorm(expSd_Tau_unbound)
  })
}
