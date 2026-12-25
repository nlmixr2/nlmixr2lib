delAmo_2020_opticin_supernatant_rabbit <- function() {
  description <- paste(
    "Preclinical (rabbit). One-compartment population PK model for recombinant",
    "human opticin in vitreous supernatant (HOS) following intravitreal bolus",
    "injection (40 ug = 1136 pmol) in male New Zealand White rabbits (del Amo",
    "2020). Fitted in Monolix 2019R1 (SAEM) using a naive-pool design (each eye",
    "treated as an independent observation; 35 supernatant samples across 5 h to",
    "28 days from 36 injected eyes). Parameterised in the paper by intravitreal",
    "volume of distribution (V_ivt = 3.31 mL) and half-life (t1/2,ivt = 101 h,",
    "4.2 days), encoded identically here via lv_vitreous and lkel = log(log(2) /",
    "101) with log-normal IIV (diagonal OMEGA; paper text mentions selecting a",
    "parameter correlation during model building, but Table 2 reports no",
    "correlation estimate) and fixed proportional residual error (0.205).",
    "Companion to the collagen-pellet model delAmo_2020_opticin_pellet_rabbit.",
    sep = " "
  )
  reference <- paste(
    "del Amo EM, Griffiths JR, Klaska IP, Hoke J, White A, Aarons L,",
    "Cooper GJS, Bainbridge JWB, Bishop PN, Unwin RD. Intravitreal",
    "Pharmacokinetic Study of the Antiangiogenic Glycoprotein Opticin.",
    "Mol Pharm. 2020;17(7):2390-2397. doi:10.1021/acs.molpharmaceut.0c00151.",
    "PMID: 32437164. PMCID: PMC7341526.",
    sep = " "
  )
  vignette <- "delAmo_2020_opticin_rabbit"
  units <- list(time = "h", dosing = "pmol", concentration = "nM")
  dosing <- "vitreous"

  covariateData <- list()

  compartmentData <- list(
    vitreous = list(
      analyte = "opticin",
      units = "pmol",
      specimen = "vitreous",
      verified = TRUE
    )
  )

  population <- list(
    species = "rabbit (New Zealand White, male)",
    n_subjects = 22L,
    n_eyes = 43L,
    n_injected_eyes = 36L,
    n_observations = 35L,
    n_studies = 1L,
    weight_range = "1.4-1.7 kg",
    sex_female_pct = 0,
    disease_state = "healthy",
    dose_range = "40 ug (1136 pmol, 50 uL volume) single intravitreal bolus injection per eye",
    regions = "United Kingdom (UCL Institute of Ophthalmology, London)",
    notes = paste(
      "43 eyes from 22 male New Zealand White rabbits (1.4-1.7 kg; Envigo,",
      "Bicester, UK). 7 eyes were uninjected (baseline endogenous rabbit opticin)",
      "and 36 eyes received 40 ug (1136 pmol, monomeric MW 35.19 kDa) recombinant",
      "human opticin intravitreally, with destructive terminal sampling at 5, 24,",
      "and 72 h and 7, 14, and 28 days (n = 6 eyes per time point; n = 5 for HOS",
      "at day 14 due to technical loss, yielding 35 HOS observations). Naive-pool",
      "NLME analysis treating each eye as independent. Source: Materials and",
      "Methods ('In Vivo Studies') and Results ('Opticin Concentrations in",
      "Vitreous and Pharmacokinetic Analysis').",
      sep = " "
    )
  )

  ini({
    # Structural parameters (Table 2, 'human opticin in the supernatant', and
    # Supporting Information Figure C, Monolix file bolus_1cpt_Vthalf2.txt).
    # Paper parameterises as (V_ivt, t1/2,ivt) with k = ln(2) / t1/2,ivt.
    # Because Table 2 prints diagonal IIV with no correlation term,
    # k_i = ln(2) / (t1/2 * exp(eta_t12)) = (ln(2) / t1/2) * exp(-eta_t12)
    # has the exact same log-normal distribution as exp(lkel + etalkel).
    lv_vitreous <- log(3.31);         label("Intravitreal volume of distribution of free human opticin, V_ivt (mL)") # Table 2, row 'V_ivt of HOS' = 3.31 mL (SE 0.317, RSE 9.6%)
    lkel        <- log(log(2) / 101); label("Intravitreal first-order elimination rate constant, ln(2)/t1/2,ivt (1/h)") # Table 2, row 't1/2,ivt of HOS' = 101 h (4.2 days; SE 8.89 h, RSE 8.8%); Eq. 3 and Supp Fig C: k = ln(2)/T50

    # Inter-individual (inter-eye) variability (Table 2). Monolix reports
    # omega as the SD on the log scale ('Standard Deviation or Omegas of the
    # Estimates'); nlmixr2 ini() takes variances (omega^2).
    # Text ('NLME Model Building') states a correlation between V_ivt and
    # t1/2,ivt was selected during model building, but Table 2 reports no
    # correlation value, so IIV is encoded as diagonal (see vignette).
    etalv_vitreous ~ 0.283^2  # Table 2, row 'omega of V_ivt of HOS' = 0.283 (SD; SE 0.0827, RSE 29.2%); variance = 0.283^2 = 0.080089
    etalkel        ~ 0.386^2  # Table 2, row 'omega of t1/2,ivt of HOS' = 0.386 (SD; SE 0.0688, RSE 17.8%); variance = 0.386^2 = 0.148996

    # Residual variability (Table 2): fixed proportional error because each
    # eye contributed one destructive sample (no intrasubject variability).
    propSd <- fixed(0.205); label("Proportional residual error SD (fraction)") # Table 2, row 'proportional error model with a fixed value' = 0.205
  })

  model({
    v_vitreous <- exp(lv_vitreous + etalv_vitreous)
    kel        <- exp(lkel + etalkel)

    # One-compartment intravitreal bolus with first-order elimination
    # (Supporting Information Figure C: Cc = pkmodel(V, k)).
    d/dt(vitreous) <- -kel * vitreous

    # Vitreous supernatant concentration: pmol / mL = nmol / L = nM
    Cc <- vitreous / v_vitreous
    Cc ~ prop(propSd)
  })
}
