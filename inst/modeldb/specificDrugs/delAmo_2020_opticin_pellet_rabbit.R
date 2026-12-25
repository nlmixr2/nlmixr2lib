delAmo_2020_opticin_pellet_rabbit <- function() {
  description <- paste(
    "Preclinical (rabbit). One-compartment population PK model for recombinant",
    "human opticin in the collagen-containing vitreous pellet (HOP) following",
    "intravitreal bolus injection (40 ug = 1136 pmol) in male New Zealand White",
    "rabbits (del Amo 2020). Fitted in Monolix 2019R1 (SAEM) using a naive-pool",
    "design (35 pellet samples across 5 h to 28 days from 36 injected eyes).",
    "Table 2 reports t1/2,ivt = 169 h (7 days), omega(t1/2,ivt) = 0.638 (SD),",
    "and fixed proportional residual error = 0.255, while omitting apparent",
    "V_ivt (footnote a: not physiological for the minor pellet fraction) and its",
    "omega. Apparent V_ivt = 300 mL (C0 = 3.78 nM for a 1136 pmol dose) was",
    "digitised by the maintainers from the Monolix prediction curve in Figure",
    "2A, and IIV on V_ivt is omitted (unreported). Companion to the supernatant",
    "model delAmo_2020_opticin_supernatant_rabbit.",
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
      "and 72 h and 7, 14, and 28 days (n = 6 eyes per time point; n = 5 for HOP",
      "at day 7 due to technical loss, yielding 35 HOP observations). Naive-pool",
      "NLME analysis treating each eye as independent. Source: Materials and",
      "Methods ('In Vivo Studies') and Results ('Opticin Concentrations in",
      "Vitreous and Pharmacokinetic Analysis').",
      sep = " "
    )
  )

  ini({
    # Structural parameters (Table 2, 'human opticin in the pellet', Figure 2A,
    # and Supporting Information Figure C, Monolix file bolus_1cpt_Vthalf2.txt).
    # Table 2 footnote a omits V_ivt for HOP because the apparent volume (~300
    # mL, reflecting ~1% partitioning into the collagen pellet) has no
    # physiological meaning. V_ivt = 300 mL was digitised from the Monolix
    # prediction line in Figure 2A (C0 = 3.78 nM for 1136 pmol dose; free-slope
    # check recovered t1/2 = 168.8 h vs Table 2 169 h, and the companion HOS
    # line on the same calibrated axis recovered V_ivt = 3.33 mL vs 3.31 mL).
    lv_vitreous <- log(300);          label("Apparent intravitreal distribution volume for pellet fraction; figure-derived (mL)") # Digitised from Figure 2A HOP Monolix prediction curve (C0 = 3.78 nM, dose = 1136 pmol -> V_ivt = 300 mL; Table 2 footnote a omits V_ivt)
    lkel        <- log(log(2) / 169); label("Intravitreal first-order elimination rate constant of pellet fraction, ln(2)/t1/2,ivt (1/h)") # Table 2, row 't1/2,ivt of HOP' = 169 h (7 days; SE 29.6 h, RSE 17.5%); Supp Fig C: k = ln(2)/T50

    # Inter-individual (inter-eye) variability (Table 2). Monolix omega is SD
    # on the log scale; nlmixr2 ini() takes variance (omega^2).
    # Table 2 omits omega(V_ivt) for HOP (not reported); omitted rather than
    # written as fixed(0) so OMEGA remains positive definite for rxSolve.
    etalkel ~ 0.638^2  # Table 2, row 'omega of t1/2,ivt of HOP' = 0.638 (SD; SE 0.141, RSE 22.2%); variance = 0.638^2 = 0.407044

    # Residual variability (Table 2): fixed proportional error because each
    # eye contributed one destructive sample (no intrasubject variability).
    propSd <- fixed(0.255); label("Proportional residual error SD (fraction)") # Table 2, row 'proportional error model with a fixed value' = 0.255
  })

  model({
    v_vitreous <- exp(lv_vitreous)
    kel        <- exp(lkel + etalkel)

    # One-compartment intravitreal bolus with first-order elimination
    # (Supporting Information Figure C: Cc = pkmodel(V, k)).
    d/dt(vitreous) <- -kel * vitreous

    # Vitreous collagen-pellet concentration: pmol / mL = nmol / L = nM
    Cc <- vitreous / v_vitreous
    Cc ~ prop(propSd)
  })
}
