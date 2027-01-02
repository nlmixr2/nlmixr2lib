Mody_2022_cisplatin_cimetidine_static_mdamb468 <- function() {
  description <- "In vitro (MDA-MB-468 human breast-cancer cell line; OCT2-positive). Static 72-h concentration-response model for cisplatin (CIS) and cimetidine (CIM) alone and in combination (Mody 2022 Eqs 1 and 2; Table 1, MDA-MB-468 columns). This is the ALGEBRAIC endpoint model, not a time-course model: it predicts percent cell viability at 72 h as a function of the two nominal applied concentrations, which enter as the covariates CONC_CISPLATIN_UM and CONC_CIMETIDINE_UM rather than as ODE states. The combination is described by a competitive interaction model (Eq 2) in which the interaction parameter psi scales the half-maximal inhibitory concentration of BOTH drugs; psi > 1 is antagonistic, psi < 1 synergistic and psi = 1 additive. Estimated psi is 1.27 (antagonistic) in the OCT2-positive MDA-MB-468 line. The single-agent Imax, IC50 and Hill values were FIXED from the Eq-1 single-agent concentration-response fits and only psi was estimated (Monolix 2016R1). Setting either concentration to zero and psi to 1 recovers the single-agent inhibitory Hill model of Eq 1. Sibling models: Mody_2022_cisplatin_cimetidine_static_huh7 (the OCT2-negative cell line) and Mody_2022_cisplatin_cimetidine_mdamb468 (the time-course PD model fitted to the same cells)."
  reference <- paste(
    "Mody H, Vaidya TR, Ait-Oudhia S (2023).",
    "Pharmacodynamic Modeling to Evaluate the Impact of Cimetidine,",
    "an OCT2 Inhibitor, on the Anticancer Effects of Cisplatin.",
    "Cells 12(1):57.",
    "doi:10.3390/cells12010057.",
    sep = " "
  )
  vignette <- "Mody_2022_cisplatin_cimetidine_cancer"

  units <- list(
    time = "h (the model is evaluated at the single 72 h assay endpoint)",
    dosing = "not applicable (drug exposure enters as the concentration covariates)",
    concentration = "uM (both drug concentration covariates); % (cell viability, the PD readout)"
  )

  # CONC_CISPLATIN_UM / CONC_CIMETIDINE_UM are the experimentally applied,
  # nominal well concentrations of the 72-h static assay. They are
  # supplied as covariates from the event data.
  depends <- c("CONC_CISPLATIN_UM", "CONC_CIMETIDINE_UM")

  compartmentData <- list()

  covariateData <- list(
    CONC_CISPLATIN_UM = list(
      description = "Nominal cisplatin concentration applied to the well",
      units = "uM",
      type = "continuous",
      reference_category = NULL,
      notes = "Experimentally controlled assay input, constant over the 72 h exposure. Static combination levels: 0.05, 0.1, 0.5, 1, 5 and 25 uM (Figure 2A), crossed with the six CIM levels to give 36 combinations. In-vitro experimental input for an in-vitro assay model.",
      source_name = "CIS concentration (Methods, CCK-8 cell viability assay; Figure 2A)"
    ),
    CONC_CIMETIDINE_UM = list(
      description = "Nominal cimetidine concentration applied to the well",
      units = "uM",
      type = "continuous",
      reference_category = NULL,
      notes = "Experimentally controlled assay input, constant over the 72 h exposure. Static combination levels: 0.05, 0.1, 0.5, 1, 2 and 4 mM = 50, 100, 500, 1000, 2000 and 4000 uM (Figure 2A). Reported in mM in the paper; carried in uM here for consistency with CONC_CISPLATIN_UM.",
      source_name = "CIM concentration (Methods, CCK-8 cell viability assay; Figure 2A)"
    )
  )

  population <- list(
    species = "in vitro (MDA-MB-468 human breast-cancer cell line)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    disease_state = "Triple-negative breast cancer; OCT2-positive. MDA-MB-468 cells seeded at 5 x 10^3 cells per well (100 uL) of a 96-well plate, incubated overnight, then exposed to CIS, CIM or their combination and assayed for viability with CCK-8 (absorbance 450 nm).",
    dose_range = "CIS 0.05-25 uM, CIM 0.05-4 mM, and 36 CIS x CIM combinations of those levels (static concentration-response).",
    cell_line = "MDA-MB-468 (ATCC, Manassas, VA); OCT2-positive human breast cancer.",
    culture = "DMEM with fetal bovine serum, MEM non-essential amino acids, sodium bicarbonate and penicillin/streptomycin; 37 C, humidified; passaged with 0.25% trypsin / 2.21 mM EDTA.",
    notes = "Static 72-h endpoint assay, at least triplicate wells per condition against matched vehicle controls. Only psi was estimated in Eq 2; every other parameter was fixed from the single-agent Eq-1 fits."
  )

  paper_specific_parameters <- c("lsf_kc50_combination")

  ini({
    # ================================================================
    # SINGLE-AGENT CONCENTRATION-RESPONSE -- Mody 2022 Table 1 (MDA-MB-468)
    # ================================================================
    # Eq 2's baseline is stated as 'R0 is % cell viability at baseline
    # (i.e., 100%)', so the competitive interaction model uses 100 rather
    # than the per-drug Eq-1 baselines (Table 1 reports 100 fixed for CIS
    # and 97.4 for the CIM curve).
    lrbase <- fixed(log(100))
    label("Baseline percent cell viability R0 (%)") # Eq 2 text: R0 at baseline = 100%

    limax_cisplatin <- fixed(log(1))
    label("Maximal fractional inhibition of viability by CIS, Imax,CIS (unitless)") # Table 1 MDA-MB-468: 1 (Fixed)
    lic50_cisplatin <- fixed(log(0.39))
    label("CIS concentration for half-maximal inhibition IC50,CIS (uM)") # Table 1 MDA-MB-468: 0.39 uM (11.8% RSE)
    hill_cisplatin <- fixed(1)
    label("Hill coefficient gamma for CIS (unitless)") # Table 1 MDA-MB-468: 1 (Fixed)

    limax_cimetidine <- fixed(log(1))
    label("Maximal fractional inhibition of viability by CIM, Imax,CIM (unitless)") # Table 1 MDA-MB-468: 1 (2.78% RSE)
    lic50_cimetidine <- fixed(log(3280))
    label("CIM concentration for half-maximal inhibition IC50,CIM (uM)") # Table 1 MDA-MB-468: 3.28 mM = 3280 uM (3.85% RSE)
    hill_cimetidine <- fixed(1.83)
    label("Hill coefficient gamma for CIM (unitless)") # Table 1 MDA-MB-468: 1.83 (10.5% RSE)

    # The only parameter estimated in Eq 2.
    lsf_kc50_combination <- log(1.27)
    label("CIS-CIM interaction parameter psi; >1 antagonistic, <1 synergistic, =1 additive (unitless)") # Results / Figure 2 caption: psi = 1.27

    # Table 1 reports %RSE on point estimates only; no residual-error
    # magnitude is reported. Encoded as fixed(0) rather than invented.
    addSd_viability <- fixed(0)
    label("Additive residual SD on percent cell viability; ZERO - not reported in source (%)")
  })

  model({
    rbase <- exp(lrbase)
    imax_cisplatin <- exp(limax_cisplatin)
    ic50_cisplatin <- exp(lic50_cisplatin)
    imax_cimetidine <- exp(limax_cimetidine)
    ic50_cimetidine <- exp(lic50_cimetidine)
    sf_kc50_combination <- exp(lsf_kc50_combination)

    # Competitive interaction model, Eq 2. Each drug contributes a
    # psi-scaled, Hill-transformed concentration ratio; the two ratios
    # compete in a shared denominator that also carries the +1 for the
    # drug-free state. Hill coefficients are on the natural scale.
    ratio_cisplatin <- (CONC_CISPLATIN_UM / (sf_kc50_combination * ic50_cisplatin))^hill_cisplatin
    ratio_cimetidine <- (CONC_CIMETIDINE_UM / (sf_kc50_combination * ic50_cimetidine))^hill_cimetidine

    viability <- rbase *
      (1 - (imax_cisplatin * ratio_cisplatin + imax_cimetidine * ratio_cimetidine) /
        (ratio_cisplatin + ratio_cimetidine + 1))

    viability ~ add(addSd_viability)
  })
}
