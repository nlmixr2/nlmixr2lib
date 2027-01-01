Hendriks_2010_p38_inhibitor_atpcomp_altered_qsp <- function() {
  description <- paste(
    "In vitro (cell-free biochemical assay). QSP. Hendriks 2010 ATP-competitive",
    "p38-inhibitor model combined with the MK2-alters-p38 mechanism (the paper's",
    "'two additive mechanisms'; Figure 9, Figure 10): the ATP-competitive",
    "inhibitor model plus the altered-p38 (p38*) state created after MK2",
    "phosphorylation, with KD_ATP, KD_ATF2 (both 10-fold raised) and kcat_ATF2",
    "(10-fold lowered) for p38*. Both the inhibitor-driven sequestration of p38",
    "into the p38-MK2-inhibitor complex and the MK2-induced reduction of p38",
    "activity toward ATF2 left-shift the phospho-ATF2 dose-response. f_sel = 0",
    "classical, 0.99 substrate-selective. Mass action, time in s, nM.",
    "Deterministic: no IIV, no residual error.",
    sep = " "
  )
  reference <- paste(
    "Hendriks BS, Seidl KM, Chabot JR (2010). Two additive mechanisms impair",
    "the differentiation of 'substrate-selective' p38 inhibitors from classical",
    "p38 inhibitors in vitro. BMC Syst Biol 4:23. doi:10.1186/1752-0509-4-23.",
    "PMCID: PMC2850882. Rate laws from the authors' SBML deposit (Additional",
    "file 3) and Jacobian deposit (Additional file 4); fixed parameter values",
    "from the Jacobian 'main' parameter set, which is the as-run model and",
    "differs from the literature affinities tabulated in Table 2 (see vignette).",
    sep = " "
  )
  vignette <- "Hendriks_2010_p38_mapk_qsp"

  units <- list(
    time = "s",
    dosing = "none (the assay starts at the reaction initial concentrations; inhibitor and MK2 levels are the ic_* parameters in nM)",
    concentration = "nM"
  )

  covariateData <- list()

  paper_specific_compartments <- c(
    "adp",
    "atp",
    "inh",
    "mk2",
    "p38",
    "atf2",
    "pmk2",
    "patf2",
    "p38_atp",
    "p38_inh",
    "p38_mk2",
    "p38post",
    "p38_atf2",
    "p38_atp_mk2",
    "p38_mk2_inh",
    "p38post_atp",
    "p38post_inh",
    "p38post_mk2",
    "p38_atf2_inh",
    "p38_atp_atf2",
    "p38post_atf2",
    "p38post_atp_mk2",
    "p38post_mk2_inh",
    "p38post_atf2_inh",
    "p38post_atp_atf2"
  )
  paper_specific_parameters <- c(
    "kon_atp",
    "kd_atp",
    "kon_atf2",
    "kd_atf2",
    "kon_mk2",
    "kd_mk2",
    "kcat_atf2",
    "kcat_mk2",
    "kon_inh",
    "kd_inh",
    "f_sel",
    "kon_post_atp",
    "kd_post_atp",
    "kon_post_atf2",
    "kd_post_atf2",
    "kcat_post_atf2",
    "krelax_p38post",
    "ic_p38",
    "ic_atp",
    "ic_mk2",
    "ic_atf2",
    "ic_inh"
  )

  compartmentData <- list(
    adp = list(analyte = "ADP", units = "nM", specimen = "not applicable", verified = TRUE),
    atp = list(analyte = "ATP", units = "nM", specimen = "not applicable", verified = TRUE),
    inh = list(analyte = "p38 inhibitor (free)", units = "nM", specimen = "not applicable", verified = TRUE),
    mk2 = list(
      analyte = "MAPK-activated protein kinase 2 (MK2)",
      units = "nM",
      specimen = "not applicable",
      verified = TRUE
    ),
    p38 = list(
      analyte = "active (MKK6-phosphorylated) p38 MAP kinase",
      units = "nM",
      specimen = "not applicable",
      verified = TRUE
    ),
    atf2 = list(
      analyte = "activating transcription factor 2 (ATF2)",
      units = "nM",
      specimen = "not applicable",
      verified = TRUE
    ),
    pmk2 = list(analyte = "phospho-MK2", units = "nM", specimen = "not applicable", verified = TRUE),
    patf2 = list(analyte = "phospho-ATF2", units = "nM", specimen = "not applicable", verified = TRUE),
    p38_atp = list(analyte = "p38-ATP binary complex", units = "nM", specimen = "not applicable", verified = TRUE),
    p38_inh = list(analyte = "p38-inhibitor complex", units = "nM", specimen = "not applicable", verified = TRUE),
    p38_mk2 = list(analyte = "p38-MK2 binary complex", units = "nM", specimen = "not applicable", verified = TRUE),
    p38post = list(analyte = "MK2-altered p38 (p38*)", units = "nM", specimen = "not applicable", verified = TRUE),
    p38_atf2 = list(analyte = "p38-ATF2 binary complex", units = "nM", specimen = "not applicable", verified = TRUE),
    p38_atp_mk2 = list(
      analyte = "p38-ATP-MK2 ternary complex",
      units = "nM",
      specimen = "not applicable",
      verified = TRUE
    ),
    p38_mk2_inh = list(
      analyte = "p38-MK2-inhibitor complex",
      units = "nM",
      specimen = "not applicable",
      verified = TRUE
    ),
    p38post_atp = list(analyte = "p38*-ATP binary complex", units = "nM", specimen = "not applicable", verified = TRUE),
    p38post_inh = list(analyte = "p38*-inhibitor complex", units = "nM", specimen = "not applicable", verified = TRUE),
    p38post_mk2 = list(analyte = "p38*-MK2 binary complex", units = "nM", specimen = "not applicable", verified = TRUE),
    p38_atf2_inh = list(
      analyte = "p38-ATF2-inhibitor complex",
      units = "nM",
      specimen = "not applicable",
      verified = TRUE
    ),
    p38_atp_atf2 = list(
      analyte = "p38-ATP-ATF2 ternary complex",
      units = "nM",
      specimen = "not applicable",
      verified = TRUE
    ),
    p38post_atf2 = list(
      analyte = "p38*-ATF2 binary complex",
      units = "nM",
      specimen = "not applicable",
      verified = TRUE
    ),
    p38post_atp_mk2 = list(
      analyte = "p38*-ATP-MK2 ternary complex",
      units = "nM",
      specimen = "not applicable",
      verified = TRUE
    ),
    p38post_mk2_inh = list(
      analyte = "p38*-MK2-inhibitor complex",
      units = "nM",
      specimen = "not applicable",
      verified = TRUE
    ),
    p38post_atf2_inh = list(
      analyte = "p38*-ATF2-inhibitor complex",
      units = "nM",
      specimen = "not applicable",
      verified = TRUE
    ),
    p38post_atp_atf2 = list(
      analyte = "p38*-ATP-ATF2 ternary complex",
      units = "nM",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "in vitro (cell-free biochemical assay)",
    n_subjects = NA_integer_,
    n_studies = NA_integer_,
    disease_state = paste(
      "Recombinant human proteins in a defined buffer: active p38 (MKK6-",
      "activated, in-house), ATF2 (Santa Cruz SC-4007) and MK2 (Upstate",
      "14-349), 20 mM HEPES pH 7.5, 10 mM MgCl2, 50 uM ATP, 37 C.",
      sep = " "
    ),
    dose_range = "0.5 nM active p38, 100 nM ATF2, 10 nM MK2, 50000 nM ATP; inhibitor 0-1e7 nM in the dose-response.",
    notes = paste(
      "Cell-free mechanistic model. Forward binding rate constants are",
      "diffusion-limited; dissociation constants follow kr = KD * kf.",
      "No estimation uncertainty is reported. Combines the inhibitor (f_sel) with the fully altered p38* (kon_post_* / kd_post_* / kcat_post_atf2).",
      sep = " "
    )
  )

  ini({
    # Fixed mass-action rate constants of the as-run Jacobian 'main' model
    # (Additional files 3 and 4). Time in SECONDS, concentration in nM.
    # Forward constants kon_* = kf; dissociation recovered as kr = KD * kf
    # in model(). Deposit KD values are the as-run values and differ from
    # the literature affinities in Table 2 (see vignette).
    kon_atp <- fixed(0.01) ; label("p38-ATP forward binding rate constant (1/(nM*s))")  # SBML kf_ATP = 0.01; diffusion-limited 1e7 /M/s
    kd_atp <- fixed(23000) ; label("p38-ATP equilibrium dissociation constant (nM)")  # Jacobian main P_KD_ATP = 23000 nM (23 uM); Table 2 lists 67 uM
    kon_atf2 <- fixed(0.001) ; label("p38-ATF2 forward binding rate constant (1/(nM*s))")  # SBML kf_ATF2 = 0.001; diffusion-limited 1e6 /M/s
    kd_atf2 <- fixed(6200) ; label("p38-ATF2 equilibrium dissociation constant (nM)")  # Jacobian main P_KD_ATF2 = 6200 nM (6.2 uM); Table 2 lists 38 uM
    kon_mk2 <- fixed(0.001) ; label("p38-MK2 forward binding rate constant (1/(nM*s))")  # SBML kf_MK2 = 0.001; diffusion-limited 1e6 /M/s
    kd_mk2 <- fixed(6.3) ; label("p38-MK2 equilibrium dissociation constant (nM)")  # Jacobian main P_KD_MK2 = 6.3 nM; Table 2 lists 20 nM
    kcat_atf2 <- fixed(1.1) ; label("p38-ATF2 catalytic rate constant (1/s)")  # Jacobian main P_kc_p38ATF2 = 1.1 /s; Table 2 lists 1.2 /s
    kcat_mk2 <- fixed(0.33) ; label("p38-MK2 catalytic rate constant (1/s)")  # Jacobian main P_kc_p38MK2 = 0.33 /s; Table 2 lists 0.17/2.4 /s
    kon_inh <- fixed(0.01) ; label("p38-inhibitor forward binding rate constant (1/(nM*s))")  # SBML kf_i = kf_ssi = 0.01; diffusion-limited 1e7 /M/s
    kd_inh <- fixed(1) ; label("p38-inhibitor equilibrium dissociation constant KI (nM)")  # Jacobian main P_KD_i = P_KD_ssi = 1 nM; matches the text KI = 1 nM
    f_sel <- fixed(0.99) ; label("Substrate selectivity of the inhibitor, 0 = classical and 1 = perfectly selective (unitless)")  # Jacobian main P_f = 0.99; set to 0 to recover a classical non-selective inhibitor
    kon_post_atp <- fixed(0.01) ; label("MK2-altered-p38 (p38*)-ATP forward binding rate constant (1/(nM*s))")  # SBML kf_postATP = 0.01
    kd_post_atp <- fixed(230000) ; label("MK2-altered-p38 (p38*)-ATP dissociation constant (nM)")  # Jacobian main P_KD_postATP = 230000 nM = 10x KD_ATP
    kon_post_atf2 <- fixed(0.001) ; label("MK2-altered-p38 (p38*)-ATF2 forward binding rate constant (1/(nM*s))")  # SBML kf_postATF2 = 0.001
    kd_post_atf2 <- fixed(62000) ; label("MK2-altered-p38 (p38*)-ATF2 dissociation constant (nM)")  # Jacobian main P_KD_postATF2 = 62000 nM = 10x KD_ATF2
    kcat_post_atf2 <- fixed(0.11) ; label("MK2-altered-p38 (p38*)-ATF2 catalytic rate (1/s)")  # Jacobian main P_kc_postp38ATF2 = 0.11 /s = kcat_ATF2 / 10
    krelax_p38post <- fixed(0) ; label("Relaxation rate of altered p38* back to active p38 (1/s)")  # Jacobian main P_kc_p38relax = 0 (irreversible alteration)
    ic_p38 <- fixed(0.5) ; label("Initial active p38 concentration (nM)")  # Jacobian main IC_active_p38 = 0.5 nM
    ic_atp <- fixed(50000) ; label("Initial ATP concentration (nM)")  # Jacobian main IC_ATP = 50000 nM (50 uM)
    ic_mk2 <- fixed(10) ; label("Initial MK2 concentration (nM)")  # Jacobian main IC_MK2 = 10 nM
    ic_atf2 <- fixed(100) ; label("Initial ATF2 concentration (nM)")  # Jacobian main IC_ATF2 = 100 nM
    ic_inh <- fixed(1000) ; label("Initial inhibitor concentration (nM)")  # Jacobian main IC_I = 1000 nM; swept across the dose-response
  })

  model({
    # Mass-action fluxes (nM/s), one per SBML reaction of the 'SSI_ATPCompetitive_MK2changesp38' submodel.
    j_rxn1 <- kon_mk2 * p38 * mk2 - kd_mk2 * kon_mk2 * p38_mk2
    j_rxn9 <- kon_inh * inh * p38 - 1 / (1 - f_sel) * (kd_inh * kon_inh) * p38_inh
    j_rxn6 <- kon_atp * p38_atf2 * atp - kd_atp * kon_atp * p38_atp_atf2
    j_rxn21 <- krelax_p38post * p38post_atp
    j_rxnatf2 <- kcat_atf2 * p38_atp_atf2
    j_rxn19 <- kon_post_atp * atp * p38post_mk2 - kd_post_atp * kon_post_atp * p38post_atp_mk2
    j_rxn <- kon_atp * p38 * atp - kd_atp * kon_atp * p38_atp
    j_rxn5 <- kon_atf2 * atf2 * p38 - kd_atf2 * kon_atf2 * p38_atf2
    j_rxn15 <- kon_post_atf2 * atf2 * p38post_atp - kd_post_atf2 * kon_post_atf2 * p38post_atp_atf2
    j_rxn11 <- kon_inh * inh * p38_mk2 - kd_inh * kon_inh * p38_mk2_inh
    j_rxn18 <- kon_mk2 * mk2 * p38post_atp - kd_mk2 * kon_mk2 * p38post_atp_mk2
    j_rxn13c <- kon_mk2 * p38post_inh * mk2 - (1 - f_sel) * (kd_mk2 * kon_mk2) * p38post_mk2_inh
    j_rxn14 <- kon_post_atf2 * p38post * atf2 - kd_post_atf2 * kon_post_atf2 * p38post_atf2
    j_rxn7 <- kon_atf2 * atf2 * p38_atp - kd_atf2 * kon_atf2 * p38_atp_atf2
    j_rxnmk2 <- kcat_mk2 * p38_atp_mk2
    j_rxn6a <- kon_post_atp * p38post_atf2 * atp - kd_post_atp * kon_post_atp * p38post_atp_atf2
    j_rxn10 <- kon_inh * inh * p38_atf2 - 1 / (1 - f_sel) * (kd_inh * kon_inh) * p38_atf2_inh
    j_rxn17 <- kon_mk2 * p38post * mk2 - kd_mk2 * kon_mk2 * p38post_mk2
    j_rxn11b <- kon_inh * inh * p38post_mk2 - kd_inh * kon_inh * p38post_mk2_inh
    j_rxn16 <- kon_post_atp * p38post * atp - kd_post_atp * kon_post_atp * p38post_atp
    j_rxn9b <- kon_inh * p38post * inh - 1 / (1 - f_sel) * (kd_inh * kon_inh) * p38post_inh
    j_rxn13 <- krelax_p38post * p38post
    j_rxn13b <- kon_mk2 * p38_inh * mk2 - (1 - f_sel) * (kd_mk2 * kon_mk2) * p38_mk2_inh
    j_rxn10b <- kon_inh * p38post_atf2 * inh - 1 / (1 - f_sel) * (kd_inh * kon_inh) * p38post_atf2_inh
    j_rxn12 <- kon_atf2 * p38_inh * atf2 - kd_atf2 * kon_atf2 * p38_atf2_inh
    j_rxn2 <- kon_mk2 * p38_atp * mk2 - kd_mk2 * kon_mk2 * p38_atp_mk2
    j_rxnatf2a <- kcat_post_atf2 * p38post_atp_atf2
    j_rxn20 <- kcat_mk2 * p38post_atp_mk2
    j_rxn12b <- kon_post_atf2 * p38post_inh * atf2 - kd_post_atf2 * kon_post_atf2 * p38post_atf2_inh
    j_rxn3 <- kon_atp * atp * p38_mk2 - kd_atp * kon_atp * p38_atp_mk2
    # Species balances (nM/s)
    d/dt(adp) <- j_rxnatf2 + j_rxnmk2 + j_rxnatf2a + j_rxn20
    d/dt(atp) <- -j_rxn6 - j_rxn19 - j_rxn - j_rxn6a - j_rxn16 - j_rxn3
    d/dt(inh) <- -j_rxn9 - j_rxn11 - j_rxn10 - j_rxn11b - j_rxn9b - j_rxn10b
    d/dt(mk2) <- -j_rxn1 - j_rxn18 - j_rxn13c - j_rxn17 - j_rxn13b - j_rxn2
    d/dt(p38) <- -j_rxn1 - j_rxn9 + j_rxnatf2 - j_rxn - j_rxn5 + j_rxn13
    d/dt(atf2) <- -j_rxn5 - j_rxn15 - j_rxn14 - j_rxn7 - j_rxn12 - j_rxn12b
    d/dt(pmk2) <- j_rxnmk2 + j_rxn20
    d/dt(patf2) <- j_rxnatf2 + j_rxnatf2a
    d/dt(p38_atp) <- j_rxn21 + j_rxn - j_rxn7 - j_rxn2
    d/dt(p38_inh) <- j_rxn9 - j_rxn13b - j_rxn12
    d/dt(p38_mk2) <- j_rxn1 - j_rxn11 - j_rxn3
    d/dt(p38post) <- -j_rxn14 + j_rxnmk2 - j_rxn17 - j_rxn16 - j_rxn9b - j_rxn13 + j_rxnatf2a + j_rxn20
    d/dt(p38_atf2) <- -j_rxn6 + j_rxn5 - j_rxn10
    d/dt(p38_atp_mk2) <- -j_rxnmk2 + j_rxn2 + j_rxn3
    d/dt(p38_mk2_inh) <- j_rxn11 + j_rxn13b
    d/dt(p38post_atp) <- -j_rxn21 - j_rxn15 - j_rxn18 + j_rxn16
    d/dt(p38post_inh) <- -j_rxn13c + j_rxn9b - j_rxn12b
    d/dt(p38post_mk2) <- -j_rxn19 + j_rxn17 - j_rxn11b
    d/dt(p38_atf2_inh) <- j_rxn10 + j_rxn12
    d/dt(p38_atp_atf2) <- j_rxn6 - j_rxnatf2 + j_rxn7
    d/dt(p38post_atf2) <- j_rxn14 - j_rxn6a - j_rxn10b
    d/dt(p38post_atp_mk2) <- j_rxn19 + j_rxn18 - j_rxn20
    d/dt(p38post_mk2_inh) <- j_rxn13c + j_rxn11b
    d/dt(p38post_atf2_inh) <- j_rxn10b + j_rxn12b
    d/dt(p38post_atp_atf2) <- j_rxn15 + j_rxn6a - j_rxnatf2a

    # Assay read-outs: TOTAL phosphorylated substrate across every
    # species carrying the phospho moiety (the antibody detects bound
    # and free alike), matching the deposit report_* variables.
    mk2p <- pmk2
    atf2p <- patf2

    # Initial concentrations (nM).
    p38(0) <- ic_p38
    atp(0) <- ic_atp
    mk2(0) <- ic_mk2
    atf2(0) <- ic_atf2
    inh(0) <- ic_inh
  })
}
