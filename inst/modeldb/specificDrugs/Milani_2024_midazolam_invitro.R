Milani_2024_midazolam_invitro <- function() {
  description <- "In vitro (Gut-Liver organ-on-a-chip: Caco-2/HT29 Transwell monolayer + primary human hepatocytes in a recirculating liver microphysiological system). Mechanistic in vitro PK model of midazolam (MDZ) and its metabolite 1'-hydroxymidazolam (1'-OH-MDZ) in a three-medium-compartment Gut-Liver organ-on-a-chip (apical medium, basolateral medium, liver medium), used by Milani 2024 for a priori experimental design. Drug added to the apical medium crosses the gut cell monolayer by passive permeability (two membranes in series, each with permeability clearance 2 * Papp * SA) into the basolateral medium, which exchanges with the liver medium by an inter-compartmental medium flow Q. MDZ is metabolized to 1'-OH-MDZ by CYP3A4 in the gut cells (CLint,gut) and in the hepatocytes (CLint,hep); 1'-OH-MDZ leaves the gut cells to both sides by its own Papp and is glucuronidated in the hepatocytes (CLint,hep of 1'-OH-MDZ). Unbound medium concentrations drive permeation and hepatic metabolism; hepatocyte permeability is assumed much faster than metabolism, so the hepatocyte compartment is at instantaneous equilibrium with the unbound liver medium. Zero-order medium evaporation reduces the apical and liver medium volumes; the basolateral volume is constant. Between-experiment parameter uncertainty is log-normal (Milani 2024 Equations 3 and 8); residual error is exponential."
  reference <- paste(
    "Milani N, Parrott N, Galetin A, Fowler S, Gertz M. In silico modeling and",
    "simulation of organ-on-a-chip systems to support data analysis and a priori",
    "experimental design. CPT Pharmacometrics Syst Pharmacol. 2024;13(4):524-543.",
    "doi:10.1002/psp4.13110. PMID: 38356302. PMCID: PMC11015085.",
    "Structure: Supplementary Figure S7, Methods 'Simulation of experimental",
    "outcomes' and Equations 3, 7 and 8; parameter values and uncertainty:",
    "Supplementary Table S9. Equation form of the gut-liver compartments,",
    "the permeability conversion factor (0.006) and the two-membrane",
    "permeability factor (NPERM = 2): the authors' R/RxODE code",
    "(github.com/bedapub/Hepatocytes-activity-distribution, file",
    "Example_cases_system_param.R, models gut.liver.pop and gut.liver.MM).",
    sep = " "
  )
  vignette <- "Milani_2024_midazolam_invitro"
  units <- list(time = "min", dosing = "pmol", concentration = "umol/L")

  dosing <- c("apical")

  paper_specific_compartments <- c(
    "apical",
    "gut_monolayer",
    "basolateral",
    "liver_mps",
    "apical_1ohm",
    "gut_monolayer_1ohm",
    "basolateral_1ohm",
    "liver_mps_1ohm"
  )
  paper_specific_parameters <- c(
    "lkev_apical",
    "lkev_liver",
    "lncell_ent",
    "lncell_hep",
    "nperm",
    "sa_transwell"
  )

  compartmentData <- list(
    apical = list(analyte = "midazolam", units = "pmol", specimen = "not applicable", verified = TRUE),
    gut_monolayer = list(analyte = "midazolam", units = "pmol", specimen = "not applicable", verified = TRUE),
    basolateral = list(analyte = "midazolam", units = "pmol", specimen = "not applicable", verified = TRUE),
    liver_mps = list(analyte = "midazolam", units = "pmol", specimen = "not applicable", verified = TRUE),
    apical_1ohm = list(analyte = "1'-hydroxymidazolam", units = "pmol", specimen = "not applicable", verified = TRUE),
    gut_monolayer_1ohm = list(
      analyte = "1'-hydroxymidazolam",
      units = "pmol",
      specimen = "not applicable",
      verified = TRUE
    ),
    basolateral_1ohm = list(
      analyte = "1'-hydroxymidazolam",
      units = "pmol",
      specimen = "not applicable",
      verified = TRUE
    ),
    liver_mps_1ohm = list(analyte = "1'-hydroxymidazolam", units = "pmol", specimen = "not applicable", verified = TRUE)
  )

  covariateData <- list()

  population <- list(
    species = "in vitro (Gut-Liver organ-on-a-chip, CN Bio; Caco-2/HT29 co-culture Transwell + primary human hepatocytes)",
    n_subjects = NA_integer_,
    n_studies = NA_integer_,
    system = paste(
      "Gut-Liver organ-on-a-chip of Milani et al. 2022 (Lab Chip): apical medium 325 uL over a",
      "0.33 cm^2 Transwell, basolateral medium 1506 uL, liver medium 1394 uL; 0.30 million",
      "enterocytes and 0.30 million hepatocytes; gut-liver medium flow 90 uL/min",
      "(Supplementary Table S9)."
    ),
    dose_range = "midazolam 10 uM in the apical medium at time zero (3250 pmol in 325 uL)",
    disease_state = "not applicable (in vitro cell-culture device)",
    notes = paste(
      "Simulation (design) model, not fitted to experimental data: the drug parameters are",
      "prior values from standard in vitro systems (Caco-2 Papp, suspended enterocyte and",
      "hepatocyte CLint; Supplementary Table S9), each with a between-experiment uncertainty",
      "used to simulate 2500 experiments (Figure 6). The same structure was then used to",
      "back-estimate Papp (MDZ, 1'-OH-MDZ), CLint,gut (MDZ) and CLint,hep (MDZ, 1'-OH-MDZ)",
      "from 100 simulated experiments (Table 1)."
    )
  )

  ini({
    # Drug parameters: the five in vitro DMPK parameters that the design is built to estimate (Table 1)
    lpapp <- log(324); label("Apparent permeability of midazolam across the gut cell monolayer, Papp (nm/s)") # Table S9 'Papp(gut) MDZ' = 324 (20%); Table 1 typical value 324
    lpapp_1ohm <- log(324); label("Apparent permeability of 1'-hydroxymidazolam across the gut cell monolayer, Papp (nm/s)") # Table S9 'Papp(gut) 1'-OH-MDZ' = 324 (50%); Table 1 typical value 324
    lclint_gut <- log(17); label("Gut cell intrinsic clearance of midazolam to 1'-hydroxymidazolam, CLint,gut (uL/min/10^6 cells)") # Table S9 'CLint,gut MDZ' = 17 (20%); Table 1 typical value 17
    lclint_hepatic <- log(105); label("Hepatocyte intrinsic clearance of midazolam to 1'-hydroxymidazolam, CLint,hep (uL/min/10^6 cells)") # Table S9 'CLint,hep MDZ' = 105 (25%); Table 1 typical value 105
    lclint_hepatic_1ohm <- log(7.0); label("Hepatocyte intrinsic clearance of 1'-hydroxymidazolam (glucuronidation), CLint,hep (uL/min/10^6 cells)") # Table S9 'CLint,hep 1'-OH-MDZ' = 7.0 (35%); Table 1 typical value 7.0

    # System parameters with between-experiment uncertainty (held at their typical values when fitting; Methods 'Verification of the proposed sampling points')
    lq <- fixed(log(90)); label("Gut-liver inter-compartmental medium flow rate, Q (uL/min)") # Table S9 'Q (flowest limit)' = 90 (20%)
    lncell_ent <- fixed(log(0.30)); label("Number of enterocytes on the Transwell (10^6 cells)") # Table S9 'N enterocytes' = 0.30 (15%)
    lncell_hep <- fixed(log(0.30)); label("Number of hepatocytes in the liver compartment (10^6 cells)") # Table S9 'N hepatocytes' = 0.30 (15%)
    lfu_apical <- fixed(log(0.33)); label("Unbound fraction of midazolam in the apical medium (fraction)") # Table S9 'fum apical MDZ' = 0.33 (5%)
    lfu_basolateral <- fixed(log(0.33)); label("Unbound fraction of midazolam in the basolateral and liver medium (fraction)") # Table S9 'fum basolateral MDZ' = 0.33 (5%)
    lfu_apical_1ohm <- fixed(log(0.72)); label("Unbound fraction of 1'-hydroxymidazolam in the apical medium (fraction)") # Table S9 'fum apical 1'-OH-MDZ' = 0.72 (5%)
    lfu_basolateral_1ohm <- fixed(log(0.72)); label("Unbound fraction of 1'-hydroxymidazolam in the basolateral and liver medium (fraction)") # Table S9 'fum basolateral 1'-OH-MDZ' = 0.72 (5%)
    lkev_apical <- fixed(log(0.01)); label("Zero-order medium evaporation rate from the apical compartment, kev (uL/min)") # Table S9 'Evaporation constant apical side' = 0.01 (15%)
    lkev_liver <- fixed(log(0.05)); label("Zero-order medium evaporation rate from the liver compartment, kev (uL/min)") # Table S9 'Evaporation constant liver comp.' = 0.05 (15%)

    # Fixed device constants
    v_apical <- fixed(325); label("Initial apical medium volume (uL)") # Table S9 'V Apical' = 325
    v_basolateral <- fixed(1506); label("Basolateral medium volume, constant (uL)") # Table S9 'V Basolateral' = 1506
    v_liver <- fixed(1394); label("Initial liver medium volume (uL)") # Table S9 'V Liver' = 1394
    sa_transwell <- fixed(0.33); label("Transwell surface area, SA (cm^2)") # Table S9 'Surface area side' = 0.33
    vcell_ent <- fixed(1.7); label("Enterocyte volume per million cells (uL/10^6 cells)") # Table S9 'V enterocytes' = 1.7
    vcell_hep <- fixed(3.9); label("Hepatocyte volume per million cells (uL/10^6 cells)") # Table S9 'V hepatocytes' = 3.9
    nperm <- fixed(2); label("Permeability factor per membrane of the two-membrane monolayer, NPERM (unitless)") # authors' code Example_cases_system_param.R, 'NPERM=2' ('perm factor')

    # Between-experiment uncertainty, P_i = P * exp(eta_i) (Equations 3 and 8); variance = CV^2 (authors' code convention, e.g. 15% -> 0.15^2)
    etalpapp ~ 0.04 # Table S9 Papp(gut) MDZ uncertainty 20% CV
    etalpapp_1ohm ~ 0.25 # Table S9 Papp(gut) 1'-OH-MDZ uncertainty 50% CV
    etalclint_gut ~ 0.04 # Table S9 CLint,gut MDZ uncertainty 20% CV
    etalclint_hepatic ~ 0.0625 # Table S9 CLint,hep MDZ uncertainty 25% CV
    etalclint_hepatic_1ohm ~ 0.1225 # Table S9 CLint,hep 1'-OH-MDZ uncertainty 35% CV
    etalq ~ 0.04 # Table S9 Q uncertainty 20% CV
    etalncell_ent ~ 0.0225 # Table S9 N enterocytes uncertainty 15% CV
    etalncell_hep ~ 0.0225 # Table S9 N hepatocytes uncertainty 15% CV
    etalfu_apical ~ 0.0025 # Table S9 fum apical MDZ uncertainty 5% CV
    etalfu_basolateral ~ 0.0025 # Table S9 fum basolateral MDZ uncertainty 5% CV
    etalfu_apical_1ohm ~ 0.0025 # Table S9 fum apical 1'-OH-MDZ uncertainty 5% CV
    etalfu_basolateral_1ohm ~ 0.0025 # Table S9 fum basolateral 1'-OH-MDZ uncertainty 5% CV
    etalkev_apical ~ 0.0225 # Table S9 evaporation apical uncertainty 15% CV
    etalkev_liver ~ 0.0225 # Table S9 evaporation liver uncertainty 15% CV

    # Residual error: exponential, 15% in all compartments (Table S9 'RUV (in all compartments)' = 15% (exp.))
    expSd_Capical <- 0.15; label("Exponential residual error SD on the log scale, midazolam apical medium (unitless)") # Table S9 RUV 15% (exp.)
    expSd_Cbasolateral <- 0.15; label("Exponential residual error SD on the log scale, midazolam basolateral medium (unitless)") # Table S9 RUV 15% (exp.)
    expSd_Cliver_mps <- 0.15; label("Exponential residual error SD on the log scale, midazolam liver medium (unitless)") # Table S9 RUV 15% (exp.)
    expSd_Capical_1ohm <- 0.15; label("Exponential residual error SD on the log scale, 1'-hydroxymidazolam apical medium (unitless)") # Table S9 RUV 15% (exp.)
    expSd_Cbasolateral_1ohm <- 0.15; label("Exponential residual error SD on the log scale, 1'-hydroxymidazolam basolateral medium (unitless)") # Table S9 RUV 15% (exp.)
    expSd_Cliver_mps_1ohm <- 0.15; label("Exponential residual error SD on the log scale, 1'-hydroxymidazolam liver medium (unitless)") # Table S9 RUV 15% (exp.)
  })
  model({
    papp <- exp(lpapp + etalpapp)
    papp_1ohm <- exp(lpapp_1ohm + etalpapp_1ohm)
    clint_gut <- exp(lclint_gut + etalclint_gut)
    clint_hepatic <- exp(lclint_hepatic + etalclint_hepatic)
    clint_hepatic_1ohm <- exp(lclint_hepatic_1ohm + etalclint_hepatic_1ohm)
    q <- exp(lq + etalq)
    ncell_ent <- exp(lncell_ent + etalncell_ent)
    ncell_hep <- exp(lncell_hep + etalncell_hep)
    fu_apical <- exp(lfu_apical + etalfu_apical)
    fu_basolateral <- exp(lfu_basolateral + etalfu_basolateral)
    fu_apical_1ohm <- exp(lfu_apical_1ohm + etalfu_apical_1ohm)
    fu_basolateral_1ohm <- exp(lfu_basolateral_1ohm + etalfu_basolateral_1ohm)
    kev_apical <- exp(lkev_apical + etalkev_apical)
    kev_liver <- exp(lkev_liver + etalkev_liver)

    # Permeability clearance of each of the two monolayer membranes (Equation 7,
    # CLperm = Papp * SA); 0.006 converts nm/s * cm^2 to uL/min
    # (1 nm/s * 1 cm^2 = 1e-7 cm^3/s = 6e-3 uL/min).
    clperm <- papp * sa_transwell * 0.006 * nperm
    clperm_1ohm <- papp_1ohm * sa_transwell * 0.006 * nperm

    # Medium volumes shrink by zero-order evaporation (Equation 1); the
    # basolateral volume is held constant by the overspill to the liver medium.
    vt_apical <- v_apical - kev_apical * t
    vt_liver <- v_liver - kev_liver * t
    v_ent <- ncell_ent * vcell_ent
    # Hepatocytes at instantaneous equilibrium with the unbound liver medium
    # (hepatic permeability >> CLint,hep, Figure S7): cell concentration =
    # fu * medium concentration, so the lumped liver amount distributes over
    # vt_liver + fu * hepatocyte volume.
    vd_liver <- vt_liver + fu_basolateral * ncell_hep * vcell_hep
    vd_liver_1ohm <- vt_liver + fu_basolateral_1ohm * ncell_hep * vcell_hep

    c_apical <- apical / vt_apical
    c_ent <- gut_monolayer / v_ent
    c_basolateral <- basolateral / v_basolateral
    c_liver <- liver_mps / vd_liver
    c_apical_1ohm <- apical_1ohm / vt_apical
    c_ent_1ohm <- gut_monolayer_1ohm / v_ent
    c_basolateral_1ohm <- basolateral_1ohm / v_basolateral
    c_liver_1ohm <- liver_mps_1ohm / vd_liver_1ohm

    # Midazolam
    j_ap_ent <- clperm * (fu_apical * c_apical - c_ent)
    j_ent_bl <- clperm * (c_ent - fu_basolateral * c_basolateral)
    j_flow <- q * (c_basolateral - c_liver)
    met_gut <- clint_gut * ncell_ent * c_ent
    met_hep <- clint_hepatic * ncell_hep * fu_basolateral * c_liver

    d/dt(apical) <- -j_ap_ent
    d/dt(gut_monolayer) <- j_ap_ent - j_ent_bl - met_gut
    d/dt(basolateral) <- j_ent_bl - j_flow
    d/dt(liver_mps) <- j_flow - met_hep

    # 1'-hydroxymidazolam, formed in the gut cells and the hepatocytes
    j_ap_ent_1ohm <- clperm_1ohm * (fu_apical_1ohm * c_apical_1ohm - c_ent_1ohm)
    j_ent_bl_1ohm <- clperm_1ohm * (c_ent_1ohm - fu_basolateral_1ohm * c_basolateral_1ohm)
    j_flow_1ohm <- q * (c_basolateral_1ohm - c_liver_1ohm)
    elim_hep_1ohm <- clint_hepatic_1ohm * ncell_hep * fu_basolateral_1ohm * c_liver_1ohm

    d/dt(apical_1ohm) <- -j_ap_ent_1ohm
    d/dt(gut_monolayer_1ohm) <- j_ap_ent_1ohm - j_ent_bl_1ohm + met_gut
    d/dt(basolateral_1ohm) <- j_ent_bl_1ohm - j_flow_1ohm
    d/dt(liver_mps_1ohm) <- j_flow_1ohm + met_hep - elim_hep_1ohm

    Capical <- c_apical
    Cbasolateral <- c_basolateral
    Cliver_mps <- c_liver
    Capical_1ohm <- c_apical_1ohm
    Cbasolateral_1ohm <- c_basolateral_1ohm
    Cliver_mps_1ohm <- c_liver_1ohm

    Capical ~ lnorm(expSd_Capical)
    Cbasolateral ~ lnorm(expSd_Cbasolateral)
    Cliver_mps ~ lnorm(expSd_Cliver_mps)
    Capical_1ohm ~ lnorm(expSd_Capical_1ohm)
    Cbasolateral_1ohm ~ lnorm(expSd_Cbasolateral_1ohm)
    Cliver_mps_1ohm ~ lnorm(expSd_Cliver_mps_1ohm)
  })
}
