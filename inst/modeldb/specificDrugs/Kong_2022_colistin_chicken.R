Kong_2022_colistin_chicken <- function() {
  description <- paste0(
    "Preclinical (broiler chicken, mcr-1-positive Salmonella Typhimurium intestinal infection). ",
    "Inhibitory Imax PK/PD-index model for the in vivo effect of a single oral dose of colistin ",
    "ALONE on the ileum-content Salmonella count. The effect is the change in log10 CFU/g ",
    "intestinal content over the 24 h after dosing (positive = growth, negative = kill), and the ",
    "driver is the intestinal-content AUC0-24h/MIC index with the challenge strain 26FS14 MIC of ",
    "2 mg/L. Kong 2022 reports intestinal pharmacokinetics by non-compartmental analysis only ",
    "(Phoenix WinNonlin), so there is no PK model; supply AUC_COLISTIN_INTESTINE from the paper's ",
    "Table 2 or another intestinal colistin PK model. The sibling Kong_2022_colistin_ibg_chicken ",
    "is the separately fitted colistin plus isopropoxy benzene guanidine (IBG) combination."
  )
  reference <- paste(
    "Kong L, Lu Y, Yang L, Zhang W, Zuo B, Peng X, Qin Z, Li M, Zeng Z, Zeng D. (2022).",
    "Pharmacokinetics and Pharmacodynamics of Colistin Combined With Isopropoxy Benzene",
    "Guanidine Against mcr-1-Positive Salmonella in an Intestinal Infection Model.",
    "Frontiers in Microbiology 13:907116. doi:10.3389/fmicb.2022.907116. PMCID: PMC9163831.",
    "Model equation: Materials and Methods, 'Analysis of the PK/PD Relationship', Equation 2.",
    "Parameter estimates: Table 3 (Colistin column). MIC: Table 1 (strain 26FS14).",
    "Intestinal AUC0-24h: Table 2.",
    sep = " "
  )
  vignette <- "Kong_2022_colistin_ibg"

  units <- list(
    time = "h",
    dosing = "mg*h/L (intestinal-content colistin AUC0-24h, supplied as a covariate)",
    concentration = "log10 CFU/g ileum content (observation: change over 24 h after dosing)"
  )

  covariateData <- list(
    AUC_COLISTIN_INTESTINE = list(
      description = "Colistin area under the ileum-content concentration-time curve over 0-24 h after a single oral dose",
      units = "mg*h/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Kong 2022 derived AUC0-24h non-compartmentally (Phoenix WinNonlin 8.2) from ileum ",
        "contents of infected broilers (4 per time point) after a single gavage of 2, 4, 8 or ",
        "16 mg/kg colistin (Table 2: 31.58, 43.79, 191.81 and 505.29 mg*h/L). Divided inside ",
        "model() by the strain MIC (mg/L) to form the AUC0-24h/MIC index (h) of Table 3 and ",
        "Figure 3A. Set to 0 for the untreated control so the prediction reduces to e0."
      ),
      source_name = "AUC0-24h (Kong 2022 Table 2)"
    )
  )

  population <- list(
    species = "chicken (Sanhuang broiler)",
    n_subjects = 240L,
    n_studies = 1L,
    age_range = "2 weeks old at purchase, plus a 7-day acclimation before the PK study",
    weight_range = "100 +/- 10 g at purchase",
    organism = "Salmonella Typhimurium 26FS14 (mcr-1-positive, chicken clinical isolate); colistin MIC 2 mg/L alone (Table 1)",
    system = "Oral-gavage intestinal infection with 1 mL of 10^9-10^10 CFU/mL; ileum content sampled for colistin (LC-MS/MS) and for CFU counts",
    disease_state = "experimental mcr-1-positive Salmonella intestinal infection",
    dose_range = "single oral gavage of colistin 2, 4, 8 or 16 mg/kg (n = 4 per PD group)",
    regions = "China (South China Agricultural University, Guangzhou)",
    notes = paste0(
      "240 broilers in total: 200 infected broilers in the PK study (5 groups x 40, 4 per sampling time) ",
      "and the PD groups of n = 4. Bacterial burden at the start of therapy 7.11 +/- 0.23 log10 CFU/g; ",
      "untreated growth 0.59 +/- 0.11 log10 CFU/g over 24 h (Results). The Imax curve was fitted by ",
      "non-linear least squares in Phoenix WinNonlin (R^2 = 0.9173)."
    )
  )

  ini({
    # Kong 2022 Equation 2 (inhibitory effect Imax model):
    #   E = E0 - Imax * X / (IC50 + X),  X = AUC0-24h/MIC
    # E is the change in log10 CFU/g over 24 h; E0 is the untreated
    # change (growth) and Imax the maximal reduction from E0. No Hill
    # coefficient appears in the equation.
    e0 <- 0.51
    label("Change in intestinal Salmonella count over 24 h at zero exposure (log10 CFU/g)") # Kong 2022 Table 3, Colistin, 'E0 (log10CFU/lung)' = 0.51 (unit printed as per lung; the model is intestinal)
    imax <- 4.55
    label("Maximal reduction from e0 in the 24 h change of intestinal Salmonella count (log10 CFU/g)") # Kong 2022 Table 3, Colistin, 'Imax (log10CFU/lung)' = 4.55
    lic50 <- log(122.19)
    label("Log AUC0-24h/MIC producing half the maximal inhibition IC50 (h)") # Kong 2022 Table 3, Colistin, 'IC50' = 122.19

    # Measured property of the challenge strain, not an estimate.
    mic <- fixed(2)
    label("Colistin MIC against Salmonella 26FS14 (mg/L)") # Kong 2022 Table 1, 26FS14, MIC CST = 2 mg/L

    # Kong 2022 reports R^2 only, no residual SD, so it is held at zero.
    addSd <- fixed(0)
    label("Additive residual SD on the 24 h change in count; not reported (log10 CFU/g)") # Kong 2022 Figure 3A reports R^2 = 0.9173 only
  })

  model({
    ic50 <- exp(lic50)

    # Intestinal AUC0-24h/MIC index (h).
    pkpd_index <- AUC_COLISTIN_INTESTINE / mic

    # Change in log10 CFU/g ileum content over 24 h after the dose.
    Cc <- e0 - imax * pkpd_index / (ic50 + pkpd_index)
    Cc ~ add(addSd)
  })
}
