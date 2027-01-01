Kong_2022_colistin_ibg_chicken <- function() {
  description <- paste0(
    "Preclinical (broiler chicken, mcr-1-positive Salmonella Typhimurium intestinal infection). ",
    "Inhibitory Imax PK/PD-index model for the in vivo effect of a single oral dose of colistin ",
    "COMBINED WITH 32 mg/kg isopropoxy benzene guanidine (IBG) on the ileum-content Salmonella ",
    "count. The effect is the change in log10 CFU/g intestinal content over the 24 h after dosing ",
    "(positive = growth, negative = kill), and the driver is the intestinal-content colistin ",
    "AUC0-24h/MIC index with the strain 26FS14 colistin MIC in combination with IBG of 0.25 mg/L. ",
    "IBG enters only through the lowered MIC and the separately fitted parameters; its own ",
    "exposure is not modelled. Kong 2022 reports intestinal pharmacokinetics by non-compartmental ",
    "analysis only (Phoenix WinNonlin), so there is no PK model; supply AUC_COLISTIN_INTESTINE from ",
    "the paper's Table 2 or another intestinal colistin PK model. The sibling ",
    "Kong_2022_colistin_chicken is the separately fitted colistin-alone model."
  )
  reference <- paste(
    "Kong L, Lu Y, Yang L, Zhang W, Zuo B, Peng X, Qin Z, Li M, Zeng Z, Zeng D. (2022).",
    "Pharmacokinetics and Pharmacodynamics of Colistin Combined With Isopropoxy Benzene",
    "Guanidine Against mcr-1-Positive Salmonella in an Intestinal Infection Model.",
    "Frontiers in Microbiology 13:907116. doi:10.3389/fmicb.2022.907116. PMCID: PMC9163831.",
    "Model equation: Materials and Methods, 'Analysis of the PK/PD Relationship', Equation 2.",
    "Parameter estimates: Table 3 (Colistin/IBG column). MIC: Table 1 (strain 26FS14,",
    "colistin in combination).",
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
        "contents of infected broilers (4 per time point). The combination arm was sampled ",
        "only at 4 mg/kg colistin + 32 mg/kg IBG (Table 2: 48.46 mg*h/L); the paper found no ",
        "significant PK difference from colistin alone (Results), and the Figure 3B x-axis ",
        "places the 2, 8 and 16 mg/kg combination groups at the colistin-alone AUCs (31.58, ",
        "191.81, 505.29 mg*h/L) divided by 0.25 mg/L. Divided inside model() by the strain MIC ",
        "(mg/L) to form the AUC0-24h/MIC index (h) of Table 3 and Figure 3B. Set to 0 for the ",
        "untreated control so the prediction reduces to e0."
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
    organism = "Salmonella Typhimurium 26FS14 (mcr-1-positive, chicken clinical isolate); colistin MIC 0.25 mg/L in combination with IBG, 2 mg/L alone (Table 1)",
    system = "Oral-gavage intestinal infection with 1 mL of 10^9-10^10 CFU/mL; ileum content sampled for colistin (LC-MS/MS) and for CFU counts",
    disease_state = "experimental mcr-1-positive Salmonella intestinal infection",
    dose_range = "single oral gavage of colistin 2, 4, 8 or 16 mg/kg, each combined with 32 mg/kg IBG (n = 4 per PD group)",
    co_medication = "isopropoxy benzene guanidine (IBG) 32 mg/kg orally with the colistin dose",
    regions = "China (South China Agricultural University, Guangzhou)",
    notes = paste0(
      "240 broilers in total: 200 infected broilers in the PK study (5 groups x 40, 4 per sampling time) ",
      "and the PD groups of n = 4. Bacterial burden at the start of therapy 7.11 +/- 0.23 log10 CFU/g; ",
      "untreated growth 0.59 +/- 0.11 log10 CFU/g over 24 h (Results). The Imax curve was fitted by ",
      "non-linear least squares in Phoenix WinNonlin (R^2 = 0.9085)."
    )
  )

  ini({
    # Kong 2022 Equation 2 (inhibitory effect Imax model):
    #   E = E0 - Imax * X / (IC50 + X),  X = AUC0-24h/MIC
    # E is the change in log10 CFU/g over 24 h; E0 is the untreated
    # change (growth) and Imax the maximal reduction from E0. No Hill
    # coefficient appears in the equation.
    e0 <- 0.41
    label("Change in intestinal Salmonella count over 24 h at zero exposure (log10 CFU/g)") # Kong 2022 Table 3, Colistin/IBG, 'E0 (log10CFU/lung)' = 0.41 (unit printed as per lung; the model is intestinal)
    imax <- 5.85
    label("Maximal reduction from e0 in the 24 h change of intestinal Salmonella count (log10 CFU/g)") # Kong 2022 Table 3, Colistin/IBG, 'Imax (log10CFU/lung)' = 5.85
    lic50 <- log(619.45)
    label("Log AUC0-24h/MIC producing half the maximal inhibition IC50 (h)") # Kong 2022 Table 3, Colistin/IBG, 'IC50' = 619.45

    # Measured property of the challenge strain, not an estimate.
    mic <- fixed(0.25)
    label("Colistin MIC against Salmonella 26FS14 in combination with IBG (mg/L)") # Kong 2022 Table 1, 26FS14, MIC 'CST (in combination)' = 0.25 mg/L

    # Kong 2022 reports R^2 only, no residual SD, so it is held at zero.
    addSd <- fixed(0)
    label("Additive residual SD on the 24 h change in count; not reported (log10 CFU/g)") # Kong 2022 Figure 3B reports R^2 = 0.9085 only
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
