Hosoi_2026_lascufloxacin_elf_mouse <- function() {
  description <- paste(
    "Preclinical (mouse, ddY female, neutropenic). One-compartment PK model of",
    "lascufloxacin in pulmonary EPITHELIAL LINING FLUID (ELF) after subcutaneous",
    "injection, with first-order absorption from the injection site directly",
    "into the ELF compartment and first-order elimination from it, in a murine",
    "Streptococcus pneumoniae ATCC 49619 lung infection model (Hosoi 2026). The",
    "ELF concentrations (bronchoalveolar lavage corrected by the plasma-to-BALF",
    "urea ratio) were fitted on their own, with no link to plasma, separately",
    "for each single-dose level (10, 20 and 30 mg/kg) by naive-pooled",
    "nonlinear least squares in Phoenix WinNonlin; the ini() values are the",
    "arithmetic means of the three fits that the paper tabulates (Table S3).",
    "The volume and clearance are apparent. The ELF PK/PD index retained by",
    "the paper, total ELF AUC over the 24 h treatment window divided by the",
    "MIC (auc_mic; MIC 0.032 mg/L), drives a sigmoid inhibitory Imax model of",
    "the 24 h change in lung bacterial burden (dlog10cfu, log10 CFU/lung,",
    "negative = kill; Table S6). dlog10cfu is the paper's 24 h endpoint and is",
    "meant to be read at t = 24 h after the start of treatment. Companion to",
    "the plasma model Hosoi_2026_lascufloxacin_plasma_mouse. No between-animal",
    "variability or residual error was reported."
  )
  reference <- paste(
    "Hosoi A, Duan S, Shimada S, Suzuki K, Mizukami Y, Shintani R, Takahashi M,",
    "Satake N, Muraishi T, Okamoto Y, Igarashi Y, Enoki Y, Taguchi K, Matsumoto K.",
    "Three fluoroquinolones with different epithelial lining fluid penetration",
    "in a murine lung infection model: an experimental site-specific PK/PD",
    "study. Antimicrob Agents Chemother. 2026;70(8):e0037526.",
    "doi:10.1128/aac.00375-26. PMID: 42363833. PMCID: PMC13435811. PK",
    "parameters: Supplementary Table S3. Sigmoid Imax parameters:",
    "Supplementary Table S6. MIC: Results. ELF by urea dilution and model",
    "equations: Materials and Methods."
  )
  vignette <- "Hosoi_2026_fluoroquinolones_elf_mouse"
  units <- list(
    time = "h",
    dosing = "mg/kg",
    concentration = "mg/L (Celf); log10 CFU/lung (dlog10cfu)"
  )

  paper_specific_compartments <- c("auc_elf_0_24")

  covariateData <- list()

  compartmentData <- list(
    depot = list(analyte = "lascufloxacin", units = "mg/kg", specimen = "administration site", verified = TRUE),
    elf = list(analyte = "lascufloxacin", units = "mg/kg", specimen = "epithelial lining fluid", verified = TRUE),
    auc_elf_0_24 = list(
      analyte = "lascufloxacin",
      units = "mg*h/L",
      specimen = "epithelial lining fluid",
      verified = TRUE
    )
  )

  population <- list(
    species = "mouse (ddY, female, 6 weeks old)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    age_range = "5 weeks at purchase, used after a 1-week acclimation",
    sex_female_pct = 100,
    organism = "Streptococcus pneumoniae ATCC 49619; lascufloxacin MIC 0.032 mg/L by CLSI broth microdilution",
    disease_state = paste(
      "Neutropenic (cyclophosphamide 150 mg/kg IP on day -4 and 100 mg/kg on",
      "day -1) mice with S. pneumoniae lung infection (intratracheal",
      "inoculation of 20 uL, about 1e7 CFU per mouse)"
    ),
    dose_range = paste(
      "PK: single subcutaneous doses of 10, 20 and 30 mg/kg. PD: various",
      "subcutaneous regimens given from 2 to 26 h after infection (24 h",
      "treatment window), lungs harvested at 26 h"
    ),
    regions = "Keio University, Tokyo, Japan",
    notes = paste(
      "Destructive sampling: three mice per group; after blood collection at",
      "5-300 min, bronchoalveolar lavage with 3 x 0.5 mL saline. ELF",
      "concentration = BALF concentration * (plasma urea / BALF urea). The ELF",
      "index is the TOTAL ELF AUC/MIC (no unbound-fraction correction). The",
      "sigmoid Imax fit of AUC/MIC had R^2 = 0.85 (Figure 3D); T>MIC and",
      "Cmax/MIC fits were also reported (Table S6) but AUC/MIC was the ELF",
      "index most strongly correlated with the antibacterial effect, and only",
      "it is packaged."
    )
  )

  ini({
    # Arithmetic means of the three single-dose fits (Table S3, 'Mean' row);
    # per-dose estimates are given on each line.
    lka <- log(3.76)
    label("Apparent absorption rate constant from the subcutaneous site into ELF, ka (1/h)") # Table S3 ELF ka Mean = 3.76 (2.10, 1.19, 8.00 at 10, 20, 30 mg/kg)
    lcl_elf <- log(1.25)
    label("Apparent clearance from the ELF compartment, CL (L/h/kg)") # Table S3 ELF CL Mean = 1.25 (1.08, 1.35, 1.32)
    lv_elf <- log(1.63)
    label("Apparent ELF volume of distribution, Vd (L/kg)") # Table S3 ELF Vd Mean = 1.63 (1.22, 1.15, 2.53)

    mic <- fixed(0.032)
    label("Lascufloxacin MIC against S. pneumoniae ATCC 49619 (mg/L)") # Results 'MIC': 0.032 mg/L

    # Sigmoid inhibitory Imax model of the ELF AUC/MIC (Materials and
    # Methods 'PK/PD analysis'): E = E0 - Imax * X^gamma / (X^gamma + IC50^gamma).
    e0 <- 0.27
    label("Change in lung burden at zero exposure, E0; per lung (log10 CFU)") # Table S6 ELF AUC/MIC E0 = 0.27
    limax <- log(3.27)
    label("Maximum antibacterial effect, Imax; per lung (log10 CFU)") # Table S6 ELF AUC/MIC Imax = 3.27
    lic50 <- log(165.57)
    label("ELF AUC/MIC giving half the maximum effect, IC50 (h)") # Table S6 ELF AUC/MIC IC50 = 165.57
    lhill <- log(3.94)
    label("Hill coefficient of the ELF AUC/MIC effect curve (unitless)") # Table S6 ELF AUC/MIC gamma = 3.94

    propSd_Celf <- fixed(0)
    label("Proportional residual SD on Celf; not reported for the least-squares fit (fraction)") # Materials and Methods 'Pharmacokinetic analysis': nonlinear least squares, no error model reported
  })

  model({
    ka <- exp(lka)
    cl_elf <- exp(lcl_elf)
    v_elf <- exp(lv_elf)
    kel_elf <- cl_elf / v_elf

    imax <- exp(limax)
    ic50 <- exp(lic50)
    hill <- exp(lhill)

    d/dt(depot) <- -ka * depot
    d/dt(elf) <- ka * depot - kel_elf * elf

    Celf <- elf / v_elf

    # Total ELF AUC over the 24 h treatment window; constant after 24 h.
    d/dt(auc_elf_0_24) <- Celf * (t < 24)
    auc_mic <- auc_elf_0_24 / mic

    # 24 h change in lung bacterial burden (log10 CFU/lung): e0 with no drug,
    # approaching e0 - imax at saturating exposure.
    dlog10cfu <- e0 - imax * auc_mic^hill / (auc_mic^hill + ic50^hill)

    Celf ~ prop(propSd_Celf)
  })
}
