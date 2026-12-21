Jeong_2024_amoxicillin_dog_pkpd_b8 <- function() {
  description <- paste0(
    "Preclinical (beagle dog). Ex vivo inhibitory sigmoid Emax PK/PD-integration model for the ",
    "antibacterial effect of amoxicillin (AMX) against Staphylococcus pseudintermedius canine ",
    "clinical isolate B-8 (urine; MIC = 16 ug/mL) incubated for 24 h in plasma collected from ",
    "healthy beagle dogs after a single 15 mg/kg subcutaneous injection of a long-acting ",
    "amoxicillin trihydrate formulation. E is the SIGNED change in log10 CFU/mL over the 24 h ",
    "incubation (positive = net growth, negative = net kill) and AUC24h/MIC (h) is formed as ",
    "AUC_AMOXICILLIN / mic, where AUC_AMOXICILLIN = 24 h * C_plasma (total plasma amoxicillin). ",
    "Jeong 2024 Section 2.12 prints the equation as Log Reduction = E0 + Emax*(AUC/MIC^n) / ",
    "(EC50^n + (AUC/MIC^n)) and omits E0 from the text, tables, supplement, and figure ",
    "annotations. With Table 3 Emax = -1.3 log10 CFU/mL and observed drug-free control growth ",
    "near +5.0 log10 CFU/mL, the literal additive form reaches a floor of +3.7 log10 CFU/mL and ",
    "can never achieve even the bacteriostatic target (E = 0) reported in Table 3 (6.6 +/- 1.3 h). ",
    "The packaged model uses the inhibitory asymptote form supported by Table 3 and Figure 4: ",
    "E = e0 - (e0 - emax) * aucmic^hill / (ec50^hill + aucmic^hill), with Table 3 Emax = -1.3 ",
    "log10 CFU/mL, EC50 = 4.6 h, Hill N = 6.6, and e0 = 4.97 log10 CFU/mL digitised from the ",
    "observed Figure 4 drug-free control point at AUC24h/MIC = 0 (non-paper-derived fixed ",
    "observed control, not a fitted estimate). Because Emax = -1.3 log10 CFU/mL is above -3, ",
    "only the bacteriostatic target (E = 0) exists (bactericidal and eradication targets are ",
    "undetermined, matching Table 3). The bacterial density bact (CFU/mL) is integrated as ",
    "d/dt(bact) = ln(10) * (effect / 24) * bact so that log10(bact) changes by exactly effect ",
    "across each 24 h window. There is no PK component: Jeong 2024 analysed plasma ",
    "concentrations non-compartmentally only (Monolix 2023R1 NCA, Table 2) and published no ",
    "structural PK model, so exposure enters as AUC_AMOXICILLIN. No between-subject variance or ",
    "residual error magnitude was estimated (Table 3 +/- values are SDs across dogs), so there ",
    "are no etas and addSd is held at 0 for typical-value simulation."
  )
  reference <- paste(
    "Jeong J-S, Kim J-W, Kim J-H, Kim C-Y, Chung E-H, Boo S-Y, Lee S-H, Ko J-W, Kim T-W. (2024).",
    "Pharmacokinetics and Pharmacodynamics Evaluation of Amoxicillin Against",
    "Staphylococcus pseudintermedius in Dogs.",
    "Pathogens 13(12):1121.",
    "doi:10.3390/pathogens13121121. PMID: 39770380. PMCID: PMC11679838.",
    "Section 2.12, Section 3.5, Table 1, Table 3, Table S1, and Figure 4 (isolate B-8).",
    sep = " "
  )
  vignette <- "Jeong_2024_amoxicillin"
  units <- list(
    time = "h",
    dosing = "h*ug/mL (amoxicillin ex vivo AUC over a 24 h window in dog plasma, supplied as a covariate)",
    concentration = "log10 CFU/mL (observation)"
  )

  depends <- c("AUC_AMOXICILLIN")
  paper_specific_compartments <- c("bact")

  compartmentData <- list(
    bact = list(
      analyte = "Staphylococcus pseudintermedius clinical isolate B-8 (ex vivo, in dog plasma)",
      units = "CFU/mL",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list(
    AUC_AMOXICILLIN = list(
      description = "Amoxicillin total plasma area under the concentration-time curve over the 24 h ex vivo incubation window (AUC24h = 24 h * C_plasma)",
      units = "h*ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Jeong 2024 Section 2.12 defines the sigmoid Emax driver as the ex vivo AUC24h/MIC ratio ",
        "(h). Each plasma sample collected 0-30 h after a single 15 mg/kg SC injection holds one ",
        "static total amoxicillin concentration C for the 24 h incubation, so AUC24h = 24 * C. ",
        "The rightmost Figure 4 coordinates across all four strains (~940, ~470, ~14.7, and ~3.7 h) ",
        "scale in exact inverse proportion to the Table 1 MICs (0.25, 0.5, 16, and 64 ug/mL). Set ",
        "to 0 for drug-free control plasma (0 h sample) so the sigmoid term vanishes and the ",
        "predicted 24 h change reduces to e0."
      ),
      source_name = "AUC24h (numerator of AUC24h/MIC, Jeong 2024 Section 2.12, Table 3, Figure 4)"
    )
  )

  population <- list(
    species = "dog (beagle, healthy male; ex vivo plasma)",
    n_subjects = 5L,
    n_studies = 1L,
    age_range = "10 months",
    weight_range = "8-10 kg",
    sex_female_pct = 0,
    disease_state = "Healthy male beagle dogs (plasma donors); ex vivo challenge with canine clinical urine isolate B-8",
    dose_range = "Single 15 mg/kg subcutaneous injection of long-acting amoxicillin trihydrate (150 mg/mL, Samyang Anypharm Co.)",
    regions = "Republic of Korea (KULF Inc., Namyangju; Chungnam National University Animal Hospital, Daejeon)",
    organism = "Staphylococcus pseudintermedius clinical isolate B-8 (CNUAH-23-SI-017, urine of a 12-year-old spayed female Jindo dog with hepatocellular carcinoma, Table S1); MIC = 16 ug/mL, MBC = 64 ug/mL, MPC not determined (Table 1)",
    notes = paste0(
      "PK study (Section 2.7, Table 2; Monolix 2023R1 NCA, mean +/- SD, n = 5): T1/2 = 7.1 +/- 2.1 h, ",
      "Tmax = 2.0 (range 0.5-2.0) h, Cmax = 4309.3 +/- 2161.1 ng/mL, AUClast = 37,802.1 +/- 14,719.8 h*ng/mL, ",
      "AUCINF = 39,782.0 +/- 13,645.2 h*ng/mL, MRTlast = 7.6 +/- 1.3 h, Vd/F = 4558.7 +/- 2726.6 mL/kg, ",
      "Cl/F = 414.8 +/- 144.0 mL/h/kg, Kel = 0.1 +/- 0.0 1/h; plasma protein binding = 30% (fu = 0.70, ",
      "Section 3.5). Ex vivo time-kill assay (Section 2.11): 1 x 10^6 CFU/mL bacterial suspension mixed 1:1 ",
      "with dog plasma collected at 0, 0.25, 0.5, 1, 2, 4, 6, 8, 10, 12, 24, and 30 h (final starting density ",
      "5 x 10^5 CFU/mL), incubated 24 h at 37 C (LOD = 10 CFU/mL, repeated twice per strain). Three strains ",
      "had fitted sigmoid Emax models in Table 3, packaged separately as ",
      "Jeong_2024_amoxicillin_dog_pkpd_kctc3344, Jeong_2024_amoxicillin_dog_pkpd_b2, and ",
      "Jeong_2024_amoxicillin_dog_pkpd_b8 (strain B-7, MIC = 64 ug/mL, could not be fitted), all sharing ",
      "the vignette Jeong_2024_amoxicillin."
    )
  )

  ini({
    # =============================================================
    # Jeong 2024 Table 3 & Figure 4 -- clinical isolate B-8
    # =============================================================
    # Section 2.12 prints Log Reduction = E0 + Emax*(AUC/MIC^n)/(EC50^n + (AUC/MIC^n))
    # and omits E0 everywhere on disk. Table 3's negative Emax (-1.3) and target
    # (E = 0 at 6.6 +/- 1.3 h) and Figure 4's plateau (~ -1 to -2) support the
    # inhibitory asymptote form: E = e0 - (e0 - emax) * aucmic^hill / (ec50^hill + aucmic^hill).
    #
    # Non-paper-derived observed control: digitised by the maintainers from Figure 4
    # (B-8 panel, observed drug-free control point at AUC24h/MIC = 0); not a fitted
    # parameter estimate.
    e0 <- fixed(4.97)
    label("Change in S. pseudintermedius B-8 count over 24 h in drug-free dog plasma; digitised from Figure 4 (log10 CFU/mL)") # Digitised observed drug-free control from Figure 4 B-8 panel at AUC24h/MIC = 0 (unreported in text/tables/supplement)
    emax <- -1.3
    label("Maximal change in S. pseudintermedius B-8 count over 24 h; negative = reduction (log10 CFU/mL)") # Jeong 2024 Table 3, B-8, row 'Emax (log10 CFU/mL)' = -1.3 +/- 1.1
    lec50 <- log(4.6)
    label("AUC24h/MIC producing half the maximal effect EC50 for B-8 (h)") # Jeong 2024 Table 3, B-8, row 'EC50' = 4.6 +/- 2.6 h (Table 3 misprints units as log10 CFU/mL; footnote defines AUC24h/MIC ratio)
    hill <- 6.6
    label("Hill coefficient N, steepness of the AUC24h/MIC effect curve for B-8 (unitless)") # Jeong 2024 Table 3, B-8, row 'N' = 6.6 +/- 2.5 (bare natural scale per maintainers' hill convention)

    # Measured property of the challenge strain, not an estimated parameter.
    mic <- fixed(16)
    label("Amoxicillin MIC against S. pseudintermedius B-8 (ug/mL)") # Jeong 2024 Table 1, B-8, row 'MICs (ug/mL)' = 16

    # Experimental design input, not an estimated parameter.
    log10_cfu0 <- fixed(log10(5e5))
    label("Starting bacterial density in the ex vivo plasma incubation (log10 CFU/mL)") # Jeong 2024 Section 2.11: 1 x 10^6 CFU/mL culture mixed 1:1 with dog plasma -> 5 x 10^5 CFU/mL (log10 = 5.699)

    # No residual SD is reported in Jeong 2024.
    addSd <- fixed(0)
    label("Additive residual SD on log10 CFU/mL; 0, not reported in Jeong 2024 (log10 CFU/mL)") # Jeong 2024 reports no residual error SD
  })

  model({
    ec50 <- exp(lec50)

    # PK/PD index AUC24h/MIC (h)
    aucmic <- AUC_AMOXICILLIN / mic

    # Inhibitory sigmoid Emax model (asymptote form supported by Table 3 and Figure 4):
    # signed 24 h change in log10 CFU/mL, e0 at zero exposure and emax at saturation.
    effect <- e0 - (e0 - emax) * aucmic^hill / (ec50^hill + aucmic^hill)

    # Spread the 24 h change uniformly so log10(bact) moves by exactly
    # `effect` over each 24 h window:
    #   d(log10 N)/dt = effect / 24  =>  dN/dt = ln(10) * (effect / 24) * N
    d/dt(bact) <- log(10) * (effect / 24) * bact
    bact(0) <- 10^log10_cfu0

    # log10 CFU/mL with a 1 CFU/mL floor so the log stays finite.
    log_cfu <- log10(bact + 1)
    log_cfu ~ add(addSd)
  })
}
