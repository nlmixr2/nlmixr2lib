Krishnan_2011_ribavirin_anemia_qsp <- function() {
  description <- paste(
    "QSP. Age-structured population-balance model of ribavirin-induced hemolytic",
    "anemia in hepatitis C patients on pegylated-interferon + ribavirin combination",
    "therapy (Krishnan & Dixit 2011). Intracellular ribavirin phosphorylated analogs",
    "(RXP) accumulate in red blood cells and raise the cohort-specific death rate;",
    "bone-marrow production responds through an erythropoietin-like negative feedback.",
    "The governing von-Foerster PDE (Eqs. 1-3) is solved by the method of",
    "characteristics (Eq. 4): the RBC population is discretized into daily birth",
    "cohorts (rbc1 = the pre-existing pool at therapy onset; rbc2..rbc29 = cells born",
    "on successive days), each carrying its own RXP concentration (rxp1..rxp29).",
    "Hemoglobin Hb is the sum of the cohort contributions (g/dL); Cavg is the",
    "population-average intracellular ribavirin (uM). Deterministic structural model",
    "(no fitted random effects); valid for up to 28 days of continuous therapy.",
    sep = " "
  )
  reference <- paste(
    "Krishnan SR, Dixit NM. Ribavirin-induced anemia in hepatitis C virus patients",
    "undergoing combination therapy. PLoS Comput Biol. 2011;7(2):e1001072.",
    "doi:10.1371/journal.pcbi.1001072. Equations from the Methods and Text S1-S5;",
    "parameter values from Table 1; the authors' MATLAB method-of-characteristics",
    "program (Text S5, supplement 9) is the as-run reference for the discretization.",
    sep = " "
  )
  vignette <- "Krishnan_2011_ribavirin_anemia"

  units <- list(
    time = "day",
    dosing = "not applicable (continuous oral ribavirin represented by the plasma steady-state profile Cp(t))",
    concentration = "intracellular ribavirin (RXP) in uM; hemoglobin Hb in g/dL"
  )

  population <- list(
    n_subjects = 7,
    n_studies = 1,
    disease_state = "Chronic hepatitis C virus infection on pegylated-interferon alfa + ribavirin combination therapy",
    dose_range = "Ribavirin given twice daily orally; the model represents exposure by the steady-state plasma concentration rbvSs (7.5 uM for the fitted group)",
    regions = "Japan",
    notes = paste(
      "Structural parameters kp, kd, c50 and gammaD were estimated (NLINFIT, MATLAB)",
      "by fitting Hb and Cavg time courses in 7 Japanese patients whose intracellular",
      "ribavirin stayed < 1000 uM (Hirakawa 2008 / ref 47; Fig. 5A). The remaining",
      "parameters were fixed from independent data (Table 1). The paper represents",
      "inter-patient variability by Monte-Carlo sampling of kp, kd, c50 and gammaD",
      "from Gaussian distributions whose SDs equal the 95% confidence half-widths of",
      "the fit (Figs. 4 and 5C-D); the packaged model is the typical-value structure",
      "and the vignette reproduces that Monte-Carlo variability in base R.",
      sep = " "
    )
  )

  compartmentData <- list(
    rbc1 = list(analyte = "hemoglobin", units = "g/dL", specimen = "whole blood", verified = TRUE),
    rbc2 = list(analyte = "hemoglobin", units = "g/dL", specimen = "whole blood", verified = TRUE),
    rbc3 = list(analyte = "hemoglobin", units = "g/dL", specimen = "whole blood", verified = TRUE),
    rbc4 = list(analyte = "hemoglobin", units = "g/dL", specimen = "whole blood", verified = TRUE),
    rbc5 = list(analyte = "hemoglobin", units = "g/dL", specimen = "whole blood", verified = TRUE),
    rbc6 = list(analyte = "hemoglobin", units = "g/dL", specimen = "whole blood", verified = TRUE),
    rbc7 = list(analyte = "hemoglobin", units = "g/dL", specimen = "whole blood", verified = TRUE),
    rbc8 = list(analyte = "hemoglobin", units = "g/dL", specimen = "whole blood", verified = TRUE),
    rbc9 = list(analyte = "hemoglobin", units = "g/dL", specimen = "whole blood", verified = TRUE),
    rbc10 = list(analyte = "hemoglobin", units = "g/dL", specimen = "whole blood", verified = TRUE),
    rbc11 = list(analyte = "hemoglobin", units = "g/dL", specimen = "whole blood", verified = TRUE),
    rbc12 = list(analyte = "hemoglobin", units = "g/dL", specimen = "whole blood", verified = TRUE),
    rbc13 = list(analyte = "hemoglobin", units = "g/dL", specimen = "whole blood", verified = TRUE),
    rbc14 = list(analyte = "hemoglobin", units = "g/dL", specimen = "whole blood", verified = TRUE),
    rbc15 = list(analyte = "hemoglobin", units = "g/dL", specimen = "whole blood", verified = TRUE),
    rbc16 = list(analyte = "hemoglobin", units = "g/dL", specimen = "whole blood", verified = TRUE),
    rbc17 = list(analyte = "hemoglobin", units = "g/dL", specimen = "whole blood", verified = TRUE),
    rbc18 = list(analyte = "hemoglobin", units = "g/dL", specimen = "whole blood", verified = TRUE),
    rbc19 = list(analyte = "hemoglobin", units = "g/dL", specimen = "whole blood", verified = TRUE),
    rbc20 = list(analyte = "hemoglobin", units = "g/dL", specimen = "whole blood", verified = TRUE),
    rbc21 = list(analyte = "hemoglobin", units = "g/dL", specimen = "whole blood", verified = TRUE),
    rbc22 = list(analyte = "hemoglobin", units = "g/dL", specimen = "whole blood", verified = TRUE),
    rbc23 = list(analyte = "hemoglobin", units = "g/dL", specimen = "whole blood", verified = TRUE),
    rbc24 = list(analyte = "hemoglobin", units = "g/dL", specimen = "whole blood", verified = TRUE),
    rbc25 = list(analyte = "hemoglobin", units = "g/dL", specimen = "whole blood", verified = TRUE),
    rbc26 = list(analyte = "hemoglobin", units = "g/dL", specimen = "whole blood", verified = TRUE),
    rbc27 = list(analyte = "hemoglobin", units = "g/dL", specimen = "whole blood", verified = TRUE),
    rbc28 = list(analyte = "hemoglobin", units = "g/dL", specimen = "whole blood", verified = TRUE),
    rbc29 = list(analyte = "hemoglobin", units = "g/dL", specimen = "whole blood", verified = TRUE),
    rxp1 = list(
      analyte = "ribavirin phosphorylated analogs (RXP)",
      units = "uM",
      specimen = "blood cell",
      verified = TRUE
    ),
    rxp2 = list(
      analyte = "ribavirin phosphorylated analogs (RXP)",
      units = "uM",
      specimen = "blood cell",
      verified = TRUE
    ),
    rxp3 = list(
      analyte = "ribavirin phosphorylated analogs (RXP)",
      units = "uM",
      specimen = "blood cell",
      verified = TRUE
    ),
    rxp4 = list(
      analyte = "ribavirin phosphorylated analogs (RXP)",
      units = "uM",
      specimen = "blood cell",
      verified = TRUE
    ),
    rxp5 = list(
      analyte = "ribavirin phosphorylated analogs (RXP)",
      units = "uM",
      specimen = "blood cell",
      verified = TRUE
    ),
    rxp6 = list(
      analyte = "ribavirin phosphorylated analogs (RXP)",
      units = "uM",
      specimen = "blood cell",
      verified = TRUE
    ),
    rxp7 = list(
      analyte = "ribavirin phosphorylated analogs (RXP)",
      units = "uM",
      specimen = "blood cell",
      verified = TRUE
    ),
    rxp8 = list(
      analyte = "ribavirin phosphorylated analogs (RXP)",
      units = "uM",
      specimen = "blood cell",
      verified = TRUE
    ),
    rxp9 = list(
      analyte = "ribavirin phosphorylated analogs (RXP)",
      units = "uM",
      specimen = "blood cell",
      verified = TRUE
    ),
    rxp10 = list(
      analyte = "ribavirin phosphorylated analogs (RXP)",
      units = "uM",
      specimen = "blood cell",
      verified = TRUE
    ),
    rxp11 = list(
      analyte = "ribavirin phosphorylated analogs (RXP)",
      units = "uM",
      specimen = "blood cell",
      verified = TRUE
    ),
    rxp12 = list(
      analyte = "ribavirin phosphorylated analogs (RXP)",
      units = "uM",
      specimen = "blood cell",
      verified = TRUE
    ),
    rxp13 = list(
      analyte = "ribavirin phosphorylated analogs (RXP)",
      units = "uM",
      specimen = "blood cell",
      verified = TRUE
    ),
    rxp14 = list(
      analyte = "ribavirin phosphorylated analogs (RXP)",
      units = "uM",
      specimen = "blood cell",
      verified = TRUE
    ),
    rxp15 = list(
      analyte = "ribavirin phosphorylated analogs (RXP)",
      units = "uM",
      specimen = "blood cell",
      verified = TRUE
    ),
    rxp16 = list(
      analyte = "ribavirin phosphorylated analogs (RXP)",
      units = "uM",
      specimen = "blood cell",
      verified = TRUE
    ),
    rxp17 = list(
      analyte = "ribavirin phosphorylated analogs (RXP)",
      units = "uM",
      specimen = "blood cell",
      verified = TRUE
    ),
    rxp18 = list(
      analyte = "ribavirin phosphorylated analogs (RXP)",
      units = "uM",
      specimen = "blood cell",
      verified = TRUE
    ),
    rxp19 = list(
      analyte = "ribavirin phosphorylated analogs (RXP)",
      units = "uM",
      specimen = "blood cell",
      verified = TRUE
    ),
    rxp20 = list(
      analyte = "ribavirin phosphorylated analogs (RXP)",
      units = "uM",
      specimen = "blood cell",
      verified = TRUE
    ),
    rxp21 = list(
      analyte = "ribavirin phosphorylated analogs (RXP)",
      units = "uM",
      specimen = "blood cell",
      verified = TRUE
    ),
    rxp22 = list(
      analyte = "ribavirin phosphorylated analogs (RXP)",
      units = "uM",
      specimen = "blood cell",
      verified = TRUE
    ),
    rxp23 = list(
      analyte = "ribavirin phosphorylated analogs (RXP)",
      units = "uM",
      specimen = "blood cell",
      verified = TRUE
    ),
    rxp24 = list(
      analyte = "ribavirin phosphorylated analogs (RXP)",
      units = "uM",
      specimen = "blood cell",
      verified = TRUE
    ),
    rxp25 = list(
      analyte = "ribavirin phosphorylated analogs (RXP)",
      units = "uM",
      specimen = "blood cell",
      verified = TRUE
    ),
    rxp26 = list(
      analyte = "ribavirin phosphorylated analogs (RXP)",
      units = "uM",
      specimen = "blood cell",
      verified = TRUE
    ),
    rxp27 = list(
      analyte = "ribavirin phosphorylated analogs (RXP)",
      units = "uM",
      specimen = "blood cell",
      verified = TRUE
    ),
    rxp28 = list(
      analyte = "ribavirin phosphorylated analogs (RXP)",
      units = "uM",
      specimen = "blood cell",
      verified = TRUE
    ),
    rxp29 = list(
      analyte = "ribavirin phosphorylated analogs (RXP)",
      units = "uM",
      specimen = "blood cell",
      verified = TRUE
    )
  )

  paper_specific_compartments <- c(
    "rbc1",
    "rbc2",
    "rbc3",
    "rbc4",
    "rbc5",
    "rbc6",
    "rbc7",
    "rbc8",
    "rbc9",
    "rbc10",
    "rbc11",
    "rbc12",
    "rbc13",
    "rbc14",
    "rbc15",
    "rbc16",
    "rbc17",
    "rbc18",
    "rbc19",
    "rbc20",
    "rbc21",
    "rbc22",
    "rbc23",
    "rbc24",
    "rbc25",
    "rbc26",
    "rbc27",
    "rbc28",
    "rbc29",
    "rxp1",
    "rxp2",
    "rxp3",
    "rxp4",
    "rxp5",
    "rxp6",
    "rxp7",
    "rxp8",
    "rxp9",
    "rxp10",
    "rxp11",
    "rxp12",
    "rxp13",
    "rxp14",
    "rxp15",
    "rxp16",
    "rxp17",
    "rxp18",
    "rxp19",
    "rxp20",
    "rxp21",
    "rxp22",
    "rxp23",
    "rxp24",
    "rxp25",
    "rxp26",
    "rxp27",
    "rxp28",
    "rxp29"
  )

  paper_specific_parameters <- c("k_phosphorylation_ribavirin", "conc_doubling_kdeath_rbc", "rbvSs", "prodMax")

  ini({
    # Estimated by fitting Hb and Cavg in the 7 patients with intracellular
    # ribavirin < 1000 uM (Krishnan 2011 Table 1 / Fig. 5A; 95% CI in comments).
    k_phosphorylation_ribavirin     <- 65;  label("Intracellular ribavirin phosphorylation rate (1/day)")          # Table 1 kp 65 (47-84)
    kel_ribavirin_phosphate     <- 0.5; label("Loss rate of ribavirin phosphorylated analogs in RBCs (1/day)") # Table 1 kd 0.5 (0.3-0.7)
    conc_doubling_kdeath_rbc    <- 408; label("RXP concentration at which the RBC death rate doubles (uM)")     # Table 1 C50 408 (189-628)
    pow_drug_effect <- 1;   label("Hill coefficient of the RBC death-rate dependence on RXP (unitless)") # Table 1 gamma 1 (0.2-1.8)

    # Fixed from independent data (Krishnan 2011 Table 1). rbvSs/bProd/prodMax are
    # the paper symbols Rss/b/Pmax, renamed to avoid canonical-register collisions.
    rbvSs   <- fixed(7.5);     label("Steady-state plasma ribavirin concentration (uM)")               # Table 1 Rss 7.5 uM (ref 47)
    time_constant_accumulation_ribavirin      <- fixed(5.4);     label("Timescale of ribavirin accumulation in plasma (day)")            # Table 1 ta 5.4 d (refs 6, 38)
    kdeath_rbc      <- fixed(0.00833); label("Baseline RBC death rate without ribavirin (1/day)")              # Table 1 D0 8.3e-3 /d = 1/120 d lifespan (refs 49, 66)
    hill_production_rbc   <- fixed(7);       label("Hill coefficient of the RBC-production negative feedback (unitless)") # Table 1 b 7 (ref 59)
    prodMax <- fixed(0.501);   label("Maximum RBC production rate in hemoglobin units (g/dL/day)")      # Table 1 Pmax 8.4e12 cells/d; supplement 9 nondim 0.0334 x 15 g/dL = 0.501
    rbase_hb     <- fixed(14.4);    label("Baseline (pretreatment) hemoglobin (g/dL)")                       # Table 1 Hb0 14.4 g/dL (ref 47)
  })

  model({
    # Plasma ribavirin rises to its steady-state asymptote rbvSs with timescale
    # ta (rapid RBC-plasma equilibration means intracellular free ribavirin = Cp).
    Cp <- rbvSs * (1 - exp(-t / time_constant_accumulation_ribavirin))

    # Total hemoglobin = sum of the surviving birth-cohort contributions.
    Hb <- rbc1 + rbc2 + rbc3 + rbc4 + rbc5 + rbc6 + rbc7 + rbc8 + rbc9 + rbc10 + rbc11 + rbc12 + rbc13 + rbc14 + rbc15 + rbc16 + rbc17 + rbc18 + rbc19 + rbc20 + rbc21 + rbc22 + rbc23 + rbc24 + rbc25 + rbc26 + rbc27 + rbc28 + rbc29

    # Negative-feedback RBC production (Eq. 3). N50 is fixed by the pretreatment
    # steady state P = D0 * Hb0 (same closed form as supplement 9: theta =
    # N0 * (prodMax/(D0*N0) - 1)^(-1/bProd), here in hemoglobin units).
    N50 <- rbase_hb * (prodMax / (kdeath_rbc * rbase_hb) - 1)^(-1 / hill_production_rbc)
    Prod <- prodMax * N50^hill_production_rbc / (Hb^hill_production_rbc + N50^hill_production_rbc)

    # cohort 1 -- pre-existing RBC pool present at therapy onset (t = 0)
    Ddeath1 <- kdeath_rbc * (1 + (rxp1 / conc_doubling_kdeath_rbc)^pow_drug_effect)
    d/dt(rbc1) <- -Ddeath1 * rbc1
    d/dt(rxp1) <- k_phosphorylation_ribavirin * Cp - kel_ribavirin_phosphate * rxp1
    # cohort 2 -- RBCs produced during day 0-1
    Ddeath2 <- kdeath_rbc * (1 + (rxp2 / conc_doubling_kdeath_rbc)^pow_drug_effect)
    d/dt(rbc2) <- -Ddeath2 * rbc2 * (t >= 0) + Prod * (t >= 0 & t < 1)
    d/dt(rxp2) <- (k_phosphorylation_ribavirin * Cp - kel_ribavirin_phosphate * rxp2) * (t >= 0.5)
    # cohort 3 -- RBCs produced during day 1-2
    Ddeath3 <- kdeath_rbc * (1 + (rxp3 / conc_doubling_kdeath_rbc)^pow_drug_effect)
    d/dt(rbc3) <- -Ddeath3 * rbc3 * (t >= 1) + Prod * (t >= 1 & t < 2)
    d/dt(rxp3) <- (k_phosphorylation_ribavirin * Cp - kel_ribavirin_phosphate * rxp3) * (t >= 1.5)
    # cohort 4 -- RBCs produced during day 2-3
    Ddeath4 <- kdeath_rbc * (1 + (rxp4 / conc_doubling_kdeath_rbc)^pow_drug_effect)
    d/dt(rbc4) <- -Ddeath4 * rbc4 * (t >= 2) + Prod * (t >= 2 & t < 3)
    d/dt(rxp4) <- (k_phosphorylation_ribavirin * Cp - kel_ribavirin_phosphate * rxp4) * (t >= 2.5)
    # cohort 5 -- RBCs produced during day 3-4
    Ddeath5 <- kdeath_rbc * (1 + (rxp5 / conc_doubling_kdeath_rbc)^pow_drug_effect)
    d/dt(rbc5) <- -Ddeath5 * rbc5 * (t >= 3) + Prod * (t >= 3 & t < 4)
    d/dt(rxp5) <- (k_phosphorylation_ribavirin * Cp - kel_ribavirin_phosphate * rxp5) * (t >= 3.5)
    # cohort 6 -- RBCs produced during day 4-5
    Ddeath6 <- kdeath_rbc * (1 + (rxp6 / conc_doubling_kdeath_rbc)^pow_drug_effect)
    d/dt(rbc6) <- -Ddeath6 * rbc6 * (t >= 4) + Prod * (t >= 4 & t < 5)
    d/dt(rxp6) <- (k_phosphorylation_ribavirin * Cp - kel_ribavirin_phosphate * rxp6) * (t >= 4.5)
    # cohort 7 -- RBCs produced during day 5-6
    Ddeath7 <- kdeath_rbc * (1 + (rxp7 / conc_doubling_kdeath_rbc)^pow_drug_effect)
    d/dt(rbc7) <- -Ddeath7 * rbc7 * (t >= 5) + Prod * (t >= 5 & t < 6)
    d/dt(rxp7) <- (k_phosphorylation_ribavirin * Cp - kel_ribavirin_phosphate * rxp7) * (t >= 5.5)
    # cohort 8 -- RBCs produced during day 6-7
    Ddeath8 <- kdeath_rbc * (1 + (rxp8 / conc_doubling_kdeath_rbc)^pow_drug_effect)
    d/dt(rbc8) <- -Ddeath8 * rbc8 * (t >= 6) + Prod * (t >= 6 & t < 7)
    d/dt(rxp8) <- (k_phosphorylation_ribavirin * Cp - kel_ribavirin_phosphate * rxp8) * (t >= 6.5)
    # cohort 9 -- RBCs produced during day 7-8
    Ddeath9 <- kdeath_rbc * (1 + (rxp9 / conc_doubling_kdeath_rbc)^pow_drug_effect)
    d/dt(rbc9) <- -Ddeath9 * rbc9 * (t >= 7) + Prod * (t >= 7 & t < 8)
    d/dt(rxp9) <- (k_phosphorylation_ribavirin * Cp - kel_ribavirin_phosphate * rxp9) * (t >= 7.5)
    # cohort 10 -- RBCs produced during day 8-9
    Ddeath10 <- kdeath_rbc * (1 + (rxp10 / conc_doubling_kdeath_rbc)^pow_drug_effect)
    d/dt(rbc10) <- -Ddeath10 * rbc10 * (t >= 8) + Prod * (t >= 8 & t < 9)
    d/dt(rxp10) <- (k_phosphorylation_ribavirin * Cp - kel_ribavirin_phosphate * rxp10) * (t >= 8.5)
    # cohort 11 -- RBCs produced during day 9-10
    Ddeath11 <- kdeath_rbc * (1 + (rxp11 / conc_doubling_kdeath_rbc)^pow_drug_effect)
    d/dt(rbc11) <- -Ddeath11 * rbc11 * (t >= 9) + Prod * (t >= 9 & t < 10)
    d/dt(rxp11) <- (k_phosphorylation_ribavirin * Cp - kel_ribavirin_phosphate * rxp11) * (t >= 9.5)
    # cohort 12 -- RBCs produced during day 10-11
    Ddeath12 <- kdeath_rbc * (1 + (rxp12 / conc_doubling_kdeath_rbc)^pow_drug_effect)
    d/dt(rbc12) <- -Ddeath12 * rbc12 * (t >= 10) + Prod * (t >= 10 & t < 11)
    d/dt(rxp12) <- (k_phosphorylation_ribavirin * Cp - kel_ribavirin_phosphate * rxp12) * (t >= 10.5)
    # cohort 13 -- RBCs produced during day 11-12
    Ddeath13 <- kdeath_rbc * (1 + (rxp13 / conc_doubling_kdeath_rbc)^pow_drug_effect)
    d/dt(rbc13) <- -Ddeath13 * rbc13 * (t >= 11) + Prod * (t >= 11 & t < 12)
    d/dt(rxp13) <- (k_phosphorylation_ribavirin * Cp - kel_ribavirin_phosphate * rxp13) * (t >= 11.5)
    # cohort 14 -- RBCs produced during day 12-13
    Ddeath14 <- kdeath_rbc * (1 + (rxp14 / conc_doubling_kdeath_rbc)^pow_drug_effect)
    d/dt(rbc14) <- -Ddeath14 * rbc14 * (t >= 12) + Prod * (t >= 12 & t < 13)
    d/dt(rxp14) <- (k_phosphorylation_ribavirin * Cp - kel_ribavirin_phosphate * rxp14) * (t >= 12.5)
    # cohort 15 -- RBCs produced during day 13-14
    Ddeath15 <- kdeath_rbc * (1 + (rxp15 / conc_doubling_kdeath_rbc)^pow_drug_effect)
    d/dt(rbc15) <- -Ddeath15 * rbc15 * (t >= 13) + Prod * (t >= 13 & t < 14)
    d/dt(rxp15) <- (k_phosphorylation_ribavirin * Cp - kel_ribavirin_phosphate * rxp15) * (t >= 13.5)
    # cohort 16 -- RBCs produced during day 14-15
    Ddeath16 <- kdeath_rbc * (1 + (rxp16 / conc_doubling_kdeath_rbc)^pow_drug_effect)
    d/dt(rbc16) <- -Ddeath16 * rbc16 * (t >= 14) + Prod * (t >= 14 & t < 15)
    d/dt(rxp16) <- (k_phosphorylation_ribavirin * Cp - kel_ribavirin_phosphate * rxp16) * (t >= 14.5)
    # cohort 17 -- RBCs produced during day 15-16
    Ddeath17 <- kdeath_rbc * (1 + (rxp17 / conc_doubling_kdeath_rbc)^pow_drug_effect)
    d/dt(rbc17) <- -Ddeath17 * rbc17 * (t >= 15) + Prod * (t >= 15 & t < 16)
    d/dt(rxp17) <- (k_phosphorylation_ribavirin * Cp - kel_ribavirin_phosphate * rxp17) * (t >= 15.5)
    # cohort 18 -- RBCs produced during day 16-17
    Ddeath18 <- kdeath_rbc * (1 + (rxp18 / conc_doubling_kdeath_rbc)^pow_drug_effect)
    d/dt(rbc18) <- -Ddeath18 * rbc18 * (t >= 16) + Prod * (t >= 16 & t < 17)
    d/dt(rxp18) <- (k_phosphorylation_ribavirin * Cp - kel_ribavirin_phosphate * rxp18) * (t >= 16.5)
    # cohort 19 -- RBCs produced during day 17-18
    Ddeath19 <- kdeath_rbc * (1 + (rxp19 / conc_doubling_kdeath_rbc)^pow_drug_effect)
    d/dt(rbc19) <- -Ddeath19 * rbc19 * (t >= 17) + Prod * (t >= 17 & t < 18)
    d/dt(rxp19) <- (k_phosphorylation_ribavirin * Cp - kel_ribavirin_phosphate * rxp19) * (t >= 17.5)
    # cohort 20 -- RBCs produced during day 18-19
    Ddeath20 <- kdeath_rbc * (1 + (rxp20 / conc_doubling_kdeath_rbc)^pow_drug_effect)
    d/dt(rbc20) <- -Ddeath20 * rbc20 * (t >= 18) + Prod * (t >= 18 & t < 19)
    d/dt(rxp20) <- (k_phosphorylation_ribavirin * Cp - kel_ribavirin_phosphate * rxp20) * (t >= 18.5)
    # cohort 21 -- RBCs produced during day 19-20
    Ddeath21 <- kdeath_rbc * (1 + (rxp21 / conc_doubling_kdeath_rbc)^pow_drug_effect)
    d/dt(rbc21) <- -Ddeath21 * rbc21 * (t >= 19) + Prod * (t >= 19 & t < 20)
    d/dt(rxp21) <- (k_phosphorylation_ribavirin * Cp - kel_ribavirin_phosphate * rxp21) * (t >= 19.5)
    # cohort 22 -- RBCs produced during day 20-21
    Ddeath22 <- kdeath_rbc * (1 + (rxp22 / conc_doubling_kdeath_rbc)^pow_drug_effect)
    d/dt(rbc22) <- -Ddeath22 * rbc22 * (t >= 20) + Prod * (t >= 20 & t < 21)
    d/dt(rxp22) <- (k_phosphorylation_ribavirin * Cp - kel_ribavirin_phosphate * rxp22) * (t >= 20.5)
    # cohort 23 -- RBCs produced during day 21-22
    Ddeath23 <- kdeath_rbc * (1 + (rxp23 / conc_doubling_kdeath_rbc)^pow_drug_effect)
    d/dt(rbc23) <- -Ddeath23 * rbc23 * (t >= 21) + Prod * (t >= 21 & t < 22)
    d/dt(rxp23) <- (k_phosphorylation_ribavirin * Cp - kel_ribavirin_phosphate * rxp23) * (t >= 21.5)
    # cohort 24 -- RBCs produced during day 22-23
    Ddeath24 <- kdeath_rbc * (1 + (rxp24 / conc_doubling_kdeath_rbc)^pow_drug_effect)
    d/dt(rbc24) <- -Ddeath24 * rbc24 * (t >= 22) + Prod * (t >= 22 & t < 23)
    d/dt(rxp24) <- (k_phosphorylation_ribavirin * Cp - kel_ribavirin_phosphate * rxp24) * (t >= 22.5)
    # cohort 25 -- RBCs produced during day 23-24
    Ddeath25 <- kdeath_rbc * (1 + (rxp25 / conc_doubling_kdeath_rbc)^pow_drug_effect)
    d/dt(rbc25) <- -Ddeath25 * rbc25 * (t >= 23) + Prod * (t >= 23 & t < 24)
    d/dt(rxp25) <- (k_phosphorylation_ribavirin * Cp - kel_ribavirin_phosphate * rxp25) * (t >= 23.5)
    # cohort 26 -- RBCs produced during day 24-25
    Ddeath26 <- kdeath_rbc * (1 + (rxp26 / conc_doubling_kdeath_rbc)^pow_drug_effect)
    d/dt(rbc26) <- -Ddeath26 * rbc26 * (t >= 24) + Prod * (t >= 24 & t < 25)
    d/dt(rxp26) <- (k_phosphorylation_ribavirin * Cp - kel_ribavirin_phosphate * rxp26) * (t >= 24.5)
    # cohort 27 -- RBCs produced during day 25-26
    Ddeath27 <- kdeath_rbc * (1 + (rxp27 / conc_doubling_kdeath_rbc)^pow_drug_effect)
    d/dt(rbc27) <- -Ddeath27 * rbc27 * (t >= 25) + Prod * (t >= 25 & t < 26)
    d/dt(rxp27) <- (k_phosphorylation_ribavirin * Cp - kel_ribavirin_phosphate * rxp27) * (t >= 25.5)
    # cohort 28 -- RBCs produced during day 26-27
    Ddeath28 <- kdeath_rbc * (1 + (rxp28 / conc_doubling_kdeath_rbc)^pow_drug_effect)
    d/dt(rbc28) <- -Ddeath28 * rbc28 * (t >= 26) + Prod * (t >= 26 & t < 27)
    d/dt(rxp28) <- (k_phosphorylation_ribavirin * Cp - kel_ribavirin_phosphate * rxp28) * (t >= 26.5)
    # cohort 29 -- RBCs produced during day 27-end
    Ddeath29 <- kdeath_rbc * (1 + (rxp29 / conc_doubling_kdeath_rbc)^pow_drug_effect)
    d/dt(rbc29) <- -Ddeath29 * rbc29 * (t >= 27) + Prod * (t >= 27)
    d/dt(rxp29) <- (k_phosphorylation_ribavirin * Cp - kel_ribavirin_phosphate * rxp29) * (t >= 27.5)
    # Average intracellular ribavirin across surviving RBCs (phosphorylated
    # analogs rxp plus free intracellular ribavirin Cp), weighted by cohort size.
    Cavg <- (rbc1 * (rxp1 + Cp) +
      rbc2 * (rxp2 + Cp) +
      rbc3 * (rxp3 + Cp) +
      rbc4 * (rxp4 + Cp) +
      rbc5 * (rxp5 + Cp) +
      rbc6 * (rxp6 + Cp) +
      rbc7 * (rxp7 + Cp) +
      rbc8 * (rxp8 + Cp) +
      rbc9 * (rxp9 + Cp) +
      rbc10 * (rxp10 + Cp) +
      rbc11 * (rxp11 + Cp) +
      rbc12 * (rxp12 + Cp) +
      rbc13 * (rxp13 + Cp) +
      rbc14 * (rxp14 + Cp) +
      rbc15 * (rxp15 + Cp) +
      rbc16 * (rxp16 + Cp) +
      rbc17 * (rxp17 + Cp) +
      rbc18 * (rxp18 + Cp) +
      rbc19 * (rxp19 + Cp) +
      rbc20 * (rxp20 + Cp) +
      rbc21 * (rxp21 + Cp) +
      rbc22 * (rxp22 + Cp) +
      rbc23 * (rxp23 + Cp) +
      rbc24 * (rxp24 + Cp) +
      rbc25 * (rxp25 + Cp) +
      rbc26 * (rxp26 + Cp) +
      rbc27 * (rxp27 + Cp) +
      rbc28 * (rxp28 + Cp) +
      rbc29 * (rxp29 + Cp)) / Hb

    # Population-average RBC death rate and the implied mean RBC lifespan (days).
    Davg <- (rbc1 * Ddeath1 +
      rbc2 * Ddeath2 +
      rbc3 * Ddeath3 +
      rbc4 * Ddeath4 +
      rbc5 * Ddeath5 +
      rbc6 * Ddeath6 +
      rbc7 * Ddeath7 +
      rbc8 * Ddeath8 +
      rbc9 * Ddeath9 +
      rbc10 * Ddeath10 +
      rbc11 * Ddeath11 +
      rbc12 * Ddeath12 +
      rbc13 * Ddeath13 +
      rbc14 * Ddeath14 +
      rbc15 * Ddeath15 +
      rbc16 * Ddeath16 +
      rbc17 * Ddeath17 +
      rbc18 * Ddeath18 +
      rbc19 * Ddeath19 +
      rbc20 * Ddeath20 +
      rbc21 * Ddeath21 +
      rbc22 * Ddeath22 +
      rbc23 * Ddeath23 +
      rbc24 * Ddeath24 +
      rbc25 * Ddeath25 +
      rbc26 * Ddeath26 +
      rbc27 * Ddeath27 +
      rbc28 * Ddeath28 +
      rbc29 * Ddeath29) / Hb
    rbcLifespan <- 1 / Davg

    rbc1(0) <- rbase_hb
  })
}
