Reisman_2019_omaveloxolone_monkey <- function() {
  description <- paste(
    "Preclinical (cynomolgus monkey). Direct-effect Emax pharmacodynamic model",
    "of omaveloxolone (CDDO-DFPA, RTA 408) induction of five Nrf2 target gene",
    "mRNAs (SRXN1, NQO1, TXNRD1, PGD, GSR) in peripheral blood mononuclear",
    "cells (PBMCs), expressed as fold change from pre-dose baseline",
    "(Reisman 2019).",
    "Each gene follows an additive-baseline hyperbolic Emax relationship,",
    "mRNA_fold = E0 + Emax * Cp / (EC50 + Cp), with typical population tvEC50",
    "and tvEmax estimates from Phoenix NLME (QRPEM).",
    "PD-only model: plasma omaveloxolone concentration is supplied externally",
    "as the covariate CP_OMAVELOXOLONE_NGML (ng/mL) because the stage-1",
    "one-compartment monkey PK parameter estimates are not published in the",
    "source (Tables 1 and 2 report WinNonlin NCA summaries only).",
    "Baseline E0 is held at the pre-dose fold-baseline anchor of 1, and no",
    "IIV or residual error magnitudes are reported, so all residual SDs are",
    "zero and the model returns typical-value predictions.",
    sep = " "
  )
  reference <- paste(
    "Reisman SA, Gahir SS, Lee CYI, Proksch JW, Sakamoto M, Ward KW (2019).",
    "Pharmacokinetics and pharmacodynamics of the novel Nrf2 activator",
    "omaveloxolone in primates.",
    "Drug Des Devel Ther 13:1259-1270.",
    "doi:10.2147/DDDT.S193889.",
    sep = " "
  )
  vignette <- "Reisman_2019_omaveloxolone"
  units <- list(
    time = "h",
    dosing = "(none; PD-only model fed by an external omaveloxolone plasma-concentration covariate)",
    concentration = "(driving covariate CP_OMAVELOXOLONE_NGML is in ng/mL; outputs srxn1_mrna, nqo1_mrna, txnrd1_mrna, pgd_mrna, and gsr_mrna are PBMC mRNA fold change from pre-dose baseline, unitless)"
  )

  covariateData <- list(
    CP_OMAVELOXOLONE_NGML = list(
      description = paste(
        "Instantaneous plasma concentration of omaveloxolone supplied as a",
        "(time-varying) covariate from observed plasma samples or an external",
        "PK model."
      ),
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Drives mRNA_fold = e0 + emax * CP_OMAVELOXOLONE_NGML /",
        "(ec50 + CP_OMAVELOXOLONE_NGML) for each of the five Nrf2 target",
        "genes (SRXN1, NQO1, TXNRD1, PGD, GSR).",
        "In Reisman 2019, stage 1 of the sequential Phoenix NLME (QRPEM)",
        "PK/PD analysis fitted a one-compartment PK model with additive",
        "residual error to monkey plasma concentrations collected pre-dose",
        "and at 4, 8, 12, and 24 h after a single oral dose (10, 30, or",
        "100 mg/kg; Figure 5A), but the compartmental PK parameters were not",
        "published.",
        "Set to 0 for pre-dose / vehicle records (each output equals e0 = 1)."
      ),
      source_name = "plasma omaveloxolone concentration"
    )
  )

  population <- list(
    species = "cynomolgus monkey (Macaca fascicularis)",
    n_subjects = 24L,
    n_studies = 1L,
    age_range = "not reported",
    weight_range = "not reported",
    sex_female_pct = 50,
    race_ethnicity = "not applicable",
    disease_state = "healthy laboratory cynomolgus monkeys",
    dose_range = paste(
      "Single oral gavage dose of omaveloxolone in sesame oil (5 mL/kg) at",
      "0 (vehicle), 10, 30, or 100 mg/kg (n = 3/sex/dose group, 24 monkeys",
      "total including vehicle; 18 active-dosed). Blood sampled pre-dose and",
      "at 4, 8, 12, and 24 h post-dose for plasma LC-MS/MS and PBMC",
      "Quantigene Plex 2.0 mRNA quantification (standardized to RPL13A and",
      "expressed as fold baseline)."
    ),
    regions = "USA (in vivo study conducted at MPI Research, Mattawan, MI)",
    notes = paste(
      "Reisman 2019 reports three monkey cohorts (28-day PK n=5/sex/dose,",
      "14-day tissue distribution/mRNA n=2/sex/dose, and single-dose",
      "plasma+PBMC PK/PD n=3/sex/dose) plus Part 1 of the clinical MOXIe",
      "trial in Friedreich's ataxia patients (NCT02255435, 2.5-300 mg QD).",
      "The Phoenix NLME PK/PD model packaged here was fitted to the",
      "single-dose monkey plasma and PBMC mRNA cohort (Methods 'Monkey (in",
      "vivo) studies' and 'PK/PD modeling'; Figure 5), and its tvEC50 values",
      "were overlaid on individual patient steady-state Cmax values in",
      "Figure 6."
    )
  )

  ini({
    # Reisman 2019 Results, 'PK/PD modeling of monkey data' (p. 1265):
    # Sequential Phoenix NLME (Build 8.0.0.3176, QRPEM) PK/PD model using a
    # 'PK/maximum effect (Emax) model with a baseline Emax' on monkey PBMC
    # mRNA expression expressed as fold change from pre-dose baseline.

    # Pre-dose baseline fold-change anchor. Phoenix NLME's built-in 'Emax
    # with baseline' model includes a tvE0 parameter, which Reisman 2019 does
    # not print; because observations are normalized to pre-dose baseline
    # ('fold baseline/pre-dose', Figure 5B-F starting at 1.0 at t = 0), E0 is
    # held at 1.
    le0 <- fixed(log(1))
    label("Baseline PBMC mRNA expression relative to pre-dose; assumed fold-baseline anchor, not published (unitless)") # Figure 5B-F pre-dose baseline = 1.0; tvE0 not reported in source

    # SRXN1 (sulfiredoxin 1)
    lemax_srxn1 <- log(9.1)
    label("Typical maximal SRXN1 PBMC mRNA fold increase from baseline; tvEmax (unitless)") # Results 'PK/PD modeling of monkey data', p. 1265: tvEmax = 9.1-fold increase from baseline
    lec50_srxn1 <- log(82.5)
    label("Typical omaveloxolone plasma concentration for half-maximal SRXN1 induction; tvEC50 (ng/mL)") # Results 'PK/PD modeling of monkey data', p. 1265 & Figure 6: tvEC50 = 82.5 ng/mL

    # NQO1 (NAD(P)H quinone oxidoreductase 1)
    lemax_nqo1 <- log(10.8)
    label("Typical maximal NQO1 PBMC mRNA fold increase from baseline; tvEmax (unitless)") # Results 'PK/PD modeling of monkey data', p. 1265: tvEmax = 10.8-fold increase from baseline
    lec50_nqo1 <- log(66.6)
    label("Typical omaveloxolone plasma concentration for half-maximal NQO1 induction; tvEC50 (ng/mL)") # Results 'PK/PD modeling of monkey data', p. 1265 & Figure 6: tvEC50 = 66.6 ng/mL

    # TXNRD1 (thioredoxin reductase 1)
    lemax_txnrd1 <- log(2.5)
    label("Typical maximal TXNRD1 PBMC mRNA fold increase from baseline; tvEmax (unitless)") # Results 'PK/PD modeling of monkey data', p. 1265: tvEmax = 2.5-fold increase from baseline
    lec50_txnrd1 <- log(41.7)
    label("Typical omaveloxolone plasma concentration for half-maximal TXNRD1 induction; tvEC50 (ng/mL)") # Results 'PK/PD modeling of monkey data', p. 1265 & Figure 6: tvEC50 = 41.7 ng/mL

    # PGD (phosphogluconate dehydrogenase)
    lemax_pgd <- log(3.5)
    label("Typical maximal PGD PBMC mRNA fold increase from baseline; tvEmax (unitless)") # Results 'PK/PD modeling of monkey data', p. 1265: tvEmax = 3.5-fold increase from baseline
    lec50_pgd <- log(38.3)
    label("Typical omaveloxolone plasma concentration for half-maximal PGD induction; tvEC50 (ng/mL)") # Results 'PK/PD modeling of monkey data', p. 1265 & Figure 6: tvEC50 = 38.3 ng/mL

    # GSR (glutathione reductase)
    lemax_gsr <- log(2.7)
    label("Typical maximal GSR PBMC mRNA fold increase from baseline; tvEmax (unitless)") # Results 'PK/PD modeling of monkey data', p. 1265: tvEmax = 2.7-fold increase from baseline
    lec50_gsr <- log(26.8)
    label("Typical omaveloxolone plasma concentration for half-maximal GSR induction; tvEC50 (ng/mL)") # Results 'PK/PD modeling of monkey data', p. 1265 & Figure 6: tvEC50 = 26.8 ng/mL

    # Residual error: Reisman 2019 reports neither IIV (omega) nor PD residual
    # error magnitudes for the Phoenix NLME fit, so all residual SDs are set
    # to 0 and the model produces deterministic typical-value predictions.
    addSd_srxn1_mrna <- fixed(0)
    label("Additive residual SD on SRXN1 mRNA fold change; not published (unitless)") # Unreported in Reisman 2019
    addSd_nqo1_mrna <- fixed(0)
    label("Additive residual SD on NQO1 mRNA fold change; not published (unitless)") # Unreported in Reisman 2019
    addSd_txnrd1_mrna <- fixed(0)
    label("Additive residual SD on TXNRD1 mRNA fold change; not published (unitless)") # Unreported in Reisman 2019
    addSd_pgd_mrna <- fixed(0)
    label("Additive residual SD on PGD mRNA fold change; not published (unitless)") # Unreported in Reisman 2019
    addSd_gsr_mrna <- fixed(0)
    label("Additive residual SD on GSR mRNA fold change; not published (unitless)") # Unreported in Reisman 2019
  })

  model({
    # 1. Driving omaveloxolone plasma concentration (ng/mL)
    conc <- CP_OMAVELOXOLONE_NGML

    # 2. Typical-value PD parameters (no IIV reported in source)
    e0 <- exp(le0)

    emax_srxn1 <- exp(lemax_srxn1)
    ec50_srxn1 <- exp(lec50_srxn1)

    emax_nqo1 <- exp(lemax_nqo1)
    ec50_nqo1 <- exp(lec50_nqo1)

    emax_txnrd1 <- exp(lemax_txnrd1)
    ec50_txnrd1 <- exp(lec50_txnrd1)

    emax_pgd <- exp(lemax_pgd)
    ec50_pgd <- exp(lec50_pgd)

    emax_gsr <- exp(lemax_gsr)
    ec50_gsr <- exp(lec50_gsr)

    # 3. Direct Emax model with baseline (Phoenix NLME built-in Emax with
    #    baseline: E = E0 + Emax * C / (EC50 + C); Reisman 2019 Results,
    #    'PK/PD modeling of monkey data')
    srxn1_mrna <- e0 + emax_srxn1 * conc / (ec50_srxn1 + conc)
    nqo1_mrna <- e0 + emax_nqo1 * conc / (ec50_nqo1 + conc)
    txnrd1_mrna <- e0 + emax_txnrd1 * conc / (ec50_txnrd1 + conc)
    pgd_mrna <- e0 + emax_pgd * conc / (ec50_pgd + conc)
    gsr_mrna <- e0 + emax_gsr * conc / (ec50_gsr + conc)

    # 4. Observation models (residual SDs = 0; unreported in source)
    srxn1_mrna ~ add(addSd_srxn1_mrna)
    nqo1_mrna ~ add(addSd_nqo1_mrna)
    txnrd1_mrna ~ add(addSd_txnrd1_mrna)
    pgd_mrna ~ add(addSd_pgd_mrna)
    gsr_mrna ~ add(addSd_gsr_mrna)
  })
}
