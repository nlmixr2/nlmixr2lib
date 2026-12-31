Challenger_2023_tb31f_oocyst <- function() {
  description <- "Ex vivo (standard membrane feeding assay, Anopheles stephensi). Negative-binomial model of the oocyst count per mosquito fed Plasmodium falciparum gametocytes in serum containing the transmission-blocking monoclonal antibody TB31F, with a sigmoid (Hill) transmission-reducing activity of the serum concentration and inter-assay variability on the baseline mean count"
  reference <- paste(
    "Challenger JD, van Beek SW, ter Heine R, van der Boor SC, Charles GD, Smit MJ,",
    "Ockenhouse C, Aponte JJ, McCall MBB, Jore MM, Churcher TS, Bousema T. Modeling the",
    "Impact of a Highly Potent Plasmodium falciparum Transmission-Blocking Monoclonal",
    "Antibody in Areas of Seasonal Malaria Transmission. J Infect Dis. 2023;228(2):212-223.",
    "doi:10.1093/infdis/jiad101"
  )
  vignette <- "Challenger_2023_tb31f"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  covariateData <- list(
    CP_TB31F_MGL = list(
      description = "TB31F concentration in the participant serum sample fed in the standard membrane feeding assay",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Data item CONC of the final pharmacodynamic control stream. The PD model was fitted",
        "sequentially after the PK model, using individual PK predictions as input",
        "(Supplementary Methods). Use 0 for drug-free (pre-dose or naive) serum.",
        "A coupled simulation can supply Cc from Challenger_2023_tb31f."
      ),
      source_name = "CONC"
    )
  )

  population <- list(
    species = "ex vivo (serum of healthy malaria-naive adults fed to Anopheles stephensi mosquitoes)",
    n_subjects = 24L,
    n_studies = 1L,
    disease_state = "healthy malaria-naive adult volunteers (serum donors); cultured P. falciparum gametocytes",
    dose_range = "0.1, 1, 3 and 10 mg/kg IV, and 100 mg SC (two injection sites); single dose",
    regions = "Netherlands (single-centre first-in-human trial)",
    notes = paste(
      "3358 dissected mosquitoes from SMFA experiments on serum of 24 participants of the",
      "TB31F first-in-human trial (Challenger 2023 Results); about 20 mosquitoes per serum",
      "sample (Supplementary Methods). Each mosquito's oocyst count is one observation.",
      "The random effect on the baseline count is an inter-assay (inter-experiment)",
      "effect: the ID of this model is the feeding experiment, not the trial participant."
    )
  )

  paper_specific_compartments <- c("oocyst_count")

  ini({
    # Final estimates: Supplementary control stream for the final PD model, which
    # match Supplementary Table 1 'Pharmacodynamic' rows.
    lic50 <- log(2.18)
    label("TB31F concentration giving 50% transmission-reducing activity (mg/L)") # PD $THETA(1) EC50 2.18; Supplementary Table 1 'IC50 (mg/L)' 2.18 (95% CI 2.12-2.24)
    hill <- 3.05
    label("Hill coefficient of the TRA concentration-response (unitless)") # PD $THETA(2) HILL 3.05; Supplementary Table 1 'Hill factor' 3.05 (2.94-3.15)
    lrbase <- log(22.2)
    label("Mean oocyst count per mosquito with drug-free serum (count)") # PD $THETA(3) 22.2; Supplementary Table 1 'Baseline oocyst count (n)' 22.2 (14.0-36.4)
    loverdispersion <- log(0.445)
    label("Negative-binomial overdispersion; variance = lambda + ovdp * lambda^2 (unitless)") # PD $THETA(4) OVDP 0.445; Supplementary Table 1 'Overdispersion parameter' 0.445 (0.416-0.475)

    # Inter-assay variability on the baseline count: PD $OMEGA 0.618 -> sqrt(exp(0.618) - 1) = 92.5% CV
    # (Supplementary Table 1 'IEV baseline count (%CV)' 92.5)
    etalrbase ~ 0.618
  })

  model({
    ic50 <- exp(lic50)
    rbase <- exp(lrbase + etalrbase)
    overdispersion <- exp(loverdispersion)

    # Supplementary Methods TRA equation; EMAX = 1 in the control stream
    TRA <- CP_TB31F_MGL^hill / (CP_TB31F_MGL^hill + ic50^hill)
    lambda <- rbase * (1 - TRA)

    # Negative binomial with mean lambda and size 1/ovdp (control stream LTRM1, LTRM2)
    # The rxode2 likelihood takes the real-valued size; rxode2 simulation of
    # this endpoint rounds size down to an integer (1/0.445 = 2.247 -> 2).
    size <- 1 / overdispersion
    oocyst_count ~ dnbinomMu(size, lambda)
  })
}
