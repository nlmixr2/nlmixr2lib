Niu_2021_nifedipine <- function() {
  description <- paste(
    "Direct (ordinary, hyperbolic) Emax pharmacodynamic model of the change in",
    "systolic blood pressure (SBP) produced by the nifedipine plasma",
    "concentration in adults, the PD layer of the Niu 2021 nifedipine",
    "PBPK/PD model used to evaluate the CYP3A4-mediated drug-drug",
    "interaction with ritonavir-containing antiviral regimens (Niu 2021",
    "equation 2). The concentration-effect relationship is direct, with no",
    "effect compartment and no baseline term: the output dsbp is the",
    "drug-induced change in SBP (mmHg), negative for a reduction. Compared",
    "with the earlier therapeutic-dose parameterization (Shimada 1996:",
    "Emax -35 mmHg, EC50 35 nM), Niu 2021 expanded Emax to -50 mmHg to",
    "reflect nifedipine overdose hypotension and selected EC50 = 98 nM to",
    "fit observed SBP reductions across immediate-, sustained-, and",
    "controlled-release nifedipine formulations. Only this PD layer is",
    "reproduced here: the nifedipine and ritonavir PK/DDI layers are Simcyp",
    "v16 minimal-PBPK models whose clearances are entered as recombinant",
    "CYP3A4 / CYP3A5 / CYP2D6 Vmax and Km per pmol of enzyme and whose",
    "sustained- and controlled-release absorption uses an ADAM model with",
    "unprinted dissolution profiles, so they cannot be reproduced from the",
    "publication (see the vignette 'Assumptions and deviations'). The",
    "nifedipine plasma concentration is therefore supplied by the user as",
    "the canonical PD-driver covariate CEFFECT (nmol/L; 1 nmol/L =",
    "0.3463 ng/mL using MW = 346.3 g/mol from Table 1). Emax and EC50 were",
    "set by the authors without reported standard errors, and no",
    "inter-individual variability or residual-error model is reported, so",
    "the model is typical-value only.",
    sep = " "
  )
  reference <- paste(
    "Niu W, Li S, Jin S, Lin X, Zhang M, Cai W, Jiao Z, Xiang X. (2021).",
    "Investigating the interaction between nifedipine- and",
    "ritonavir-containing antiviral regimens: A physiologically based",
    "pharmacokinetic/pharmacodynamic analysis.",
    "British Journal of Clinical Pharmacology 87:2790-2806.",
    "doi:10.1111/bcp.14684.",
    sep = " "
  )
  vignette <- "Niu_2021_nifedipine"
  units <- list(
    time = "h",
    dosing = "(not applicable; nifedipine plasma concentration is supplied as the CEFFECT covariate, not as a dose record)",
    concentration = "nmol/L (nifedipine plasma concentration via CEFFECT; 1 nmol/L = 0.3463 ng/mL using MW = 346.3 g/mol; the PD output dsbp is in mmHg)"
  )

  covariateData <- list(
    CEFFECT = list(
      description = "Nifedipine plasma concentration (nmol/L), supplied as the direct driver of the Emax reduction in systolic blood pressure",
      units = "nmol/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Member of the canonical PD-driver family CEFFECT; here the biophase is",
        "plasma itself, because Niu 2021 relates the change in SBP directly to",
        "the nifedipine concentration through an ordinary Emax model (equation",
        "2) with no effect compartment. EC50 is reported as 98 nM (98 nmol/L),",
        "so CEFFECT must be supplied in nmol/L (nM). Using nifedipine molecular",
        "weight 346.3 g/mol (Table 1), 1 nmol/L = 0.3463 ng/mL, so a plasma",
        "concentration in ng/mL is converted by multiplying by 1000 / 346.3",
        "(EC50 = 98 nmol/L = 33.94 ng/mL). The paper does not state whether C",
        "in equation 2 is total or unbound concentration, and every nifedipine",
        "concentration reported in the paper (Tables 6 and 7, Figures 1-3, 5,",
        "and 7) is total plasma, so total plasma is assumed. In the source",
        "study CEFFECT is the plasma profile predicted by the authors' Simcyp",
        "v16 minimal-PBPK model (Table 1: MW 346.3 g/mol, LogP 2.69, pKa 2.82,",
        "fu 0.039, B/P 0.685, Vss 0.57 L/kg, IR first-order fa 1 and ka",
        "4.60 1/h, SR/CR via ADAM, rCYP3A4 Km 10.95 uM and Vmax 22",
        "pmol/min/pmol CYP, rCYP3A5 Km 31.9 uM and Vmax 3.5 pmol/min/pmol CYP)",
        "with or without ritonavir 100 mg Q12H (Table 3: MW 721 g/mol, LogP",
        "3.9, pKa 1.8/2.8, fu 0.015, B/P 0.587, fa 1, ka 0.22 1/h, Vss",
        "0.41 L/kg, CYP3A4/3A5 Kapp 0.18 uM, Kinact 19.8 1/h, Indmax 68.5,",
        "IndC50 1 uM). Table 7 steady-state mean predicted Cmax values are",
        "91.00 ng/mL (262.8 nmol/L) alone vs 1684.18 ng/mL (4863.4 nmol/L)",
        "with RTV for 10 mg Q12H IR, 103.44 ng/mL (298.7 nmol/L) vs",
        "4818.92 ng/mL (13915.5 nmol/L) for 30 mg Q12H SR, and 61.27 ng/mL",
        "(176.9 nmol/L) vs 3030.89 ng/mL (8752.2 nmol/L) for 60 mg Q24H CR.",
        "Those PBPK layers are not reproduced in this file and cannot be",
        "reproduced from the publication. Users supply CEFFECT from their own",
        "nifedipine PK model or from observed plasma concentrations; set it to",
        "0 for drug-free records."
      ),
      source_name = "C (Niu 2021 equation 2)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    n_studies = NA_integer_,
    age_range = "20-50 years (Simcyp Sim-Healthy volunteer virtual population)",
    weight_range = "not reported",
    sex_female_pct = 50,
    disease_state = paste(
      "PD layer verified against published mean SBP changes after single",
      "oral doses in hypertensive / clinical study subjects (Table 5, Table 8,",
      "Figure 6: Hirasawa 1985 for 10 mg IR; Meredith and Elliott 2004 for",
      "20 mg SR and 60 mg CR) and then applied in Simcyp Sim-Healthy",
      "volunteer virtual populations to predict nifedipine-ritonavir DDI",
      "hemodynamic impact (Figures 8 and 9)."
    ),
    dose_range = paste(
      "PD verification single oral doses: 10 mg IR, 20 mg SR, 60 mg CR.",
      "DDI application regimens (Table 4): 10 mg Q12H IR (and reduced",
      "regimens 5 mg Q12H, 10 mg Q24H, 1.25 mg Q12H, 1.25 mg Q24H),",
      "30 mg Q12H SR (reduced 30 mg Q24H), and 60 mg Q24H CR (reduced",
      "60 mg Q48H), with or without ritonavir 100 mg Q12H for 14 days."
    ),
    regions = "Not reported (Simcyp Sim-Healthy volunteer virtual population; Sim-Japanese used for diltiazem PK DDI verification in Table 2)",
    notes = paste(
      "No subject-level data were fitted. The PD model modifies Shimada et al.",
      "(1996) (Emax -35 mmHg, EC50 35 nM): Emax was set to -50 mmHg based on",
      "published nifedipine overdose case reports showing ~50 mmHg SBP",
      "decreases (Section 2.4), and EC50 was selected as 98 nM from the",
      "literature range to best fit observed clinical SBP profiles for 10 mg",
      "IR, 20 mg SR, and 60 mg CR nifedipine (Section 3.4, Table 8, Figure 6).",
      "All Simcyp PD application simulations used 100 virtual subjects (10",
      "trials x 10 subjects), aged 20-50 years, 50% female, so n_subjects and",
      "n_studies for a pooled analysis dataset are not applicable."
    )
  )

  ini({
    # ------------------------------------------------------------------
    # Niu 2021 equation 2 (Section 2.4 'Nifedipine PD model development
    # and verification', p. 2796):
    #
    #          Emax * C
    #   E = -----------
    #        EC50 + C
    #
    # Section 2.4: 'Therefore, in this study, the Emax value was
    # increased to -50 mmHg to fit the maximal SBP decrease based on the
    # previous case reports of nifedipine overdose.'
    # Section 3.4 (p. 2800): 'When the EC50 was set to 98 nM, the PD
    # model fitted best.'
    #
    # The paper's Emax is signed (-50 mmHg, a reduction). Here the
    # magnitude 50 mmHg is carried on the log scale and the sign is
    # applied in model(), so dsbp = -emax * C / (ec50 + C) reproduces
    # equation 2 identically.
    # ------------------------------------------------------------------

    lemax <- fixed(log(50))
    label("Log of the Emax magnitude, maximum nifedipine-induced reduction in systolic blood pressure (mmHg)")
    # Section 2.4, p. 2796: 'the Emax value was increased to -50 mmHg to
    # fit the maximal SBP decrease based on the previous case reports of
    # nifedipine overdose.' Set from case-report literature with no
    # standard error, so held constant.

    lec50 <- fixed(log(98))
    label("Log of EC50, nifedipine plasma concentration giving half the maximum SBP reduction (nmol/L)")
    # Section 3.4, p. 2800: 'When the EC50 was set to 98 nM, the PD
    # model fitted best.' Selected from the literature range against
    # Table 5 clinical profiles with no reported standard error, so held
    # constant. Note 98 nmol/L = 33.94 ng/mL (MW = 346.3 g/mol, Table 1).

    addSd <- fixed(0)
    label("Additive residual SD on the change in systolic blood pressure; zero, no residual-error model is reported (mmHg)")
    # No residual-error model is reported in Niu 2021.
  })

  model({
    # 1. Nifedipine plasma concentration for this record, nmol/L (nM),
    #    supplied through the canonical CEFFECT covariate column. The
    #    link is direct (no effect compartment), as in Niu 2021 eq. 2.
    conc <- CEFFECT

    # 2. Typical-value PD parameters; no IIV is reported.
    emax <- exp(lemax)
    ec50 <- exp(lec50)

    # 3. Niu 2021 equation 2 with the signed Emax of -50 mmHg: the
    #    drug-induced change in SBP (mmHg), negative for a reduction.
    dsbp <- -emax * conc / (ec50 + conc)

    # 4. Observation. addSd is held at zero because the source reports
    #    no residual-error model; free it to refit to individual SBP
    #    observations.
    dsbp ~ add(addSd)
  })
}
