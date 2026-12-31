# Semimechanistic population pharmacokinetic model for intramuscular depot
# medroxyprogesterone acetate (DMPA) in women living with HIV, quantifying
# drug-drug interactions with antiretroviral and antituberculosis treatment
# (Francis 2021, Clin Pharmacol Ther 110(4):1057-1065; doi:10.1002/cpt.2324).

Francis_2021_medroxyprogesterone <- function() {
  description <- paste(
    "Semimechanistic population PK model for medroxyprogesterone acetate",
    "after 150 mg intramuscular depot medroxyprogesterone acetate (DMPA) in",
    "138 women of childbearing potential living with HIV, pooled from three",
    "ACTG studies (A5093, A5283, A5338; Francis 2021 Clin Pharmacol Ther).",
    "Biphasic release from the injection site: a fast fraction (24%) is",
    "immediately available in the absorption depot (first-order ka), the",
    "slow fraction (76%) leaves the crystals through a Savic transit chain",
    "(MTT 11.6 days, 0.954 transit compartments) into a slow-release depot",
    "that empties into the absorption depot at the final release rate",
    "constant Krelease (flip-flop kinetics). One-compartment disposition",
    "with first-order elimination; allometric body-weight scaling",
    "(exponent 0.75 on CL, 1 on V) centred at 62.5 kg. Drug-drug",
    "interactions on CL: nelfinavir -15.8%, efavirenz +24.7%,",
    "lopinavir/ritonavir -28.7%, rifampicin/isoniazid antituberculosis",
    "treatment plus efavirenz +52.4%; lopinavir/ritonavir also increases",
    "Krelease by 107%. BSV on CL, between-occasion (per-dose) variability on",
    "Krelease, MTT and the logit of the fast fraction; combined additive",
    "(assay-LLOQ-dependent) and proportional residual error.",
    sep = " "
  )
  reference <- paste(
    "Francis J, Mngqibisa R, McIlleron H, Kendall MA, Wu X, Dooley KE,",
    "Firnhaber C, Godfrey C, Cohn SE, Denti P (2021). A Semimechanistic",
    "Pharmacokinetic Model for Depot Medroxyprogesterone Acetate and",
    "Drug-Drug Interactions With Antiretroviral and Antituberculosis",
    "Treatment. Clinical Pharmacology & Therapeutics 110(4):1057-1065.",
    "doi:10.1002/cpt.2324.",
    sep = " "
  )
  vignette <- "Francis_2021_medroxyprogesterone"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  compartmentData <- list(
    depot = list(
      analyte = "medroxyprogesterone acetate",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    depot2 = list(
      analyte = "medroxyprogesterone acetate",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "medroxyprogesterone acetate",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Total body weight. Allometric scaling of clearance (exponent 0.75,",
        "fixed) and volume (exponent 1, fixed) centred at 62.5 kg, the",
        "median body weight of the pooled population (Table 2 footnote a;",
        "NONMEM code TVWT = 62.5). Fat-free mass and normal fat mass were",
        "tested as alternatives and not retained."
      ),
      source_name = "WT"
    ),
    CONMED_NELFINAVIR = list(
      description = "Nelfinavir-based antiretroviral therapy (1 = on nelfinavir-based ART)",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = paste(
        "A5093 nelfinavir arm (NONMEM ARM == 2000). Reference = DMPA without",
        "an interacting antiretroviral (A5093 control arm, ARM == 1000);",
        "nevirapine-based ART was tested and also sits at the reference."
      ),
      source_name = "ARM == 2000"
    ),
    CONMED_EFV = list(
      description = "Efavirenz-based antiretroviral therapy (1 = on efavirenz-based ART)",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = paste(
        "A5093 efavirenz arm (ARM == 3000) and, together with CONMED_RIF = 1,",
        "the A5338 rifampicin/isoniazid + efavirenz arm (ARM == 5338).",
        "Efavirenz alone (CONMED_RIF = 0) raises CL by 24.7%; with",
        "CONMED_RIF = 1 the separately estimated combined effect (+52.4%)",
        "replaces it. Reference = no interacting antiretroviral."
      ),
      source_name = "ARM == 3000 / ARM == 5338"
    ),
    CONMED_RIF = list(
      description = "Rifampicin/isoniazid continuation-phase antituberculosis treatment (1 = on treatment)",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = paste(
        "A5338 arm (ARM == 5338): continuation-phase rifampicin + isoniazid",
        "with efavirenz-based ART. Every participant on antituberculosis",
        "treatment was also on efavirenz, so the paper estimated only the",
        "combined effect; the model applies it when CONMED_RIF = 1 and",
        "CONMED_EFV = 1. Antituberculosis treatment without efavirenz",
        "(CONMED_RIF = 1, CONMED_EFV = 0) was not studied and the model",
        "applies no effect for it (Discussion and Limitations)."
      ),
      source_name = "ARM == 5338"
    ),
    CONMED_LPV = list(
      description = "Lopinavir/ritonavir-based antiretroviral therapy (1 = on LPV/r-based ART)",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = paste(
        "A5283 (ARM == 5283), all participants on lopinavir/ritonavir-based",
        "ART. Lowers CL by 28.7% and raises Krelease by 107%."
      ),
      source_name = "ARM == 5283"
    ),
    OCC = list(
      description = "Dose number (DMPA injection occasion; 1 = first injection)",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = paste(
        "Integer injection index, set on each dose record and carried",
        "forward on the observation records that follow it (OCC = k from",
        "the k-th injection until the next). Selects the between-occasion",
        "etas on Krelease, MTT and the logit of the fast fraction. Eight",
        "occasion slots are provided (enough for 60 weeks of 8-weekly",
        "dosing); OCC values outside 1-8 carry no BOV. The NONMEM code",
        "numbers the post-first-dose occasion OCC = 2 and the post-12-week",
        "re-dose occasion OCC = 3 (the pre-dose period, OCC = 1, has no",
        "BOV); here the first injection is OCC = 1."
      ),
      source_name = "OCC"
    ),
    LLOQ = list(
      description = "Lower limit of quantification of the assay that measured the observation",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Residual-error input only. The additive residual SD is",
        "0.2 x LLOQ plus the estimated 0.0147 ng/mL (Table 2 footnote d;",
        "NONMEM ADD = 0.2*LLOQ + THETA(8)). LLOQ = 0.02 ng/mL in A5093 and",
        "A5283, 0.078 ng/mL in A5338 (Table 1)."
      ),
      source_name = "LLOQ"
    )
  )

  covariatesDataExcluded <- list(
    CONMED_NVP = list(
      description = "Nevirapine-based antiretroviral therapy (1 = on nevirapine-based ART)",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = paste(
        "A5093 nevirapine arm (ARM == 5000). Effect on CL fixed to 0 in the",
        "final model (NONMEM THETA(11) = 0 FIX): nevirapine did not alter",
        "medroxyprogesterone acetate exposure (Results 'Drug-drug",
        "interactions'). A nevirapine-treated participant is simulated at",
        "the reference."
      ),
      source_name = "ARM == 5000"
    ),
    FFM = list(
      description = "Fat-free mass",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Tested in place of total body weight for CL (dOFV 5.6, BSV on CL",
        "24.1% -> 23.3%) but not retained because the effect was not",
        "clinically relevant (Results)."
      ),
      source_name = "FFM"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 138L,
    n_studies = 3L,
    n_observations = 744L,
    sex_female_pct = 100,
    age_range = "15-47 years (median 34; Table 1)",
    weight_range = "41.0-125.0 kg (median 62.5; Table 1)",
    disease_state = paste(
      "Women of childbearing potential living with HIV; 44 also on",
      "continuation-phase rifampicin/isoniazid treatment for tuberculosis.",
      "Concomitant ART by arm: none (16), nelfinavir (21), efavirenz (17),",
      "nevirapine (15), lopinavir/ritonavir (25), efavirenz +",
      "antituberculosis treatment (44) (Table 1)."
    ),
    dose_range = paste(
      "Single 150 mg intramuscular injection of depot medroxyprogesterone",
      "acetate (Depo-Provera) at study entry; a few samples followed the",
      "scheduled 12-week re-injection."
    ),
    regions = "United States; South Africa, Zimbabwe, Botswana, Kenya",
    notes = paste(
      "AIDS Clinical Trials Group studies A5093 (USA), A5283 (USA) and",
      "A5338 (sub-Saharan Africa). Plasma sampled pre-dose and at 2, 4, 6,",
      "8, 10 and 12 weeks. LLOQ 0.02 ng/mL (A5093, A5283) and 0.078 ng/mL",
      "(A5338); 4 samples below LLOQ handled with the M6 method."
    )
  )

  ini({
    # ---- Disposition (typical 62.5-kg woman; Table 2 footnote a) ----------
    lcl <- log(47.2); label("Apparent clearance CL/F (L/h)") # Table 2: CL = 47.2 L/h (95% CI 43.1-51.5); NONMEM THETA(1) 47.2
    lvc <- log(8910); label("Apparent volume of distribution V/F (L)") # Table 2: V = 8910 L (95% CI 7240-10500); NONMEM THETA(2) 8910

    # ---- Allometric exponents (fixed; Methods) ----------------------------
    cov_wt_cl <- fixed(0.75); label("Allometric exponent on clearance (unitless)") # Methods: exponent fixed to 0.75 for clearance
    cov_wt_vc <- fixed(1); label("Allometric exponent on volume (unitless)") # Methods: exponent fixed to 1 for volumes of distribution

    # ---- Absorption / release from the injection site ---------------------
    lka <- log(0.578 / 24); label("First-order absorption rate constant ka (1/h)") # Table 2: Ka = 0.578 1/day (95% CI 0.358-0.871); /24 to 1/h
    logitfrel <- log(0.24 / (1 - 0.24)); label("Logit of the fraction of the dose immediately available for absorption, Ffast (unitless)") # Table 2: Ffast = 24% (95% CI 20.5-26.9); Fslow = 1 - Ffast = 76%
    lmtt <- log(11.6 * 24); label("Mean transit time for release from crystals MTT (h)") # Table 2: MTT = 11.6 days (95% CI 10.3-13.1); x24 to h
    lntr <- log(0.954); label("Number of transit compartments for release from crystals (unitless)") # Table 2: 0.954 (95% CI 0.503-1.45); NONMEM THETA(14) NN
    lkrel <- log(0.0193 / 24); label("Final release rate constant Krelease (1/h)") # Table 2: Krelease = 0.0193 1/day (95% CI 0.0168-0.0223); /24 to 1/h

    # ---- Drug-drug interactions (fractional effects; Table 2) -------------
    cov_conmed_nelfinavir_cl <- -0.158; label("Fractional effect of nelfinavir-based ART on CL/F (unitless)") # Table 2: Nelfinavir on CL = -15.8%; NONMEM THETA(9) -0.158
    cov_conmed_efv_cl <- 0.247; label("Fractional effect of efavirenz-based ART on CL/F (unitless)") # Table 2: Efavirenz on CL = +24.7% (95% CI 9.78-43.2); NONMEM THETA(10) 0.247
    cov_conmed_lpv_cl <- -0.287; label("Fractional effect of lopinavir/ritonavir-based ART on CL/F (unitless)") # Table 2: Lopinavir/r on CL = -28.7%; NONMEM THETA(12) -0.287
    cov_conmed_rif_efv_cl <- 0.524; label("Fractional effect of rifampicin/isoniazid antituberculosis treatment plus efavirenz on CL/F (unitless)") # Table 2: Anti-TB treatment + Efavirenz on CL = +52.4%; NONMEM THETA(13) 0.524
    cov_conmed_lpv_krel <- 1.07; label("Fractional effect of lopinavir/ritonavir-based ART on Krelease (unitless)") # Table 2: Lopinavir/r on Krelease = +107% (95% CI 54.5-184.2); NONMEM THETA(18) 1.07

    # ---- Residual error ---------------------------------------------------
    propSd <- 0.177; label("Proportional residual error (fraction)") # Table 2: proportional error 17.7% (95% CI 16.5-18.9); NONMEM THETA(7) 0.177
    addSd <- 0.0147; label("Estimated part of the additive residual error (ng/mL)") # Table 2: additive error 0.0147 ng/mL; footnote d: total additive SD = 0.2 x LLOQ + 0.0147

    # ---- Between-subject variability --------------------------------------
    # NONMEM $OMEGA variances; Table 2 reports sqrt(omega^2) as approximate CV.
    etalcl ~ 0.0587 # NONMEM $OMEGA 1 BSV CL = 0.0587; Table 2: BSV on CL 24.2%

    # ---- Between-occasion (per-injection) variability ---------------------
    # One occasion per injection; occasions after the first repeat the
    # variance of occasion 1 (NONMEM $OMEGA BLOCK(1) SAME) and are fixed().
    etaiov_krel_1 ~ 0.592 # NONMEM $OMEGA 5 BOVKSF = 0.592; Table 2: BOV on Krelease 76.9%
    etaiov_krel_2 ~ fixed(0.592) # same BOV variance as occasion 1 (NONMEM BLOCK(1) SAME)
    etaiov_krel_3 ~ fixed(0.592) # same BOV variance as occasion 1 (NONMEM BLOCK(1) SAME)
    etaiov_krel_4 ~ fixed(0.592) # same BOV variance as occasion 1 (NONMEM BLOCK(1) SAME)
    etaiov_krel_5 ~ fixed(0.592) # same BOV variance as occasion 1 (NONMEM BLOCK(1) SAME)
    etaiov_krel_6 ~ fixed(0.592) # same BOV variance as occasion 1 (NONMEM BLOCK(1) SAME)
    etaiov_krel_7 ~ fixed(0.592) # same BOV variance as occasion 1 (NONMEM BLOCK(1) SAME)
    etaiov_krel_8 ~ fixed(0.592) # same BOV variance as occasion 1 (NONMEM BLOCK(1) SAME)
    etaiov_mtt_1 ~ 0.207 # NONMEM $OMEGA 7 BOVMTT = 0.207; Table 2: BOV on MTT 45.5%
    etaiov_mtt_2 ~ fixed(0.207) # same BOV variance as occasion 1 (NONMEM BLOCK(1) SAME)
    etaiov_mtt_3 ~ fixed(0.207) # same BOV variance as occasion 1 (NONMEM BLOCK(1) SAME)
    etaiov_mtt_4 ~ fixed(0.207) # same BOV variance as occasion 1 (NONMEM BLOCK(1) SAME)
    etaiov_mtt_5 ~ fixed(0.207) # same BOV variance as occasion 1 (NONMEM BLOCK(1) SAME)
    etaiov_mtt_6 ~ fixed(0.207) # same BOV variance as occasion 1 (NONMEM BLOCK(1) SAME)
    etaiov_mtt_7 ~ fixed(0.207) # same BOV variance as occasion 1 (NONMEM BLOCK(1) SAME)
    etaiov_mtt_8 ~ fixed(0.207) # same BOV variance as occasion 1 (NONMEM BLOCK(1) SAME)
    etaiov_logitfrel_1 ~ 0.204 # NONMEM $OMEGA 9 BOVF1 = 0.204 (logit scale); Table 2 prints 0.203, see vignette
    etaiov_logitfrel_2 ~ fixed(0.204) # same BOV variance as occasion 1 (NONMEM BLOCK(1) SAME)
    etaiov_logitfrel_3 ~ fixed(0.204) # same BOV variance as occasion 1 (NONMEM BLOCK(1) SAME)
    etaiov_logitfrel_4 ~ fixed(0.204) # same BOV variance as occasion 1 (NONMEM BLOCK(1) SAME)
    etaiov_logitfrel_5 ~ fixed(0.204) # same BOV variance as occasion 1 (NONMEM BLOCK(1) SAME)
    etaiov_logitfrel_6 ~ fixed(0.204) # same BOV variance as occasion 1 (NONMEM BLOCK(1) SAME)
    etaiov_logitfrel_7 ~ fixed(0.204) # same BOV variance as occasion 1 (NONMEM BLOCK(1) SAME)
    etaiov_logitfrel_8 ~ fixed(0.204) # same BOV variance as occasion 1 (NONMEM BLOCK(1) SAME)
  })

  model({
    # Occasion (injection-number) indicators.
    oc1 <- OCC == 1
    oc2 <- OCC == 2
    oc3 <- OCC == 3
    oc4 <- OCC == 4
    oc5 <- OCC == 5
    oc6 <- OCC == 6
    oc7 <- OCC == 7
    oc8 <- OCC == 8

    iov_krel <- oc1 * etaiov_krel_1 +
      oc2 * etaiov_krel_2 +
      oc3 * etaiov_krel_3 +
      oc4 * etaiov_krel_4 +
      oc5 * etaiov_krel_5 +
      oc6 * etaiov_krel_6 +
      oc7 * etaiov_krel_7 +
      oc8 * etaiov_krel_8
    iov_mtt <- oc1 * etaiov_mtt_1 +
      oc2 * etaiov_mtt_2 +
      oc3 * etaiov_mtt_3 +
      oc4 * etaiov_mtt_4 +
      oc5 * etaiov_mtt_5 +
      oc6 * etaiov_mtt_6 +
      oc7 * etaiov_mtt_7 +
      oc8 * etaiov_mtt_8
    iov_logitfrel <- oc1 * etaiov_logitfrel_1 +
      oc2 * etaiov_logitfrel_2 +
      oc3 * etaiov_logitfrel_3 +
      oc4 * etaiov_logitfrel_4 +
      oc5 * etaiov_logitfrel_5 +
      oc6 * etaiov_logitfrel_6 +
      oc7 * etaiov_logitfrel_7 +
      oc8 * etaiov_logitfrel_8

    # Disposition: allometric scaling at 62.5 kg and fractional DDI effects.
    # The rifampicin/isoniazid effect was estimated only together with
    # efavirenz (all A5338 participants), so it replaces the efavirenz-alone
    # effect when both indicators are 1 (NONMEM ARM_CL, mutually exclusive
    # arms).
    efv_only <- CONMED_EFV * (1 - CONMED_RIF)
    rif_efv <- CONMED_EFV * CONMED_RIF
    cl <- exp(lcl + etalcl) * (WT / 62.5)^cov_wt_cl *
      (1 + cov_conmed_nelfinavir_cl * CONMED_NELFINAVIR) *
      (1 + cov_conmed_efv_cl * efv_only) *
      (1 + cov_conmed_rif_efv_cl * rif_efv) *
      (1 + cov_conmed_lpv_cl * CONMED_LPV)
    vc <- exp(lvc) * (WT / 62.5)^cov_wt_vc
    kel <- cl / vc

    # Release from the injection site. The fast fraction frel enters the
    # absorption depot with the dose; the slow fraction 1 - frel leaves the
    # crystals through a Savic transit chain (gamma-density input,
    # ktr = (ntr + 1) / mtt) into depot2, which empties into depot at krel.
    ka <- exp(lka)
    logitfrel_ind <- logitfrel + iov_logitfrel
    frel <- expit(logitfrel_ind)
    mtt <- exp(lmtt + iov_mtt)
    ntr <- exp(lntr)
    ktr <- (ntr + 1) / mtt
    krel <- exp(lkrel + iov_krel) * (1 + cov_conmed_lpv_krel * CONMED_LPV)

    # podo(depot) is the un-scaled amount of the most recent injection and
    # tad(depot) the time since it; the input of earlier injections is not
    # carried forward. With MTT = 11.6 days, under 0.1% of a typical slow
    # fraction is still in the chain 8 weeks after an injection (quantified in
    # the vignette).
    tdose <- tad(depot)
    if (tdose > 0) {
      transit_in <- (1 - frel) * exp(log(podo(depot)) + log(ktr) + ntr * log(ktr * tdose) -
        ktr * tdose - lgamma(ntr + 1))
    } else {
      transit_in <- 0
    }

    d/dt(depot) <- krel * depot2 - ka * depot
    d/dt(depot2) <- transit_in - krel * depot2
    d/dt(central) <- ka * depot - kel * central

    # Only the fast fraction of the injection lands in depot at dose time.
    f(depot) <- frel

    # Plasma medroxyprogesterone acetate: mg/L x 1000 = ng/mL.
    Cc <- 1000 * central / vc
    # Additive SD = 20% of the assay LLOQ plus the estimated component
    # (Table 2 footnote d; NONMEM ADD = 0.2*LLOQ + THETA(8)).
    addSd_i <- 0.2 * LLOQ + addSd
    Cc ~ add(addSd_i) + prop(propSd) + combined2()
  })
}
