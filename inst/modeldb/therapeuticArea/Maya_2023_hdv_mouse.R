Maya_2023_hdv_mouse <- function() {
  description <- paste(
    "Preclinical (mouse). QSP (within-host viral dynamics). Binding-compartment",
    "model of the biphasic serum hepatitis delta virus (HDV) RNA decline after",
    "intravenous inoculation in human-NTCP (hNTCP) transgenic and non-transgenic",
    "NRG mice (Maya 2023). Two ODE states: free-roaming virions 'virus' (Vf;",
    "GE/mL) and virus bound non-specifically to cells 'virus_bound' (Vb; GE/mL).",
    "Assuming no viral production, free virus is cleared from circulation at",
    "rate c, binds to non-specific cells at rate kon, and returns as free virus",
    "at rate koff; bound virus is additionally lost (without returning to",
    "circulation) at rate kl, which is non-zero only in hNTCP transgenic mice",
    "(gated by the covariate STRAIN_HNTCP_TG). The sharp first-phase decline is",
    "governed by c and kon and the slower second-phase decline by koff and kl",
    "(Fig. 5). Each HDV inoculation / re-inoculation (at 0, 4 and/or 12 h in the",
    "experiments) is delivered as a bolus dose into the 'virus' compartment; the",
    "deposited amount equals the estimated baseline load V0 = 10^7.9 GE/mL via",
    "bioavailability scaling of a unit dose (the paper's pulse source term R(t)).",
    "The observation is log10 serum HDV RNA (log10 GE/mL). Population parameter",
    "estimates are the Monolix SAEM maximum-likelihood values of Table 3; the",
    "model was fitted simultaneously to NRG and NRG-hNTCP mice with kl carried",
    "as a covariate for the hNTCP group.",
    sep = " "
  )

  reference <- paste(
    "Maya S, Hershkovich L, Cardozo-Ojeda EF, Shirvani-Dastgerdi E, Srinivas J,",
    "Shekhtman L, Uprichard SL, Berneshawi AR, Cafiero TR, Dahari H, Ploss A.",
    "Hepatitis delta virus RNA decline post-inoculation in human NTCP",
    "transgenic mice is biphasic. mBio. 2023;14(5):e01008-23.",
    "doi:10.1128/mbio.01008-23",
    sep = " "
  )
  vignette <- "Maya_2023_hdv_mouse"

  paper_specific_compartments <- c("virus_bound")
  paper_specific_parameters <- c("lkel_virus_bound")

  # HDV inoculation as a bolus into virus.
  dosing <- "virus"
  units <- list(
    time = "h",
    dosing = "HDV inoculation as a bolus dose into the 'virus' compartment; deposited amount = baseline load V0 (GE/mL) via unit-dose bioavailability scaling",
    concentration = "serum HDV RNA in genomic equivalents per mL (GE/mL); observation reported as log10 GE/mL"
  )

  covariateData <- list(
    STRAIN_HNTCP_TG = list(
      description = "1 = human-NTCP (hNTCP) transgenic mouse line; 0 = non-transgenic NRG mouse",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = paste(
        "Gates the loss-after-binding rate kl: kl = 0 for non-transgenic NRG mice",
        "and kl > 0 only in the hNTCP transgenic line (Maya 2023 Table 3; the",
        "fitted kl distribution kl_i = 1e-9 * exp(beta_hNTCP + eta) makes kl",
        "effectively zero for NRG). Both groups share the NRG immunodeficient",
        "background, so this column isolates the human-NTCP transgene."
      ),
      source_name = "hNTCP (transgenic vs non-transgenic group)"
    )
  )

  # Issue #482: what each ODE state holds, in what amount units, in what
  # biological matrix. Verified against Maya 2023 Fig. 5A and the model
  # equations (Fig. 5B).
  compartmentData <- list(
    virus = list(
      analyte = "free-roaming HDV virions (Vf)",
      units = "GE/mL",
      specimen = "serum",
      verified = TRUE
    ),
    virus_bound = list(
      analyte = "HDV bound non-specifically to cells (Vb)",
      units = "GE/mL",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "mouse (NRG and NRG-hNTCP transgenic; immunodeficient NOD Rag1-/- IL2Rg-null)",
    n_subjects = 50L,
    n_studies = 1L,
    age_range = "Adult mice (specific ages not tabulated).",
    weight_range = "Not reported.",
    sex_female_pct = 52,
    race_ethnicity = "Not applicable (mouse).",
    disease_state = paste(
      "HDV mono-infection without a helper virus (no HBV / HBsAg); the model",
      "describes early serum HDV RNA kinetics (clearance and non-specific",
      "binding), not productive infection or viral replication."
    ),
    dose_range = paste(
      "Intravenous HDV inoculation of 1e9 GE/mouse (single-inoculation",
      "experiments) or 1e8 GE/mouse (re-inoculation experiments), with",
      "re-inoculation at 4 or 12 h after the first injection."
    ),
    regions = "Not applicable (Princeton University, USA).",
    notes = paste(
      "Fitted simultaneously to NRG (n = 30) and NRG-hNTCP (n = 20) mice that",
      "had more than one data point per decline phase (single- and",
      "re-inoculation cohorts pooled). Immunocompetent C57BL/6 and",
      "C57BL/6-hNTCP mice were excluded from the mathematical modelling",
      "(negligible effect, smaller samples). Serum HDV RNA was quantified by",
      "RT-qPCR; the lower limit of quantification is 1,000 GE/mL. Parameters",
      "were estimated by SAEM (Monolix)."
    )
  )

  ini({
    # ========================================================================
    # Structural binding-compartment parameters (Maya 2023 Table 3; Monolix
    # SAEM maximum-likelihood population estimates, rates in 1/hour). All
    # estimated (not fixed): SE and %RSE reported in Table 3.
    # ========================================================================
    lrbase_virus <- log(10^7.9)
    label("Baseline serum HDV RNA V0 at inoculation; genomic equivalents (copies/mL)") # Table 3: Vf(0) = 7.9 log10 GE/mL (SE 0.10)
    lkon <- log(0.05)
    label("Binding on-rate of free virus to non-specific cells kon (1/h)") # Table 3: kon = 0.05 1/hour (SE 0.01)
    lkoff <- log(0.11)
    label("Dissociation off-rate of bound virus koff (1/h)") # Table 3: koff = 0.11 1/hour (SE 0.02)
    lkel_virus <- log(1.18)
    label("Clearance rate of free virus from circulation c (1/h)") # Table 3: c = 1.18 1/hour (SE 0.11); t1/2 = 35 min
    lkel_virus_bound <- log(0.07)
    label("Loss-after-binding rate kl in hNTCP mice (1/h)") # Table 3: kl = 0.07 1/hour (SE 0.04), hNTCP only; kl = 0 for NRG

    # ========================================================================
    # Inter-individual variability (Maya 2023 Table 3, 'Inter-individual
    # variability' column = Monolix omega, the SD of the random effects). For
    # kon, koff, c and kl the eta is on the natural-log (exponential) scale so
    # variance = omega^2. For the baseline the paper's eta is additive on the
    # log10 scale (Vf(0)_i = Vf0 + eta); stored here on the natural-log scale,
    # the variance is (log(10) * omega_log10)^2.
    # ========================================================================
    etalrbase_virus ~ 0.01908684 # Table 3: omega(Vf0) = 0.06 log10 units -> (log(10)*0.06)^2
    etalkon ~ 0.9801 # Table 3: omega(kon) = 0.99 -> 0.99^2
    etalkoff ~ 0.0529 # Table 3: omega(koff) = 0.23 -> 0.23^2
    etalkel_virus ~ 0.1936 # Table 3: omega(c) = 0.44 -> 0.44^2
    etalkel_virus_bound ~ 0.0049 # Table 3: omega(kl) = 0.07 -> 0.07^2 (hNTCP only)

    # ========================================================================
    # Residual (measurement) error. The paper assumes additive Gaussian error
    # on the log10 HDV RNA (log10 y_ij = log10 Vf + eps, eps ~ N(0, sigma^2);
    # Supplementary Methods). The SAEM estimate of sigma was NOT tabulated in
    # Maya 2023, so it is fixed to 0 here (between-mouse variability is carried
    # by the reported IIV). See the vignette Assumptions and deviations.
    # ========================================================================
    addSd <- fixed(0)
    label("Additive residual SD on log10 serum HDV RNA; SAEM estimate not tabulated in Maya 2023 (unitless)")
  })

  model({
    # Individual parameters (log-normal IIV; baseline on natural-log scale).
    v0 <- exp(lrbase_virus + etalrbase_virus)
    kon <- exp(lkon + etalkon)
    koff <- exp(lkoff + etalkoff)
    kel_virus <- exp(lkel_virus + etalkel_virus)
    # Loss-after-binding is present only in hNTCP transgenic mice; the covariate
    # gate makes kl exactly 0 for non-transgenic NRG mice.
    kel_virus_bound <- STRAIN_HNTCP_TG * exp(lkel_virus_bound + etalkel_virus_bound)

    # Binding-compartment ODEs (Maya 2023 Fig. 5B):
    #   dVf/dt = koff*Vb - (kon + c)*Vf + R(t)
    #   dVb/dt = kon*Vf - (koff + kl)*Vb
    # The inoculation source term R(t) is supplied as bolus dosing events into
    # the 'virus' compartment (see f(virus) below).
    d/dt(virus) <- koff * virus_bound - (kon + kel_virus) * virus
    d/dt(virus_bound) <- kon * virus - (koff + kel_virus_bound) * virus_bound

    # Each inoculation deposits the baseline load V0 (= estimated Vf(0)); a unit
    # dose in the event table is scaled to v0 by bioavailability.
    f(virus) <- v0
    virus(0) <- 0
    virus_bound(0) <- 0

    # Observation: log10 serum HDV RNA. The 1e-12 floor avoids -Inf before the
    # first inoculation seeds the compartment.
    log10_viral_load <- log10(virus + 1e-12)
    log10_viral_load ~ add(addSd)
  })
}
