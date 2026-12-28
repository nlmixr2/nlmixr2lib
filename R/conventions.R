#' nlmixr2lib convention standards
#'
#' Internal register of canonical parameter, compartment, covariate, and
#' residual-error names used by [checkModelConventions()]. The canonical
#' covariate, parameter, and compartment / metabolite-suffix lists are parsed
#' at runtime from `inst/references/covariate-columns.md`,
#' `inst/references/parameter-names.md`, and
#' `inst/references/compartment-names.md`
#' (installed as `system.file("references", "<file>.md", package = "nlmixr2lib")`),
#' so the markdown registers remain the single authoritative sources.
#' The static list below retains only structural regex constants and the
#' deprecation lists. Remaining fields mirror
#' `vignettes/create-model-library.Rmd` and the `inst/references/*.md` registers.
#'
#' @keywords internal
#' @noRd
.nlmixr2libConventionsStatic <- list(
  pkParams = c(
    "lka",
    "lcl",
    "lvc",
    "lvp",
    "lvp2",
    "lq",
    "lq2",
    "lfdepot",
    "lvmax",
    "lcl_ss",
    "lcl_time",
    "lcl_renal",
    "lcl_nonrenal",
    # K-PD / single-rate-constant elimination (primary `ini()` form
    # used when no explicit `vc` is estimated). Canonical lkel adopted
    # 2026-05-28 per the naming audit (replaces `lke`).
    "lkel",
    # Rate-constant-only multi-compartment parameterisation (primary
    # `ini()` form when the dependent variable is an amount rather than
    # a concentration, so volumes of distribution are not identifiable
    # and the inter-compartmental rate constants are the primary
    # quantities). NONMEM ADVAN4 / ADVAN11 papers report these as
    # k_23 / k_32 / k_24 / k_42 under the depot=1, central=2,
    # peripherals=3/4 numbering; the canonical nlmixr2 names treat
    # central as 1 and peripherals as 2/3 after the depot is split out.
    # Founding example: Marier_2002_tobramycin_rat_liposomal /
    # Marier_2002_tobramycin_rat_conventional (intratracheal tobramycin
    # in rats; central state carries amount in ug because the lung-
    # tissue assay output is an amount, not a concentration).
    "lk12",
    "lk21",
    "lk13",
    "lk31",
    # Canonical lag-time name. Replaces the legacy `lalag`, `llag`,
    # `ltz` forms per the 2026-05-28 naming audit.
    "ltlag",
    # Influx (plasma -> tissue ECF/CSF) and efflux (tissue -> plasma)
    # clearances used by physiological CNS-distribution popPK models
    # in which the brain/tumor extracellular fluid is parameterised as
    # a separate compartment connected to plasma central via two
    # asymmetric clearances driven by unbound drug. Used in Campagne
    # 2019 cyclophosphamide mouse CNS penetration popPK.
    "lclin",
    "lclef"
  ),
  pkBareParams = c(
    "ka",
    "cl",
    "vc",
    "vp",
    "vp2",
    "q",
    "q2",
    "kel",
    "k12",
    "k21",
    "k13",
    "k31",
    "fdepot",
    "vmax",
    "cl_ss",
    "cl_time",
    "cl_renal",
    "cl_nonrenal"
  ),
  compartments = c(
    "depot",
    "central",
    "peripheral1",
    "peripheral2",
    "effect",
    "target",
    "complex",
    "total_target",
    # Semi-physiological liver compartment used by paper-specific
    # extraction-ratio first-pass models (Xie_2019_agomelatine).
    "liver",
    # Cumulative-hazard state used by time-to-event / dropout sub-models
    # (Girard_2012_pimasertib). The state integrates the instantaneous
    # hazard so that survival = exp(-cumhaz); the source NONMEM idiom is
    # `$MODEL COMP=(CUMHAZ)` with `DADT(<cumhaz>) = HAZARD`.
    "cumhaz",
    # Renal-cortex accumulation compartment used by aminoglycoside
    # nephrotoxicity models (LlanosPaez_2017_gentamicin). Tracks drug
    # amount sequestered in the renal cortex via saturable uptake from
    # the central compartment plus first-order tubular reabsorption back
    # out (Rougier 2003 / Croes 2011 mechanism).
    "renal_cortex",
    # Cerebrospinal-fluid (CSF) and interstitial-fluid (ISF) physiologic
    # compartments used by mechanistic mAb / target-mediated disposition
    # models with multiple body-fluid distribution volumes
    # (Perez-Ruixo_2025_posdinemab).
    "csf",
    "isf",
    # Anatomic brain-region compartments used by mAb brain-distribution
    # PK models (Grimm_2023_trontinemab, Grimm_2023_gantenerumab). Each
    # state holds the extracellular drug concentration in the named
    # region; total brain concentration including residual plasma is
    # derived as `Cbrain_<region>` in model().
    "cerebellum",
    "hippocampus",
    "striatum",
    "cortex",
    "choroid_plexus",
    # Gallbladder / biliary recirculation compartment used by
    # enterohepatic-circulation (EHC) popPK models (Ide_2009_pravastatin
    # and similar). Drug accumulates from the central compartment via
    # biliary excretion (k12) and re-enters central after a delay
    # (k21 gated by gallbladder-emptying time tg), producing the
    # characteristic second-peak phenomenon.
    "gallbladder",
    # Soluble vascular endothelial growth factor receptor 2 (sVEGFR2)
    # plasma compartment used by indirect-response biomarker PD models
    # for angiogenesis inhibitors (Ait-Oudhia 2016, Hansson 2013a).
    "svegfr2",
    # Tumor volume / size compartment used by tumor growth inhibition
    # (TGI) models in oncology (Ait-Oudhia 2016, NA_NA_sunitinib,
    # Schindler 2016, Wilbaux 2015 and similar).
    "tumor",
    # Endogenous plasma metabolic species used by glucose / lactate
    # turnover sub-models with drug-stimulated production (Oualha 2014
    # epinephrine: glucose zero-order production is stimulated by Ep
    # via an Emax function, and lactate is produced at the rate of
    # glucose elimination and itself first-order eliminated). Each
    # state holds a concentration (mmol/L) rather than an amount,
    # mirroring the source paper's mass-balance parameterisation.
    "glucose",
    "lactate",
    # Plasma non-esterified fatty acids (NEFA / free fatty acids) used
    # by lipid-turnover PD models with feedback control (Ahlstrom 2010:
    # NiAc inhibits hydrolysis of TG to NEFA; NEFA formation is also
    # suppressed by a moderator transit chain (precursor1..precursor8)
    # representing insulin-like delayed feedback, with a NiAc-independent
    # capillary release term setting the lower physiological limit).
    # State holds a concentration (mmol/L) rather than an amount.
    "nefa",
    # Purine metabolism PD compartments used by semi-mechanistic
    # xanthine / uric-acid turnover models (Hill-McManus 2017
    # doi:10.1111/bcp.13427). `xanthine` and `urate` hold serum amounts
    # (mg); `xanthine_urine` and `urate_urine` hold cumulative urinary
    # excretion amounts (mg) integrated from CLX / CLUA renal-clearance
    # outflows for direct comparison with 24-h urinary collection data.
    "xanthine",
    "urate",
    "xanthine_urine",
    "urate_urine",
    # Kinetic-pharmacodynamic (K-PD) body amount compartment used when
    # the source paper drives a PD response from a dose-to-effect K-PD
    # construct rather than from measured plasma concentrations. Drug
    # amount accumulates from each dose event and decays first-order at
    # rate `kel`; the canonical PK-elimination parameter `lkel` is
    # reused (no parallel `lke_kpd`). Suffix `_kpd` disambiguates from
    # the absorption `depot`. Founding example:
    # deVriesSchultink_2018_anthracycline_troponinT (anthracycline
    # K-PD driving the troponin T direct-effect equation).
    "depot_kpd"
  ),
  # Bare numbered chains (transit / effect / precursor / lat / dar /
  # depot / erythrocytes / reticulocytes / mch / moderator / caseum) and
  # metabolite-suffixed
  # compartments are validated separately via .matchesCompartment() so
  # that the registered metabolite list can be honored at runtime; this
  # static regex covers only the numbered-chain patterns. `depot[0-9]+`
  # accommodates parallel-absorption models with two or more depots.
  # `erythrocytes[0-9]+` / `mch[0-9]+` are the paired erythrocyte-age
  # and corpuscular-hemoglobin chains of semi-mechanistic erythropoiesis
  # models; `reticulocytes[0-9]+` is the reticulocyte age-transit chain
  # that sits one stage upstream of `erythrocytes[0-9]+` in the same
  # cascade; `moderator[0-9]+` is the Gabrielsson-Hjorth moderator
  # (tolerance) chain. `caseum[0-9]+` is the catenary chain of concentric
  # rings of the necrotic caseous core of a tuberculosis granuloma,
  # numbered outward-to-inward from the outer caseum edge. `hb[0-9]+` is
  # the hemoglobin-concentration age-transit chain: equal-transit-time
  # bins whose transit times sum to the mature red-cell lifespan and whose
  # bin sum is total hemoglobin. It is the collapsed single-state form of
  # the paired `erythrocytes[0-9]+` * `mch[0-9]+` product, used when a
  # paper carries hemoglobin per age bin directly rather than a cell count
  # and a per-cell content. `bile_transit[0-9]+` is the Bischoff (1971) /
  # Harrison and Gibaldi (1977) bile-duct delay chain of enterohepatic
  # recycling models; it carries its own prefix rather than reusing the
  # absorption `transit[0-9]+` because a model with enterohepatic recycling
  # normally also carries an oral absorption chain, and the two would
  # collide. `lumped[0-9]+` is an aggregate state of a proper-lumped linear
  # system (Dokoumetzidis-Aarons lumping, K_hat = M K M+): the role is fixed
  # but the membership is model-specific, so the pooled original states are
  # recorded in the model's `description`. Founding example
  # Pan_2019_fentanyl_lumped_a.
  # The optional `_slow` / `_fast` qualifier registers the dual-rate
  # effect-delay cascade families (`effect_slow<n>` / `effect_fast<n>`):
  # two parallel first-order lag chains of different speed whose terminal
  # members are summed to form one PD driver. It is a qualifier rather
  # than a separate prefix because both chains are the same kind of state,
  # distinguished only by their rate constant. Founding example
  # Dings_2026_cafedrine_theodrenaline_ephedrine.
  #
  # NOTE TO FUTURE MERGES: this one line has now been silently NARROWED
  # twice by `-X theirs`, because a branch cut from an older main carries
  # a shorter prefix list and wins the conflict. Both times the loss was
  # invisible to the register verifiers and caught only by the
  # enumerating test in test-checkModelConventions.R. When resolving a
  # conflict here, take the UNION of every prefix and every qualifier;
  # never take one side wholesale.
  compartmentRegex = paste0(
    "^(bile_transit|transit|effect|precursor|lat|depot|erythrocytes|",
    "reticulocytes|mch|moderator|caseum|hb|lumped|prol)(_slow|_fast)?[0-9]+$"
  ),
  # Membrane-limited PBPK sub-compartment pattern: paper-prefix +
  # spelled-out organ name. Recognises the recurring `<sub>_<organ>`
  # shape used in Shah 2012 mAb PBPK and Parhiz 2024 mRNA-LNP
  # extractions (bc / eu / eb / fr / is / int / mrna / luc prefixes).
  # `bound_` registers the saturable bound / protein-complexed pool that
  # sits alongside the free pool in a tissue-binding PBPK (Campbell 2023
  # manganese). Longer organ alternatives precede their prefixes so the
  # anchored alternation matches `brain_globus_pallidus` and not `brain`.
  pbpkSubCompartmentRegex = "^(bc|eu|eb|fr|is|int|cell|mrna|luc|bound|memvas|memvasfr1|memvasfr2|memvasns|memint|memintfr1|memintfr2|memintns|endoearly|endoearlyfr1|endoearlyfr2|endosort|endosortfr1|endosortfr2|endorecyc|endorecycfr1|endorecycfr2|fcrnmemvas|fcrnmemint|fcrnendoearly|fcrnendosort|fcrnendorecyc)_(liver|lung|kidney|spleen|heart|muscle|skin|adipose|bone|brain_globus_pallidus|brain_olfactory_bulb|brain_cerebellum|brain|pituitary|small_intestine|large_intestine|pancreas|thymus|portal|remainder|other|hepatic|fat|rapidly_perfused|slowly_perfused|venous|arterial|urine|gut|tumor|stomach)$", # nolint: line_length_linter.
  # DAR-numbered ADC isoform compartments (`dar0_central`,
  # `dar4_peripheral1`, ...).
  darCompartmentRegex = "^dar[0-9]+_(central|peripheral[0-9]?)$",
  # Target species in physiologic body-fluid or named peripheral
  # compartments (e.g., target_csf, target_isf, target_peripheral,
  # target_peripheral1, complex_csf, complex_isf, complex_peripheral).
  targetLocationRegex = "^(target|complex)_(csf|isf|peripheral[0-9]?)$",
  # Bacterial subpopulation states for semi-mechanistic time-kill / HFIM
  # PK-PD models. Subpopulations are named by spelled-out resistance
  # phenotype `bact_<phenotype>` where <phenotype> is one of
  # `susceptible` / `intermediate` / `resistant`. For combination-therapy
  # (N-drug) models the joint per-drug status is a spelled-out compound
  # `bact_<drug1pheno>_<drug2pheno>[_<drug3pheno>...]` (drug order = the
  # model's drug order); the number of phenotype tokens equals the number
  # of drugs, so the pattern is open-ended rather than capped at two. An
  # optional trailing digit indexes the Bulitta / Wicha
  # two-state bacterial life cycle (1 = vegetative / resting, 2 =
  # replicating). The phenotype words are required to be spelled out in
  # full (no `s`/`i`/`r` abbreviations) so the state names are
  # self-documenting. Used by Garonzik_2016_daptomycin (single-drug:
  # bact_susceptible1/2, bact_intermediate1/2, bact_resistant1/2),
  # Rees_2018_meropenem_ciprofloxacin and
  # Landersdorfer_2018_imipenem_tobramycin (two-drug, converging to
  # bact_susceptible_susceptible1/2, bact_resistant_intermediate1/2,
  # bact_intermediate_resistant1/2), and
  # Mahadevan_2026_polymyxinB_meropenem_fosfomycin_* (three-drug, e.g.
  # bact_intermediate_resistant_resistant1/2). The scheme is documented in
  # inst/references/compartment-names.md.
  bacterialSubpopRegex = "^bact_(susceptible|intermediate|resistant)(_(susceptible|intermediate|resistant))*[0-9]*$",
  # Intracellular drug / active-metabolite pools inside red blood cells,
  # carried as ODE states in concentration units (e.g. umol/L). Named
  # `rbc_<analyte>` where <analyte> is the measured species inside the
  # erythrocyte: `rbc_mtx` (methotrexate polyglutamates), `rbc_tgn`
  # (6-thioguanine nucleotides). Deliberately NOT routed through
  # registeredMetabolites, because the analyte is frequently the PARENT
  # drug (methotrexate) rather than a metabolite, and recording a parent
  # drug in the metabolite register would mislead later readers of that
  # list. Distinct from the `erythrocytes` canonical, which is a red-cell
  # COUNT pool (cells/L), not an intracellular drug concentration.
  # Founding examples: Gebhard_2023_methotrexate,
  # Gebhard_2023_mercaptopurine, Gebhard_2023_mercaptopurine_anc.
  # Documented in inst/references/compartment-names.md.
  rbcCompartmentRegex = "^rbc_[a-z0-9]+$",
  # Method-of-lines spatial discretisation slabs of a single tissue.
  # rxode2 solves ODEs only, so a paper that writes transport through a
  # tissue as a diffusion PDE (Fick's second law across an epithelium of
  # finite thickness) is encoded by dividing the spatial coordinate into N
  # equal slabs, one ODE state each. The `_slab` element states explicitly
  # that the numbering indexes numerical discretisation elements of ONE
  # tissue rather than N distinct anatomical structures, and the
  # `<tissue>_` stem lets the family compose with any tissue (buccal,
  # nasal, skin, airway epithelium) without registering a new chain prefix
  # per paper. Validated by regex rather than an enumerated list because
  # the slab count is a per-model numerical choice. Founding example:
  # Salehi_2025_nicotine_pbpk (buccal_slab1..buccal_slab20 across a
  # 1.75 mm effective buccal epithelium). Documented in
  # inst/references/compartment-names.md.
  slabCompartmentRegex = "^[a-z][a-z_]*_slab[0-9]+$",
  # Vessel-branching generations of an organ's vasculature. A PBPK model
  # that resolves each organ's vascular tree into the N generations of a
  # bifurcating network (main artery -> capillary -> main vein) carries one
  # vascular pool and one endothelial-cell bound pool per generation:
  # `<organ>_vas_gen<n>` and `<organ>_ec_gen<n>`, using the registered
  # `vas` / `ec` organ sub-pool suffixes. `gen` states that the index is a
  # vessel-branching generation rather than a compartment ordinal. Validated
  # by regex because the generation count is a per-model choice of tree
  # depth. Founding example: Glass_2022_icam1Nanoparticle_branched_mouse
  # (32 generations x 7 organs). Documented in
  # inst/references/compartment-names.md.
  vascularGenerationRegex = "^[a-z][a-z_]*_(vas|ec)_gen[0-9]+$",
  observationVar = "Cc",
  # Canonical PD-output form for a landmark exposure-response model whose
  # dependent variable is an event PROBABILITY in [0, 1] rather than a
  # concentration: `prob_<endpoint>`. Accepted as a single-output
  # observation variable by .checkObservation(); deliberately NOT added to
  # the compartment register, because these models carry no ODE state --
  # the probability is an algebraic function of a scalar exposure metric
  # and baseline covariates, evaluated once per subject.
  #
  # Validated by regex rather than an enumerated list, following the
  # slabCompartmentRegex precedent above, because the endpoint token is a
  # per-paper clinical definition rather than a member of a closed set.
  # Enumerating it drifted in practice: 31 names had been registered
  # one-per-paper in compartment-names.md while 9 more were in use
  # unregistered, so every new landmark-ER extraction carried a spurious
  # "not canonical" warning until someone hand-added its endpoint.
  # Per-endpoint H3 entries in inst/references/compartment-names.md remain
  # the place to document what an endpoint MEANS (and how it differs from
  # a same-named concentration state); the checker simply no longer gates
  # on that documentation existing.
  #
  # `Cc` is NOT an acceptable alternative spelling here: per PR 512, `Cc`
  # names the central-compartment drug concentration, and a probability is
  # not one -- renaming would also break the units$concentration metadata
  # these models rely on. Maintainer ruling 2026-09-11.
  # Founding example: Shin_2014_sevoflurane (prob_roc, the entry that
  # founded the shape). Documented in inst/references/compartment-names.md.
  # Each underscore must separate non-empty lowercase tokens, so a trailing
  # underscore or a doubled `__` is rejected rather than quietly canonical.
  probOutputRegex = "^prob_[a-z](_?[a-z0-9]+)*$",
  # propSd and addSd are the canonical proportional and additive
  # residual-error SDs; expSd is the log-scale residual SD used with
  # `~ lnorm(...)`. powExp is the power-error exponent `b` in a power
  # residual model `Cc ~ pow(propSd, powExp)` (residual SD = propSd *
  # f^powExp), used by popPK papers that report a power error model
  # (Tod 1998 amikacin). It is a residual-error-structure parameter,
  # not a deviant SD name.
  residualError = c("propSd", "addSd", "expSd", "powExp"),
  transformPrefixes = c("l", "logit", "probit"),
  # Covariate-effect names match e_<cov>(_<continuation>)+_<param>.
  # The pattern accepts up to 6 underscore-separated tokens after the
  # leading "e_" to accommodate compound covariates (RACE_BLACK,
  # ADA_POSITIVE, FORM_CHO_PHASE2). Semantic interpretation of the
  # trailing tokens is handled by .classifyCovEffect().
  covEffectPattern = "^e_[A-Za-z0-9]+(_[A-Za-z0-9]+){1,5}$",
  # Lowercase paper / payload names allowed as a third-token suffix on
  # parameters and compartments for a non-parent species. The set is
  # extended whenever a new ADC payload, target binding partner, or
  # secondary-analyte appears in a model. Keep mutually disjoint from
  # pkBareParams and clComponents to preserve covariate-effect
  # disambiguation.
  registeredMetabolites = c(
    "mmae",
    "dxd",
    "sn38",
    "dm4",
    "medm4",
    "mcmmaf",
    "complex",
    "ige",
    "il1b",
    "tab",
    "nab",
    "dar0",
    "dar1",
    "dar2",
    "dar3",
    "dar4",
    "dar5",
    "dar6",
    "dar7",
    "dar8",
    # Small-molecule metabolites of agomelatine (Xie 2019): 3-hydroxy
    # and 7-desmethyl. Suffixes start with a digit; this is fine
    # because the convention check matches on `endsWith(name, "_<metab>")`
    # rather than treating the metabolite name itself as an R identifier.
    "3oh",
    "7dm",
    # N-desmethyl-bedaquiline metabolite (M2) of bedaquiline
    # (Svensson 2016 DDMODEL00000219).
    "m2",
    # Positional "metabolite 20" designator: hydroxyabemaciclib
    # (LSN3106726), the M20 active metabolite of abemaciclib (Chigutsa
    # 2020 doi:10.1002/psp4.12544). `endsWith(name, "_m20")` does not
    # match `_m2`, so the two suffixes stay distinct.
    "m20",
    # Positional "metabolite 1" designator, for papers whose own
    # nomenclature for the first-named metabolite IS "M1". Two current
    # users: the G-037720 metabolite (M1) of ipatasertib, formed mainly
    # by CYP3A4-mediated metabolism and pharmacologically active (2- to
    # 4-fold less potent than the parent; Yoshida 2021
    # doi:10.1002/jcph.1942), and O-desmethyltramadol (M1), the
    # CYP2D6-derived active metabolite of tramadol that carries its
    # mu-opioid analgesia (Lee 2019 doi:10.2147/DDDT.S199574). The
    # suffix is scoped PER MODEL FILE -- `central_m1` means whichever
    # M1 that file's parent forms -- so the same positional label can
    # serve several drugs, exactly as `m2` does for bedaquiline above.
    # Prefer a chemical-abbreviation suffix (`deaq`, `dcq`, `mhd`,
    # `desbutlum`, ...) when the source paper names the metabolite
    # chemically rather than positionally.
    "m1",
    # Endoxifen (4-hydroxy-N-desmethyltamoxifen), the major active
    # metabolite of tamoxifen -- Ter Heine 2014.
    "endx",
    # Lidocaine sequential metabolites (DDMODEL00000281, NA_NA_lidocaine):
    # MEGX = monoethylglycinexylidide (LID -> MEGX via CYP1A2/3A4),
    # GX   = glycinexylidide (MEGX -> GX), and 2,6-XYL = 2,6-xylidide
    # (LID -> 2,6-XYL minor pathway). Each metabolite is a separate
    # central compartment with its own apparent volume in the source's
    # ADVAN5 parent + 3-metabolite structure.
    "megx",
    "gx",
    "xyl",
    # 4-Guanidinobenzoic acid, the terminal inactive metabolite of camostat
    # mesylate, formed from the active metabolite GBPA (FOY-251) by
    # arylesterase -- Kim 2023 doi:10.3390/pharmaceutics15092357. Camostat
    # itself is never measured, so GBPA takes the bare canonical names as the
    # model's parent analyte and only GBA carries a suffix; a "gbpa" suffix is
    # deliberately not registered. Distinct from the human gene symbol GBA
    # (glucocerebrosidase) -- this list holds analyte suffixes only.
    "gba",
    # Morphine-3-glucuronide and morphine-6-glucuronide, the two major
    # glucuronide metabolites of morphine -- Knibbe 2009 DDMODEL00000248.
    "m3g",
    "m6g",
    # Phase-II conjugates: glucuronide (gluc) and sulphate (sulf).
    # Used for paracetamol-glucuronide / paracetamol-sulphate plasma
    # metabolite compartments in Allegaert 2015 (DDMODEL00000267).
    "gluc",
    "sulf",
    # Paracetamol (APAP) phase-II conjugate metabolites -- APAP-glucuronide
    # ("apapg") and APAP-sulphate ("apaps") used in the Cook 2016 newborn
    # model (DDMODEL00000271).
    "apapg",
    "apaps",
    # Colistin, the active polymyxin generated in vivo by hydrolysis of
    # the prodrug colistimethate sodium (CMS). Used as a metabolite
    # suffix in parent-prodrug CMS / metabolite-active-drug colistin
    # popPK models (Leuppi-Taegtmeyer 2019 DDMODEL00000295).
    "col",
    # Dihydroartemisinin, the active metabolite of artesunate
    # (Birgersson 2019 DDMODEL00000297).
    "dha",
    # Desethylamodiaquine (DEAQ), the principal CYP2C8-derived
    # antimalarial-active metabolite of amodiaquine. Used as a
    # metabolite suffix in joint parent-plus-metabolite popPK models
    # (Ali 2018 doi:10.1128/AAC.02193-17).
    "deaq",
    # Desethylchloroquine (DCQ), the principal antimalarial-active
    # metabolite of chloroquine. Used as a metabolite suffix in joint
    # parent-plus-metabolite popPK models
    # (Hoglund 2016 doi:10.1186/s12936-016-1181-1).
    "dcq",
    # Hydroxy-itraconazole (OH-ITZ), the major active metabolite of
    # itraconazole produced by CYP3A4 hydroxylation. Used as a metabolite
    # suffix in parent + metabolite simultaneous popPK models
    # (Hennig 2006 Clin Pharmacokinet 45(11):1099-1114; Hennig 2007 BJCP
    # 63(4):438-450).
    "ohi",
    # Doxorubicinol, the C-13 alcohol metabolite of doxorubicin
    # (Kunarajah 2017 paediatric oncology popPK/PD model).
    "doxol",
    # Daunorubicinol (DOL), the C-13 alcohol metabolite of
    # daunorubicin formed primarily by carbonyl reductase 1 (CBR1)
    # in adult AML patients (Varatharajan 2016 Cancer Chemother
    # Pharmacol 78(5):1051-1058 doi:10.1007/s00280-016-3166-8).
    "dol",
    # 25-O-desacetyl rifabutin, the primary active metabolite of
    # rifabutin formed by arylacetamide deacetylase (Hennig 2015
    # AAC doi:10.1128/AAC.01195-15).
    "desrbn",
    # AZ5104 (N-desmethyl osimertinib), an active EGFR-inhibitor
    # metabolite of osimertinib formed predominantly via CYP3A4/5
    # (Brown 2017 BJCP 83(6):1216-1226 doi:10.1111/bcp.13223).
    "az5104",
    # N-desmethyl-selumetinib (also reported as the active selumetinib
    # metabolite, ~3-5-fold more potent for MEK1 inhibition than the
    # parent), formed by oxidative N-demethylation of selumetinib
    # (Patel 2017 CPT Pharmacometrics Syst Pharmacol 6(5):305-314
    # doi:10.1002/psp4.12175).
    "ndsel",
    # Capecitabine sequential metabolites (Urien 2005
    # doi:10.1007/s10928-005-0018-2): 5'-DFCR (5'-deoxy-5-
    # fluorocytidine, formed in the liver by carboxylesterase from
    # capecitabine), 5'-DFUR (5'-deoxy-5-fluorouridine, formed from
    # 5'-DFCR by cytidine deaminase in liver and tumour cells), and
    # 5-FU (5-fluorouracil, formed from 5'-DFUR by thymidine
    # phosphorylase preferentially in tumour tissue). Each metabolite
    # has its own central compartment with apparent volume fixed to
    # 1 L (only output rate constants K23, K34, K40 are identifiable
    # in the source NONMEM ADVAN6 fit).
    "dfcr",
    "dfur",
    "5fu",
    # AS(N-1)3' truncated antisense strand of GalNAc-conjugated
    # siRNAs (givosiran and other galnac-siRNA conjugates), formed
    # by removal of the 3'-terminal nucleotide from the antisense
    # strand. Treated as the active metabolite that is equipotent
    # with the parent in terms of RISC loading and target mRNA
    # silencing (Ayyar 2024 doi:10.1016/j.xphs.2023.10.026).
    "asn1",
    # 10-monohydroxy derivative (MHD, also "10-hydroxy-carbazepine"),
    # the primary active metabolite of oxcarbazepine produced by
    # cytosolic arylketone reductases (Rodrigues 2017 BJCP
    # doi:10.1111/bcp.13392).
    "mhd",
    # Teriflunomide (A77 1726), the active metabolite of the prodrug
    # leflunomide, in parent + metabolite models where leflunomide keeps
    # the bare canonical names (Hopkins 2015 doi:10.1002/psp4.46).
    "teriflunomide",
    # Naloxone as a co-administered SECOND ANALYTE (not a metabolite) in
    # mechanistic opioid-overdose-reversal PK-PD models. Yang 2024
    # (doi:10.1002/psp4.13215) couples an opioid agonist -- the parent,
    # which keeps the unsuffixed canonical names -- to a full naloxone
    # PK model (depot_naloxone, transit1..3_naloxone, central_naloxone,
    # peripheral1_naloxone, effect_naloxone; lcl_naloxone, lvc_naloxone,
    # lktr_naloxone, lke0_naloxone, lec50_naloxone) that competes with
    # the agonist at the mu-opioid receptor. One suffix covers all four
    # of that paper's opioid pairings, whereas making naloxone the
    # parent would have required four (buprenorphine / morphine /
    # fentanyl / carfentanil). Founding examples:
    # Yang_2024_naloxone_buprenorphine, Yang_2024_naloxone_morphine,
    # Yang_2024_naloxone_fentanyl, Yang_2024_naloxone_carfentanil.
    "naloxone",
    # Heptadecanoic acid (HA, C17:0) as a co-administered SECOND ANALYTE
    # (not a metabolite of the parent) in the malabsorption blood test
    # (MBT). Mascarenhas 2015 (doi:10.1002/jcph.484) simultaneously fits
    # two odd-chain fatty acids: pentadecanoic acid (PA, C15:0) -- the
    # parent, which keeps the unsuffixed canonical names -- and
    # heptadecanoic acid, liberated by pancreatic-lipase hydrolysis of
    # the co-administered triglyceride triheptadecanoic acid (THA).
    # The paper's own abbreviation "ha" is NOT usable as the suffix
    # because `_ha` is already the hepatic-artery suffix throughout the
    # PBPK models (q_ha, fq_ha, qp_ha, qg_ha, fco_ha across 32 files);
    # adopting it would make `q_ha` ambiguous between hepatic-artery
    # blood flow and a heptadecanoic-acid clearance. Maintainer ruling
    # (2026-08-26).
    # Founding example: Mascarenhas_2015_pentadecanoic_triheptadecanoic.
    "hepta",
    # Stereo-isomer (R / S) suffixes for enantiomer-resolved popPK
    # models in which both enantiomers are followed in plasma but no
    # interconversion is modelled (e.g. Valitalo 2017 ketorolac BJCP
    # doi:10.1111/bcp.13311). Treated as "non-parent analyte" suffixes
    # under the same registry as metabolites; neither enantiomer is the
    # parent.
    "r",
    "s",
    # Roflumilast N-oxide, the active metabolite of roflumilast that
    # contributes about 90% of total PDE4 inhibitory activity (tPDE4i).
    # Used as a metabolite suffix in parent-plus-metabolite popPK models
    # where parent (roflumilast) and metabolite (N-oxide) are fitted
    # jointly but with independent apparent absorption parameters
    # (Lahu 2010 doi:10.2165/11536600-000000000-00000).
    "noxide",
    # Combined acetaminophen cysteine + mercapturate compartment used by
    # CYP2E1-oxidation popPK models that lump the two oxidation
    # metabolites (acetaminophen cysteine and acetaminophen mercapturate)
    # into a single observation compartment because the two species are
    # in rapid equilibrium with overlapping disposition (van Rongen 2016
    # Clin Pharmacokinet doi:10.1007/s40262-015-0357-0).
    "cysmer",
    # Glucarpidase (CPG2), the bacterial carboxypeptidase G2 enzyme
    # given as a rescue therapy after high-dose methotrexate (MTX). Not
    # a metabolite of MTX but a co-administered perpetrator that
    # enzymatically hydrolyzes the substrate; the suffix marks the
    # non-parent species in 2-drug PK/PD models (Kimura 2023
    # doi:10.21873/anticanres.16351).
    "cpg2",
    # Idarucizumab, the humanized monoclonal antibody fragment given as a
    # specific reversal agent for the direct thrombin inhibitor dabigatran.
    # Not a metabolite but a co-administered antagonist that binds
    # dabigatran; the suffix marks the non-parent species in the 2-drug
    # dabigatran / idarucizumab PK/PD models (Eaton 2026
    # doi:10.1177/02676591251406086). Matches the parameter stem already
    # used by the shipped Eaton_2025_dabigatran_sheep.R (lkel_ida etc.).
    "ida",
    # 3-N-acetyl-3,4-diaminopyridine (3-Ac DAP), the inactive N-acetyl
    # metabolite of 3,4-diaminopyridine (amifampridine) free base
    # produced by N-acetyltransferases. Used in parent-plus-metabolite
    # popPK models for amifampridine in patients with Lambert-Eaton
    # myasthenia (Thakkar 2017 doi:10.1002/psp4.12218).
    "acdap",
    # H4 (active thiol) metabolite of clopidogrel: the pharmacologically
    # active species responsible for P2Y12 receptor inhibition, formed
    # via sequential CYP-mediated oxidation of clopidogrel (CYP2C19 is
    # the dominant isoform for the second oxidation step). The "H4"
    # designator refers to the H4 stereoisomer specifically, which is
    # the antiplatelet-active diastereomer. Used in parent-plus-
    # metabolite popPK models (Danielak 2017 doi:10.1007/s00228-017-2334-z).
    "h4",
    # Desbutyl-lumefantrine (DLF), the pharmacologically active
    # N-desbutyl metabolite of lumefantrine produced by CYP3A4 and
    # subsequently conjugated by a UDP-glucuronosyltransferase isoform.
    # Lumefantrine less a butyl group (C4H8), so MW 472.83 against 528.94,
    # giving a molar correction of 0.8939 on the mass flux leaving the
    # lumefantrine central compartment in joint parent-metabolite models.
    # Registered with Ding_2026_lumefantrine.R; Hoglund_2015_lumefantrine.R
    # had been using the `_desbutlum` suffix already, so registering the
    # name also clears that file's pre-existing compartment and
    # residual-error warnings rather than introducing a new spelling --
    # the same situation that registered `deaq` alongside
    # Ding_2024_amodiaquine.R.
    "desbutlum",
    # Mycophenolic acid glucuronide (MPAG, the 7-O-glucuronide phase II
    # metabolite of mycophenolic acid produced by UGT1A9 and UGT2B7).
    # MPAG is the major plasma metabolite of mycophenolic acid after
    # mycophenolate mofetil (MMF) dosing in renal transplant recipients.
    # Used in parent-plus-metabolite popPK models with explicit competitive
    # protein binding and enterohepatic recirculation
    # (de Winter 2009 doi:10.1007/s10928-009-9136-6).
    "mpag",
    # Asunaprevir (ASV, BMS-650032), the NS3/4A protease-inhibitor direct-
    # acting antiviral (DAA) used as the second drug in the Wang 2018
    # daclatasvir + asunaprevir integrated PK/VD model for genotype-1
    # chronic hepatitis C. Asunaprevir is not a metabolite of daclatasvir
    # but is co-administered alongside it; the suffix marks the non-parent
    # drug under the same multi-drug naming convention used by deKock 2017
    # sulfadoxine + pyrimethamine (where pyrimethamine carries the `pyra`
    # suffix and sulfadoxine is the unsuffixed parent). The Wang 2018
    # model uses daclatasvir as the unsuffixed parent (mentioned first in
    # the paper's title, the lead NS5A inhibitor in the regimen) and
    # asunaprevir with `_asv` everywhere
    # (depot_asv, central_asv, peripheral1_asv, effect_asv, Cc_asv,
    # lka_asv, lcl_asv, etc.).
    "asv",
    # CDB-4453, the active monodemethylated metabolite of telapristone
    # (CDB-4124) formed by N-demethylation on the C-17 side chain. Used
    # in the Morris 2011 parent (telapristone) + metabolite (CDB-4453)
    # popPK model where the metabolite apparent volume V3/F is fixed
    # to 1 L for identifiability (Morris 2011 doi:10.1208/s12248-011-9304-7).
    "cdb4453",
    # Modafinil acid (2-[(diphenylmethyl)sulfonyl]acetic acid), the
    # principal carboxylic-acid metabolite of modafinil formed via
    # esterase / amidase hydrolysis. Used as a metabolite suffix in
    # parent + metabolite simultaneous popPK models
    # (Wu 2012 Acta Pharmacol Sin 33:1401-1408 doi:10.1038/aps.2012.124).
    "mfa",
    # 7-Hydroxy-methotrexate (7-OH-MTX), the principal circulating
    # metabolite of methotrexate formed by aldehyde-oxidase-mediated
    # 7-hydroxylation in the liver. Used as a metabolite suffix in
    # parent + metabolite joint popPK models for high-dose methotrexate
    # therapy (Joerger 2006 Br J Clin Pharmacol 62(1):71-80
    # doi:10.1111/j.1365-2125.2005.02513.x).
    "7ohmtx",
    # AC886, the pharmacologically active metabolite of quizartinib
    # (an N-desalkyl derivative formed predominantly via CYP3A4).
    # AC886 is roughly equipotent with the parent for FLT3-ITD
    # inhibition and circulates at comparable exposure, so it is
    # followed as a second analyte in joint parent + metabolite popPK
    # models (Vaddady 2024 doi:10.1111/cts.70074). Maintainer ruling.
    "ac886",
    # adADT (acetylated dADT), the N-acetylated and only marginally
    # anthelminthically active metabolite of dADT (deacetylated
    # amidantel). dADT is itself the active degradation product of the
    # prodrug tribendimidine, which hydrolyses non-enzymatically in the
    # gut and is never measured; following the `gba` precedent above,
    # dADT therefore takes the bare canonical names as the model's
    # parent analyte and only adADT carries a suffix, so a "dadt"
    # suffix is deliberately NOT registered (it would also collide
    # visually with NONMEM's DADT derivative syntax). Founding example:
    # Vanobberghen_2016_tribendimidine (doi:10.1128/AAC.00655-16).
    "adadt",
    # Norfloxacin, one of the two main metabolites of pefloxacin (formed by
    # N-demethylation) and a marketed fluoroquinolone in its own right, so
    # the suffix serves both parent + metabolite extractions in which
    # pefloxacin is the parent and any future model in which norfloxacin is
    # a sibling drug. Parallels the registered `cipro` suffix, which carries
    # ciprofloxacin in exactly that dual role. Founding example:
    # Bulitta_2019_pefloxacin (doi:10.3390/pharmaceutics11070323).
    "norflox",
    # Pefloxacin N-oxide, the second main metabolite of pefloxacin. A
    # separate suffix is required because the registered `noxide` is scoped
    # to roflumilast N-oxide; an N-oxide suffix is only meaningful when it
    # names its parent, so the pattern is <modifier><parent-stem> following
    # `ohcla` (14-OH-clarithromycin) and `norfluox` (norfluoxetine).
    # Founding example: Bulitta_2019_pefloxacin.
    "noxpeflox"
  ),
  # Suffixes allowed for multi-component CL parameters. `_ss` denotes
  # the steady-state arm; `_time` the time-varying decay arm; `_renal`
  # the glomerular-filtration / tubular-secretion arm; `_nonrenal` the
  # non-renal (hepatic / metabolic / extra-renal) arm (e.g. Jonckheere
  # 2019 cefepime: CL_total = CL_renal + CL_nonrenal); `_hemodialysis`
  # the intermittent-hemodialysis extracorporeal arm gated by the
  # HEMODIALYSIS covariate (e.g. Veinstein 2013 gentamicin: CL_total =
  # CL + CL_HD); `_dialysis` the broader continuous / general dialysis
  # extracorporeal arm (e.g. Eyler 2014 ertapenem: CL_total = CLS +
  # DIAL * CLdial for CVVHD/CVVHDF); `_crrt` the continuous-RRT
  # extracorporeal arm specifically, gated by RRT_CRRT_ACTIVE and
  # scaled by RRT_CRRT_EFFLUENT_FLOW (e.g. Zurawska 2026 piperacillin,
  # which carries `_crrt` and `_hemodialysis` as two separate arms in
  # one model). Maintainer ruling: `_crrt` is adopted now and the
  # follow-up question of renaming the whole family onto the covariate
  # register's RRT_<MODALITY>_<KIND> shape -- which would also fold the
  # older, near-duplicate `_dialysis` suffix in -- is left for a separate
  # decision.
  # `_ccpd` and `_capd` are the two PERITONEAL-dialysis arms: continuous
  # cycler-assisted peritoneal dialysis and continuous ambulatory
  # peritoneal dialysis respectively, gated by RRT_CCPD_ACTIVE /
  # RRT_CAPD_ACTIVE. They are separate tokens rather than one peritoneal
  # arm because the two exchange schedules clear drug at materially
  # different rates through the same membrane -- Patel 2015 estimates
  # 0.319 vs 0.170 L/h/70 kg for oseltamivir carboxylate, a 1.9-fold
  # difference -- so a single coefficient cannot stand in for both.
  # Maintainer ruling.
  # `_hemoadsorption` the extracorporeal HEMOADSORPTION (hemoperfusion /
  # sorbent-cartridge) arm, gated by HEMOADSORB_ACTIVE (e.g. Leber 2023,
  # CL_total = CL + CLmax * (1 - adsorbed / Amax)). A distinct
  # modality from `_hemodialysis` and `_crrt`: it removes solute by
  # sorbent binding rather than diffusion or convection, so it
  # saturates and has no dialysate or effluent flow.
  #
  # NOTE TO FUTURE MERGES: this vector is the SECOND in this file to be
  # silently narrowed by `-X theirs` (see `compartmentRegex` above). A
  # branch cut from an older main carries a shorter component list and
  # wins the conflict, so `ccpd`/`capd` were dropped on 2026-09-05 while
  # `hemoadsorption` was added. Take the UNION of every component and
  # every comment block; never take one side wholesale.
  clComponents = c(
    "ss",
    "time",
    "renal",
    "nonrenal",
    "hemodialysis",
    "dialysis",
    "crrt",
    "tsnet",
    "ccpd",
    "capd",
    "hemoadsorption",
    # Target-mediated clearance arm (`cl_tmdd`), e.g. the IFN-gamma-driven
    # emapalumab clearance of Brossard 2025. Operator ruling 2026-12-02.
    "tmdd",
    # Extracorporeal therapeutic plasma exchange (plasmapheresis) clearance
    # arm (`cl_plasma_exchange`), gated by `APHERESIS_PLASMA_ACTIVE`
    # (e.g. FDA_2011_eculizumab: total CL switches to 3.66 L/h during PE).
    "plasma_exchange"
  ),
  # Third-token suffixes for the two coefficients of a power-function
  # body-weight-dependent exponent (BDE) on a covariate effect, where the
  # exponent itself varies with the covariate:
  #   cl <- tvcl * (WT / ref)^((e_wt_cl_bdecoef * WT)^e_wt_cl_bdeexp)
  # `bdecoef` is the coefficient a (1 / covariate units) and `bdeexp` the
  # power b (unitless) of Admiraal 2019 alemtuzumab Eq. 7. Distinct from a
  # fixed exponent `e_wt_cl`, and from the sigmoidal Emax-type BDE of
  # Wang 2013 morphine, which has four parameters (`lkmin`, `lkdec`,
  # `lkhal`, `lhill`). Maintainer ruling.
  bdeShapeTokens = c("bdecoef", "bdeexp"),
  # Stratum levels of a subgroup-stratified typical value (`lcl_female`,
  # `lvc_iv`, `lcl_hcc`) or residual error (`propSd_Cc_iv`); see the
  # "Stratum-suffixed parameters" section of parameter-names.md. Besides the
  # `stratum-level` entries of that register, a level is the lower-cased
  # remainder of a registered indicator covariate in one of these families
  # (TUMTP_HCC -> `hcc`, ROUTE_IV -> `iv`, STUDY_MICP220 -> `micp220`,
  # CONMED_AZITHROMYCIN -> `azithromycin`), so a ratified tumour type, route,
  # study or comedication is a level without a second entry.
  stratumCovariateFamilies = c(
    route = "ROUTE_",
    tumour = "TUMTP_",
    study = "STUDY_",
    comedication = "CONMED_"
  ),
  # Levels that are indices rather than names: paper-local studies `study1`,
  # `study34`, `study2b`, pooled phases `phase1`, `phase12`, the latent
  # classes of a mixture model `mix1`, `mix2`, and treatment cycles `cycle1`,
  # `cycle2` (selected by the `OCC` occasion column).
  stratumLevelPatterns = c(
    study = "^(study[0-9]+[a-z]?|phase[1-4]+)$",
    mixture = "^mix[0-9]+$",
    cycle = "^cycle[0-9]+$"
  ),
  requiredUnits = c("time", "dosing", "concentration"),
  requiredMetadata = c("description", "reference", "units"),
  deprecatedResidualError = c(
    "prop.err",
    "add.err",
    "propErr",
    "addErr",
    "err.prop",
    "err.add"
  ),
  deprecatedIivPrefixes = c("iiv_", "IIV_", "bsv_", "BSV_"),
  # Bare volume names that should be replaced with vc / vp / vp2.
  deprecatedVolumeNames = c("v", "v1", "v2", "v3", "lv", "lv1", "lv2", "lv3"),
  # Deprecated Michaelis-Menten Vmax names.
  deprecatedVmaxNames = c("vm", "lvm"),
  # Deprecated parent-suffix marker. A model that names a parent-side
  # parameter `<base>_adc` should drop the `_adc` suffix; the parent
  # uses the canonical name unsuffixed.
  deprecatedParentSuffix = "_adc",

  # Exact parameter names retired by issues #474-#477, mapped to their
  # replacement. Each was a spelling that defeated name-based discovery:
  # a consumer looking for allometric exponents by `e_wt_*`, for logit-scale
  # bioavailability, or for TMDD constants by case-normalised stems would
  # silently miss these models. Keeping the map here (rather than in prose)
  # means `checkModelConventions()` reports an error-severity issue if one
  # reappears, and `buildModelDb()` aborts on it (see
  # `.conventionErrorsStopIfAny`) rather than merely printing a count.
  renamedParameters = c(
    # #474 allometric exponents -> e_wt_<param>
    allo_cl = "e_wt_cl",
    allo_q = "e_wt_q",
    allo_vc = "e_wt_vc",
    allovc = "e_wt_vc",
    allovp = "e_wt_vp",
    # `allo_v` survived the #474 sweep because it is spelled with a bare `v`
    # rather than `vc` / `vp`. Retired 2026-09-09. The replacement depends on
    # what the exponent actually drives: `e_<cov>_vc` for a single volume,
    # `e_<cov>_vc_vp` for a shared one (the established name even when three
    # volumes share it), and the covariate is not always WT -- the retired uses
    # included FFM and LBM. A model() DERIVED MULTIPLIER that merely raises a
    # ratio to an already-canonical exponent is not this parameter at all and
    # takes `allom_v`.
    allo_v = "e_wt_vc / e_wt_vc_vp (or e_ffm_/e_lbm_ per the driving covariate); a derived multiplier is allom_v",
    dCLdWT = "e_wt_cl",
    dVdWT = "e_wt_vc",
    # #475 logit-scale fractions: F vs absorption-pathway split
    logitf1 = "logitfdepot (bioavailability) or logitffo/logitfburst (pathway split)",
    logitfr = "logitffo (first-order arm) or logitfburst (burst/rapid-release)",
    logitf1st = "logitffo",
    # #476 CLL disambiguation
    lcll = "lcl_ligand",
    cllira = "cl_lira",
    lcllira_ref = "lcl_lira_ref",
    # #477 TMDD case / separator normalisation
    lKss = "lkss",
    lkD = "lkd",
    lBmax = "lbmax",
    Km = "km",
    kd_LR = "kd_lr",
    kd_T1 = "kd_t1",
    kd_T2 = "kd_t2",
    # Same case-normalisation class, found while auditing the conventions
    # documentation against this map: 89 models used `vmax`, one used
    # `Vmax`, and the documentation taught the capitalised spelling.
    Vmax = "vmax",
    # Maintainers' ruling 2026-12-01: the magnitude of a sigmoidal-in-time
    # clearance change is usually negative, so it has no log; the name follows
    # the scale the source estimated it on.
    lcl_time_max = "cl_time_max (source estimated the signed magnitude) or lcl_time_emax (source estimated its log)"
  ),

  # Issue #482: controlled vocabulary for the biological matrix a compartment
  # represents, so "restrict to blood, serum or plasma" is a filter rather
  # than a judgement call made by reading state names.
  #
  # Two entries are deliberately NOT matrices, because forcing every state
  # into a specimen would be worse than saying so plainly:
  #   "administration site" -- depot / transit states, which hold drug that
  #     has not reached a biological matrix yet
  #   "not applicable"      -- latent, PD and bookkeeping states (effect,
  #     precursor*, cumhaz, circ, bacterial subpopulations, tumor-size
  #     states). A database scan found these in 642 of the 1403 models with
  #     ODEs, so the category carries real weight.
  specimenVocabulary = c(
    "plasma",
    "serum",
    "whole blood",
    "blood cell",
    "CSF",
    "brain ISF",
    "vitreous",
    "aqueous humour",
    "retina",
    "tear fluid",
    "tissue",
    "tumor",
    "lymph",
    "endosome",
    "urine",
    "bile",
    "faeces",
    "saliva",
    "milk",
    # Spent dialysate / effluent collected from a dialysis circuit. Companion
    # to the `dialysate` compartment canonical (maintainer ruling): a
    # dialysate collection state needs a nameable matrix, and dialysate is a genuinely
    # assayed specimen (Patel 2015 measured oseltamivir and oseltamivir
    # carboxylate in plasma, dialysate and urine, each with its own validated
    # LOQ and its own residual-error term).
    "dialysate",
    "synovial fluid",
    # Pericardial effusion fluid aspirated via pericardiocentesis; a genuinely
    # assayed matrix with its own cross-validated assay. Founding example:
    # Shenje_2019_prednisolone_pericardial.R.
    "pericardial fluid",
    "epithelial lining fluid",
    "bronchoalveolar lavage",
    "dialysate",
    # Recirculating culture medium of an in-vitro microphysiological
    # (organ-on-a-chip) system, the perfusate that bathes the cell chambers
    # and in which drug / metabolite concentrations are assayed. Founding
    # example: McAleer_2019_terfenadine.R (heart:liver MPS chip).
    "culture medium",
    "administration site",
    "not applicable"
  ),

  # Fields every compartmentData entry must carry. `analyte` and `units`
  # answer "what molecule, in what amount"; `specimen` answers "in what
  # matrix". `verified` records whether the entry was checked against the
  # source paper -- a mechanically derived entry is not evidence.
  compartmentDataFields = c("analyte", "units", "specimen", "verified"),

  # Canonical spellings for the `units` block and for unit hints in labels.
  # These are SPELLINGS, not conversions: "hour"/"hr" and "h" are the same
  # unit written three ways, and a library that writes it three ways cannot be
  # parsed by a consumer. Genuinely different units (min, day, s) stay
  # distinct -- normalising those would silently misstate every value.
  #
  # A survey on 2026-08-03 found time = "hour" in 643 models, "h" in 208 and
  # "hr" in 28, plus ~12 notations for second-order association rates.
  canonicalTimeUnit = "h",
  timeUnitSpellings = c(
    hour = "h",
    hours = "h",
    hr = "h",
    hrs = "h",
    minute = "min",
    minutes = "min",
    mins = "min",
    days = "day",
    weeks = "week",
    months = "month",
    years = "year",
    second = "s",
    seconds = "s",
    sec = "s",
    secs = "s"
  ),
  doseUnitSpellings = c(
    microgram = "ug",
    micrograms = "ug",
    mcg = "ug",
    milligram = "mg",
    milligrams = "mg",
    nanogram = "ng",
    nanograms = "ng",
    gram = "g",
    grams = "g"
  ),

  # Generic structural models (PK_1cmt, PK_2cmt, ...) are dimensionless by
  # design and declare placeholders. These are correct, not unnormalised.
  placeholderUnits = c("time_unit", "dose_unit", "conc_unit", "amount_unit", "vol_unit", "half_life", "none"),

  # A covariateData `units` value is a unit alone, or one of these tokens
  # for a dimensionless quantity. Ranges, scale definitions, coding
  # conventions and provenance belong in `notes`. The set is documented in
  # the "Units" section of inst/references/covariate-columns.md, and a test
  # holds the two lists equal.
  covariateUnitTokens = c(
    "(binary)",
    "(categorical)",
    "(count)",
    "(score)",
    "(ratio)",
    "(fraction)",
    "(reciprocal dilution)",
    "(unitless)",
    "(not stated)"
  ),
  # Register entries whose unit is chosen per model (a drug-specific dose,
  # a concentration the paper may report in mg/dL or mmol/L) write this in
  # place of a unit. A model always knows its own unit, so a model's
  # covariateData may not use it.
  covariateUnitRegisterOnlyTokens = "(model-specific)",
  # Words whose presence marks a `units` value as prose. The dimensionless
  # words are here so that `score` or `count` is written as its token.
  covariateUnitProseWords = c(
    "the",
    "a",
    "an",
    "of",
    "and",
    "or",
    "as",
    "see",
    "not",
    "is",
    "are",
    "in",
    "on",
    "by",
    "to",
    "from",
    "for",
    "with",
    "at",
    "this",
    "that",
    "e.g.",
    "i.e.",
    "eg",
    "ie",
    "if",
    "when",
    "where",
    "which",
    "than",
    "equivalently",
    "equivalent",
    "reported",
    "paper",
    "source",
    "model",
    "scale",
    "range",
    "raw",
    "canonical",
    "note",
    "notes",
    "convention",
    "unitless",
    "dimensionless",
    "binary",
    "categorical",
    "count",
    "ratio",
    "fraction",
    "score",
    "titer",
    "titre",
    "index",
    "integer",
    "unit",
    "points",
    "number"
  ),

  # Second-order association rate constants. The library wrote these as
  # 1/(nM*h), 1/nM/hour, nM^-1 h^-1, (pmol/L)^-1 h^-1, 1/(nM h) ... all the
  # same shape. Canonical form is 1/(<concentration>*<time>), which keeps the
  # concentration and time bases visible and greppable.
  canonicalRateNotation = "1/(<conc>*<time>)",

  # Spellings checkUnits() rewrites before handing a unit string to udunits,
  # which knows "week" but not "wk", "h" but not "hrs", "ug" but not "mcg".
  # Applied to whole tokens inside compound units ("L/hrs" -> "L/h"). Units
  # udunits lacks entirely (IU, nM, cells, CFU) are installed instead; see
  # .unitCustomDefinitions in checkUnits.R.
  unitSpellingAliases = c(
    mcg = "ug",
    wk = "week",
    wks = "week",
    hrs = "h",
    mins = "min",
    secs = "s",
    yr = "year",
    yrs = "year"
  ),

  # The unit checkUnits() writes for an inferred volume or clearance. The
  # dimension comes from the equations; this only picks the spelling, and
  # `<time>` is the model's own time unit. A dose per body weight (mg/kg)
  # makes volumes and clearances per kilogram as well.
  unitDefaults = list(
    mass = c(volume = "L", clearance = "L/<time>"),
    weight = c(volume = "mL/kg", clearance = "mL/kg/<time>")
  ),

  # Vocabulary of the unit slot that ends every ini() label (R/labelUnits.R).
  # The grammar and the reasons behind each list are in the "Parameter label
  # units" section of inst/references/parameter-names.md.
  #
  # The written value when the source does not give a unit.
  labelUnitNotStated = "not stated",
  # Dimensionless spellings. A score, a logit, a ratio and a fold-change are
  # all "unitless"; "fraction" is kept for quantities bounded by 0 and 1.
  labelUnitDimensionless = c("unitless", "fraction", "%"),
  # SI prefixes accepted before a prefixable symbol ("u" for micro; ASCII
  # only).
  labelUnitPrefixes = c("f", "p", "n", "u", "m", "c", "d", "k", "M", "G"),
  # Symbols that take an SI prefix.
  labelUnitPrefixable = c(
    "g",
    "L",
    "mol",
    "M",
    "m",
    "s",
    "Da",
    "Eq",
    "osm",
    "IU",
    "U",
    "V",
    "A",
    "Pa",
    "Hz",
    "cal",
    "J",
    "W",
    "Gy",
    "Bq",
    "Ci"
  ),
  # Symbols that never take a prefix. "mmHg" and "cmH2O" are whole symbols;
  # "K" is the kelvin (absolute temperature, gas and Boltzmann constants).
  labelUnitUnprefixable = c(
    "min",
    "h",
    "day",
    "week",
    "month",
    "year",
    "mmHg",
    "cmH2O",
    "degC",
    "ppm",
    "TCID50",
    "K"
  ),
  # Counted entities: a unit that counts things ("cells/uL", "copies/mL",
  # "molecules/cell"). Singular and plural are both accepted.
  labelUnitEntities = c(
    "cell",
    "cells",
    "CFU",
    "PFU",
    "FFU",
    "copy",
    "copies",
    "molecule",
    "molecules",
    "receptor",
    "receptors",
    "virion",
    "virions",
    "parasite",
    "parasites",
    "event",
    "events",
    "beat",
    "beats",
    "breath",
    "breaths",
    "particle",
    "particles",
    "organism",
    "organisms",
    "genome",
    "genomes",
    "vg",
    "complex",
    "complexes",
    "antigen",
    "antigens",
    "site",
    "sites",
    "seizure",
    "seizures",
    "photon",
    "photons",
    "lesion",
    "lesions",
    "RLU",
    # Counted entities of a culture or assay that reports a titre rather than a
    # colony count: colour-changing units (mycoplasma), plaque-forming-unit
    # equivalents (viral genome copies calibrated against a plaque assay) and
    # colony equivalents (fungal burden by qPCR).
    "ccu",
    "CCU",
    "PFUe",
    "CE",
    "count"
  )
)

# The following canonical-name lists are NOT carried on
# .nlmixr2libConventionsStatic above; they are parsed at runtime from
# the markdown registers in inst/references and merged into the
# returned object by .nlmixr2libConventions(): pkParams, pkBareParams,
# and paperNamedParams come from parameter-names.md; compartments and
# registeredMetabolites come from compartment-names.md; and
# canonicalCovariates comes from covariate-columns.md.

# The `- **Type:**` field of every inst/references/*.md register is a bare
# routing token optionally followed by a parenthetical that QUALIFIES it:
# `continuous (semantically ordinal but treated as continuous in the covariate
# model)` is a `continuous` covariate. The token is what the canonical lists
# are keyed on and it is matched with identical() everywhere it is consumed --
# .namesByType(), and the `name \r type` duplicate key in
# checkModelConventions.R -- so a qualifier left attached does not merely look
# untidy, it drops the entry out of the canonical list with no warning
# anywhere.
#
# Four functions read this field: .parseCovariateColumns() and
# .parseTypedNamesMd() below, checkNamingRegisters.R::.parseRegister(), and
# checkModelConventions.R::.referenceRegisterBlocks(). They are kept honest by
# all calling this one splitter rather than by four copies of the same regex
# agreeing -- three of them had already drifted apart once.
.splitRegisterType <- function(x) {
  if (length(x) != 1L || is.na(x)) {
    return(list(type = NA_character_, qualifier = ""))
  }
  raw <- trimws(x)
  m <- regmatches(raw, regexec("\\((.*)\\)\\s*$", raw))[[1]]
  list(
    type = trimws(sub("\\s*\\(.*$", "", raw)),
    qualifier = if (length(m) == 2) trimws(m[[2]]) else ""
  )
}

.covariateRegisterCache <- new.env(parent = emptyenv())

.covariateColumnsPath <- function() {
  p <- system.file("references", "covariate-columns.md", package = "nlmixr2lib")
  if (nzchar(p)) {
    return(p)
  }
  stop(
    "Could not locate inst/references/covariate-columns.md in the ",
    "nlmixr2lib package. Check the installation.",
    call. = FALSE
  )
}

#' Parse the canonical covariate register from covariate-columns.md.
#'
#' Walks the Markdown register and extracts one entry per H3 heading
#' (`### NAME (**...**)`). For each entry, captures the `Units`, `Type`,
#' `Scope`, `Source aliases`, and `Example models` fields. Aliases whose
#' backticked content is not a bare R identifier (e.g. `DVID = "study1"`)
#' are skipped. Example-model tokens are accepted as backticked file names
#' ending in `.R`; the `.R` suffix is stripped so the value matches the
#' bare model function name used throughout the rest of the package.
#'
#' A `Type` written with a trailing parenthetical is split: the leading token
#' becomes `type` and the parenthetical text becomes `typeQualifier`. All four
#' readers of that field split it the same way -- this function,
#' `.parseTypedNamesMd()`, `checkNamingRegisters.R::.parseRegister()` and
#' `checkModelConventions.R::.referenceRegisterBlocks()` -- so they cannot
#' drift apart on it.
#'
#' @param path Path to the markdown file.
#' @return A named list keyed by canonical name. Each entry is a list with
#'   `units`, `type` (a bare routing token such as `"continuous"`),
#'   `typeQualifier` (the trailing parenthetical of the `Type` field, or `""`
#'   when there is none), `scope` (one of `"general"` / `"specific"` / `NA`),
#'   `aliases` (character vector of alias names), and `example_models`
#'   (character vector of model function names).
#' @keywords internal
#' @noRd
.parseCovariateColumns <- function(path) {
  lines <- readLines(path, warn = FALSE)
  # Accumulate into an explicit environment rather than using `<<-` from the
  # inner flush() closure: environments have reference semantics, so a plain
  # `<-` into `acc` mutates the shared accumulator. `<<-` walks the lexical
  # scope chain at run time, which is hard to review and easy to break by
  # moving code between scopes (lintr assignment_linter flags it).
  acc <- new.env(parent = emptyenv())
  acc$entries <- list()
  current <- NULL
  state <- "idle"

  flush <- function() {
    if (is.null(current)) {
      return(invisible())
    }
    for (nm in current$names) {
      acc$entries[[nm]] <- list(
        units = current$units %||% "",
        type = current$type %||% "",
        typeQualifier = current$typeQualifier %||% "",
        scope = current$scope %||% NA_character_,
        aliases = current$aliases %||% character(),
        example_models = current$example_models %||% character(),
        titre = isTRUE(current$titre)
      )
    }
  }

  aliasRegex <- "^\\s*-\\s*`([^`]+)`"
  identRegex <- "^[A-Za-z_][A-Za-z0-9_]*$"
  modelFileRegex <- "^[A-Za-z_][A-Za-z0-9_-]*\\.R$"

  extractBacktickedModels <- function(text) {
    toks <- regmatches(text, gregexpr("`([^`]+)`", text))[[1]]
    models <- character()
    for (tok in toks) {
      inner <- gsub("`", "", tok)
      if (grepl(modelFileRegex, inner)) {
        models <- c(models, sub("\\.R$", "", inner))
      }
    }
    models
  }

  for (line in lines) {
    if (startsWith(line, "## ") && !startsWith(line, "### ")) {
      flush()
      current <- NULL
      state <- "idle"
      next
    }
    if (startsWith(line, "### ")) {
      flush()
      heading <- sub("^###\\s+", "", line)
      heading <- sub("\\s*\\(\\*\\*.*\\*\\*\\)\\s*$", "", heading)
      nms <- trimws(strsplit(heading, ",")[[1]])
      nms <- nms[grepl(identRegex, nms)]
      current <- list(names = nms, aliases = character(), example_models = character())
      state <- "header"
      next
    }
    if (is.null(current)) {
      next
    }

    m <- regmatches(line, regexec("^- \\*\\*Units:\\*\\*\\s*(.*)$", line))[[1]]
    if (length(m) == 2) {
      current$units <- trimws(m[[2]])
      state <- "header"
      next
    }
    m <- regmatches(line, regexec("^- \\*\\*Type:\\*\\*\\s*(.*)$", line))[[1]]
    if (length(m) == 2) {
      # `WHO_PS` is written `continuous (semantically ordinal but treated as
      # continuous in the covariate model)` and is a `continuous` covariate;
      # see .splitRegisterType() for why the token has to stand alone.
      sp <- .splitRegisterType(m[[2]])
      current$type <- sp$type
      current$typeQualifier <- sp$qualifier
      state <- "header"
      next
    }
    m <- regmatches(line, regexec("^- \\*\\*Scope:\\*\\*\\s*(.*)$", line))[[1]]
    if (length(m) == 2) {
      scope_raw <- tolower(trimws(sub("\\.$", "", m[[2]])))
      if (scope_raw %in% c("general", "specific")) {
        current$scope <- scope_raw
      }
      state <- "header"
      next
    }
    # `Titre: yes` marks a dilution-titre covariate; each model using it must
    # state the value an antibody-negative record carries
    # (`covariateData[[...]]$negative_value`).
    m <- regmatches(line, regexec("^- \\*\\*Titre:\\*\\*\\s*(.*)$", line))[[1]]
    if (length(m) == 2) {
      current$titre <- grepl("^yes\\b", tolower(trimws(m[[2]])))
      state <- "header"
      next
    }
    if (grepl("^- \\*\\*Source aliases:\\*\\*", line)) {
      state <- "aliases"
      after <- sub("^- \\*\\*Source aliases:\\*\\*\\s*", "", line)
      # "none", "none known", "none;"-style declarations have no aliases.
      if (grepl("^none\\b", after, ignore.case = TRUE)) {
        next
      }
      # Capture inline aliases up to the first em-dash prose separator.
      after <- strsplit(after, "\\s+\u2014\\s+", perl = TRUE)[[1]][1]
      inline <- regmatches(after, gregexpr("`([^`]+)`", after))[[1]]
      for (tok in inline) {
        inner <- gsub("`", "", tok)
        if (grepl(identRegex, inner)) {
          current$aliases <- c(current$aliases, inner)
        }
      }
      next
    }
    if (grepl("^- \\*\\*Example models:\\*\\*", line)) {
      state <- "example_models"
      after <- sub("^- \\*\\*Example models:\\*\\*\\s*", "", line)
      current$example_models <- c(current$example_models, extractBacktickedModels(after))
      next
    }

    if (state == "aliases") {
      m <- regmatches(line, regexec(aliasRegex, line))[[1]]
      if (length(m) == 2) {
        inner <- m[[2]]
        if (grepl(identRegex, inner)) {
          current$aliases <- c(current$aliases, inner)
        }
        next
      }
      if (grepl("^- \\*\\*", line)) {
        state <- "header"
      }
    }

    if (state == "example_models") {
      # Continuation bullet lines in a multi-line Example-models list.
      if (grepl("^\\s+-\\s", line)) {
        current$example_models <- c(current$example_models, extractBacktickedModels(line))
        next
      }
      if (grepl("^- \\*\\*", line)) {
        state <- "header"
      }
    }
  }
  flush()
  acc$entries
}

.loadCanonicalCovariates <- function(force = FALSE) {
  if (!force && !is.null(.covariateRegisterCache$canonical)) {
    return(.covariateRegisterCache$canonical)
  }
  entries <- .covariateRegisterEntries(.registerData("covariateRegister"))
  .covariateRegisterCache$canonical <- entries
  # The alias map is derived from these entries, so it goes stale with them.
  .covariateRegisterCache$aliasMap <- NULL
  entries
}

.parameterNamesPath <- function() {
  p <- system.file("references", "parameter-names.md", package = "nlmixr2lib")
  if (nzchar(p)) {
    return(p)
  }
  stop(
    "Could not locate inst/references/parameter-names.md in the ",
    "nlmixr2lib package. Check the installation.",
    call. = FALSE
  )
}

.compartmentNamesPath <- function() {
  p <- system.file("references", "compartment-names.md", package = "nlmixr2lib")
  if (nzchar(p)) {
    return(p)
  }
  stop(
    "Could not locate inst/references/compartment-names.md in the ",
    "nlmixr2lib package. Check the installation.",
    call. = FALSE
  )
}

#' Parse a canonical-name markdown register from inst/references/.
#'
#' Walks the markdown file and extracts one entry per H3 heading
#' (`### NAME (**...**)`). For each entry, captures `Type`, `Source aliases`,
#' and `Example models`. A single canonical name may appear under more than
#' one H3 entry (with distinct Type values); each appearance is returned as
#' a separate list element so the caller can route by Type without losing
#' duplicates.
#'
#' @param path Path to the markdown file.
#' @return A list of entries; each entry is a list with `name`, `type`,
#'   `aliases` (character vector), and `example_models` (character vector).
#' @keywords internal
#' @noRd
.parseTypedNamesMd <- function(path) {
  lines <- readLines(path, warn = FALSE)
  # Explicit environment accumulator; see .parseCovariateColumns for why this
  # avoids a superassign from the inner flush() closure.
  acc <- new.env(parent = emptyenv())
  acc$entries <- list()
  current <- NULL
  state <- "idle"

  identRegex <- "^[A-Za-z_0-9][A-Za-z0-9_]*$"
  modelFileRegex <- "^[A-Za-z_][A-Za-z0-9_-]*\\.R$"

  extractBacktickedModels <- function(text) {
    toks <- regmatches(text, gregexpr("`([^`]+)`", text))[[1]]
    models <- character()
    for (tok in toks) {
      inner <- gsub("`", "", tok)
      if (grepl(modelFileRegex, inner)) {
        models <- c(models, sub("\\.R$", "", inner))
      }
    }
    models
  }

  flush <- function() {
    if (is.null(current)) {
      return(invisible())
    }
    if (is.null(current$type) || !nzchar(current$type)) {
      return(invisible())
    }
    for (nm in current$names) {
      acc$entries[[length(acc$entries) + 1]] <- list(
        name = nm,
        type = current$type,
        typeQualifier = current$typeQualifier %||% "",
        aliases = current$aliases %||% character(),
        example_models = current$example_models %||% character()
      )
    }
  }

  for (line in lines) {
    if (startsWith(line, "## ") && !startsWith(line, "### ")) {
      flush()
      current <- NULL
      state <- "idle"
      next
    }
    if (startsWith(line, "### ")) {
      flush()
      heading <- sub("^###\\s+", "", line)
      heading <- sub("\\s*\\(\\*\\*.*\\*\\*\\)\\s*$", "", heading)
      nms <- trimws(strsplit(heading, ",")[[1]])
      nms <- nms[grepl(identRegex, nms)]
      current <- list(names = nms, aliases = character(), example_models = character())
      state <- "header"
      next
    }
    if (is.null(current)) {
      next
    }

    m <- regmatches(line, regexec("^- \\*\\*Type:\\*\\*\\s*(.*)$", line))[[1]]
    if (length(m) == 2) {
      sp <- .splitRegisterType(m[[2]])
      current$type <- sp$type
      current$typeQualifier <- sp$qualifier
      state <- "header"
      next
    }
    if (grepl("^- \\*\\*Source aliases:\\*\\*", line)) {
      state <- "aliases"
      after <- sub("^- \\*\\*Source aliases:\\*\\*\\s*", "", line)
      if (grepl("^none\\b", after, ignore.case = TRUE)) {
        next
      }
      after <- strsplit(after, "\\s+\u2014\\s+", perl = TRUE)[[1]][1]
      inline <- regmatches(after, gregexpr("`([^`]+)`", after))[[1]]
      for (tok in inline) {
        inner <- gsub("`", "", tok)
        if (grepl(identRegex, inner)) {
          current$aliases <- c(current$aliases, inner)
        }
      }
      next
    }
    if (grepl("^- \\*\\*Example models:\\*\\*", line)) {
      state <- "example_models"
      after <- sub("^- \\*\\*Example models:\\*\\*\\s*", "", line)
      current$example_models <- c(current$example_models, extractBacktickedModels(after))
      next
    }

    if (state == "aliases") {
      m <- regmatches(line, regexec("^\\s*-\\s*`([^`]+)`", line))[[1]]
      if (length(m) == 2) {
        inner <- m[[2]]
        if (grepl(identRegex, inner)) {
          current$aliases <- c(current$aliases, inner)
        }
        next
      }
      if (grepl("^- \\*\\*", line)) {
        state <- "header"
      }
    }

    if (state == "example_models") {
      if (grepl("^\\s+-\\s", line)) {
        current$example_models <- c(current$example_models, extractBacktickedModels(line))
        next
      }
      if (grepl("^- \\*\\*", line)) {
        state <- "header"
      }
    }
  }
  flush()
  acc$entries
}

.namesByType <- function(entries, type) {
  out <- character()
  for (e in entries) {
    if (identical(e$type, type)) out <- c(out, e$name)
  }
  out
}

.loadCanonicalParameters <- function(force = FALSE) {
  if (!force && !is.null(.covariateRegisterCache$parameters)) {
    return(.covariateRegisterCache$parameters)
  }
  entries <- c(
    .typedRegisterEntries(.registerData("parameterRegister")),
    .typedRegisterEntries(.registerData("stratumLevelRegister"), "stratum-level")
  )
  .covariateRegisterCache$parameters <- entries
  entries
}

.loadCanonicalCompartments <- function(force = FALSE) {
  if (!force && !is.null(.covariateRegisterCache$compartments)) {
    return(.covariateRegisterCache$compartments)
  }
  entries <- c(
    .typedRegisterEntries(.registerData("compartmentRegister"), "compartment"),
    .typedRegisterEntries(.registerData("metaboliteSuffixRegister"), "metabolite-suffix")
  )
  .covariateRegisterCache$compartments <- entries
  entries
}

.nlmixr2libConventions <- function() {
  out <- .nlmixr2libConventionsStatic
  out$canonicalCovariates <- .loadCanonicalCovariates()
  out$covariatePlaceholderPatterns <- .covariatePlaceholderPatterns()
  paramEntries <- .loadCanonicalParameters()
  out$pkParams <- .namesByType(paramEntries, "log-transformed-pk")
  out$pkBareParams <- .namesByType(paramEntries, "bare-pk")
  out$paperNamedParams <- .namesByType(paramEntries, "paper-named-param")
  compEntries <- .loadCanonicalCompartments()
  out$compartments <- .namesByType(compEntries, "compartment")
  out$registeredMetabolites <- .namesByType(compEntries, "metabolite-suffix")
  out$stratumLevels <- .stratumLevels(paramEntries, names(out$canonicalCovariates), out)
  out
}

# Named character vector stratum level -> stratifier. Register entries of Type
# `stratum-level (<stratifier>)` take precedence over levels derived from the
# covariate families in `stratumCovariateFamilies`. A derived token that is
# not a lower-case identifier (`STUDY_25220_28117` -> `25220_28117`) cannot
# be a name suffix and is dropped, as is one that is already a metabolite
# suffix or CL component.
.stratumLevels <- function(paramEntries, covariateNames, conv) {
  derived <- character()
  for (strat in names(conv$stratumCovariateFamilies)) {
    pre <- conv$stratumCovariateFamilies[[strat]]
    hits <- covariateNames[startsWith(covariateNames, pre)]
    toks <- tolower(substring(hits, nchar(pre) + 1L))
    toks <- toks[grepl("^[a-z][a-z0-9_]*$", toks)]
    derived <- c(derived, stats::setNames(rep(strat, length(toks)), toks))
  }
  explicit <- character()
  for (e in paramEntries) {
    if (identical(e$type, "stratum-level")) {
      explicit[[e$name]] <- e$typeQualifier
    }
  }
  # A derived token that is already a metabolite suffix or CL component
  # (TUMTP_NPC vs the `npc` metabolite) keeps that meaning.
  taken <- c(names(explicit), conv$registeredMetabolites, conv$clComponents)
  derived <- derived[!duplicated(names(derived)) & !(names(derived) %in% taken)]
  c(explicit, derived)
}

# Stratifier of a level token, or NA when the token is not a registered level.
# A crossed level names one cell of two stratifiers estimated jointly
# (`nrf_surv`: renal status x survival). Each part must be a registered level
# and the two stratifiers must differ; the result is "<s1> x <s2>". A token
# that is itself a single level (`ada_pos`) is read as that level first.
.stratumOfLevel <- function(level, conv) {
  strat <- .stratumOfSingleLevel(level, conv)
  if (!is.na(strat)) {
    return(strat)
  }
  toks <- strsplit(level, "_", fixed = TRUE)[[1]]
  n <- length(toks)
  for (k in seq_len(n - 1L)) {
    s1 <- .stratumOfSingleLevel(paste(toks[1L:k], collapse = "_"), conv)
    s2 <- .stratumOfSingleLevel(paste(toks[(k + 1L):n], collapse = "_"), conv)
    if (!is.na(s1) && !is.na(s2) && s1 != s2) {
      return(paste(s1, s2, sep = " x "))
    }
  }
  NA_character_
}

.stratumOfSingleLevel <- function(level, conv) {
  if (level %in% names(conv$stratumLevels)) {
    return(conv$stratumLevels[[level]])
  }
  for (strat in names(conv$stratumLevelPatterns)) {
    if (grepl(conv$stratumLevelPatterns[[strat]], level)) {
      return(strat)
    }
  }
  NA_character_
}

# TRUE when `stem` can carry a stratum suffix: a registered parameter name of
# any Type (also with a metabolite suffix, or as the `l` / `logit` transform of
# a registered bare or paper-named name), or a covariate effect `e_<cov>_<param>`.
.isStratumStem <- function(stem, conv) {
  reg <- c(conv$pkParams, conv$pkBareParams, conv$paperNamedParams)
  if (stem %in% reg || .isPkParam(stem, conv) || .isPkBareParam(stem, conv)) {
    return(TRUE)
  }
  for (p in conv$transformPrefixes) {
    if (startsWith(stem, p) && substring(stem, nchar(p) + 1L) %in% reg) {
      return(TRUE)
    }
  }
  startsWith(stem, "e_") && grepl(conv$covEffectPattern, stem)
}

# Parse a subgroup-stratified name. Returns NULL, or a list with `kind`
# ("parameter" or "residual"), `stem`, `output` (residual only; NA otherwise),
# `level` and `stratifier`.
#   <stem>_<level>                   lcl_female, cl_time_max_mono, e_wt_cl_iv
#   <err>_<output>_<level>           propSd_Cc_iv, expSd_m1_phase3
# A name that is itself registered is never stratified (`lka_brain` is the
# nose-to-brain rate constant, not ka in brain cancer). The longest stem wins,
# so `lcl_time_hill_mcc` splits as `lcl_time_hill` + `mcc`. Levels may span
# tokens (`ada_pos`, `nsclc_squam`).
.parseStratifiedName <- function(name, conv) {
  reg <- c(conv$pkParams, conv$pkBareParams, conv$paperNamedParams)
  if (name %in% reg) {
    return(NULL)
  }
  toks <- strsplit(name, "_", fixed = TRUE)[[1]]
  n <- length(toks)
  if (n < 2L || any(!nzchar(toks))) {
    return(NULL)
  }
  if (toks[[1L]] %in% conv$residualError) {
    # <err>_<output>_<level>: the output takes at least one token, the
    # level the shortest registered trailing run.
    if (n < 3L) {
      return(NULL)
    }
    for (k in seq(n, 3L)) {
      level <- paste(toks[k:n], collapse = "_")
      strat <- .stratumOfLevel(level, conv)
      if (!is.na(strat)) {
        return(list(
          kind = "residual",
          stem = toks[[1L]],
          output = paste(toks[2L:(k - 1L)], collapse = "_"),
          level = level,
          stratifier = strat
        ))
      }
    }
    return(NULL)
  }
  for (k in seq(n - 1L, 1L)) {
    stem <- paste(toks[1L:k], collapse = "_")
    level <- paste(toks[(k + 1L):n], collapse = "_")
    strat <- .stratumOfLevel(level, conv)
    if (!is.na(strat) && .isStratumStem(stem, conv)) {
      return(list(kind = "parameter", stem = stem, output = NA_character_, level = level, stratifier = strat))
    }
  }
  NULL
}

# Registered parameter stems --------------------------------------------------
#
# A fixed-effect name is registered when it, or a leading run of its
# `_`-separated tokens (its stem), is a canonical name in parameter-names.md.
# The stem rule is what lets a family entry cover its members: `lkkill`
# registers `lkkill_docetaxel`, `lrbase` registers `lrbase_vegf`. A heading
# written with a placeholder (`rpg0_<sub>`, `lcl_<tissue>_influx`, `kpu<n>`)
# registers the members the placeholder admits.
#
# A `model-family-param` entry holds the mechanism constants that the papers of
# one model lineage share (`k_t1_act` of the tumour-immunity models). It covers
# exactly the names it lists: they are no stems, because `k_c` would admit any
# `k_c_<anything>`, and other papers' names are not compared with them.

# Regex for one heading token with a `<placeholder>`, or NA when the token
# cannot be read as one. `<n>` and `<k>` stand for an index; any other
# placeholder must follow `_` and stands for one or more name tokens. A
# placeholder glued to letters (`f<analyte>`) would admit almost any name
# starting with those letters, so it registers nothing.
.parameterPlaceholderPattern <- function(token) {
  if (!grepl("<[A-Za-z]+>", token) || grepl("[^A-Za-z0-9_<>]", token)) {
    return(NA_character_)
  }
  parts <- regmatches(token, gregexpr("<[A-Za-z]+>|[^<>]+", token))[[1]]
  out <- character(length(parts))
  for (i in seq_along(parts)) {
    p <- parts[[i]]
    if (!startsWith(p, "<")) {
      out[[i]] <- p
    } else if (p %in% c("<n>", "<k>")) {
      out[[i]] <- "[0-9]+"
    } else if (i > 1L && endsWith(parts[[i - 1L]], "_")) {
      out[[i]] <- "[A-Za-z0-9]+(_[A-Za-z0-9]+)*"
    } else {
      return(NA_character_)
    }
  }
  paste0("^", paste(out, collapse = ""), "$")
}

# Placeholder shapes the covariate register reserves, as regexes.
#
# A covariate family such as `STUDY_<study>` or `AUC_<analyte>` enumerates a
# label, not a concept: every study identifier or analyte a paper names is a new
# member, so an enumerated register drifts out of date by construction and each
# extraction carries a spurious "not canonical" warning until someone registers
# the member. A `kind: pattern` entry states the shape once instead. This is the
# same move `prob_<endpoint>` already made in the compartment register.
.covariatePlaceholderPatterns <- function() {
  .registerPlaceholderPatterns(list(.registerData("covariateRegister")))
}

# TRUE when a covariate column matches a shape the register reserves.
.covariateMatchesPlaceholder <- function(nm, conv) {
  pats <- conv$covariatePlaceholderPatterns
  if (!length(pats)) {
    return(FALSE)
  }
  any(vapply(pats, function(p) grepl(p, nm), logical(1)))
}

# Placeholder shapes the parameter registers reserve, as regexes.
.parameterPlaceholderPatterns <- function() {
  .registerPlaceholderPatterns(list(
    .registerData("parameterRegister"),
    .registerData("stratumLevelRegister")
  ))
}

# Everything the registration rule matches against, built once per session.
.registeredParameterStems <- function(force = FALSE) {
  if (!force && !is.null(.covariateRegisterCache$parameterStems)) {
    return(.covariateRegisterCache$parameterStems)
  }
  entries <- .loadCanonicalParameters(force = force)
  types <- c("log-transformed-pk", "bare-pk", "paper-named-param")
  keep <- Filter(function(e) e$type %in% types, entries)
  aliases <- character()
  for (e in keep) {
    aliases[e$aliases] <- e$name
  }
  out <- list(
    names = unique(c(vapply(keep, `[[`, character(1), "name"), .nlmixr2libConventionsStatic$residualError)),
    exact = .namesByType(entries, "model-family-param"),
    pattern = paste0("(", .parameterPlaceholderPatterns(), ")", collapse = "|"),
    aliases = aliases
  )
  # Every registered concept, canonical or alias, with its normalised spelling
  # beside it. Cached because .parameterNearMiss() compares one name against all
  # of them and a library-wide check asks it thousands of times.
  out$concepts <- unique(c(out$names, names(aliases)))
  out$normalized <- vapply(
    out$concepts,
    .normalizedParameterName,
    character(1),
    conv = .nlmixr2libConventionsStatic,
    USE.NAMES = FALSE
  )
  .covariateRegisterCache$parameterStems <- out
  out
}

# Normalised spelling of a parameter name, for comparing one name with another:
# case folded, a `l` / `logit` / `probit` transform prefix removed, `_` dropped.
# `L_CL`, `lcl` and `l_c_l` all normalise to "cl", so a model that reinvents a
# registered name under different punctuation compares equal to it.
.normalizedParameterName <- function(name, conv) {
  out <- tolower(name)
  # Longest prefix first: `l` is also a prefix of `logit` and `probit`, so
  # trying it first would turn `logit_ref` into "ogitref" and compare it with
  # nothing.
  prefixes <- conv$transformPrefixes
  prefixes <- prefixes[order(nchar(prefixes), decreasing = TRUE)]
  for (p in prefixes) {
    if (startsWith(out, p) && nchar(out) > nchar(p)) {
      out <- substring(out, nchar(p) + 1L)
      break
    }
  }
  gsub("_", "", out, fixed = TRUE)
}

# The registered concept a name collides with, or NA: the two agree once case, a
# transform prefix and `_` are set aside. This is what stops a model reinventing
# a registered concept under a new spelling -- `CLrenal` for `lcl_renal`,
# `f_max` for `Fmax`, `k_pc` for `Kpc` -- which is the drift the register exists
# to prevent. It is deliberately independent of whether the name is
# grandfathered or declared mechanism-local: neither is a reason to admit a
# second spelling of a registered concept.
#
# Comparison is exact after normalisation, never approximate. An edit-distance
# test was measured against the 1,120 unregistered names of the 2026-12-20
# consolidation and was wrong far more often than right: pharmacometric names
# are terse and systematically differ by one letter, so `lkill` matched `hill`,
# `km_cat` matched `kcat`, `gamma_mmp` matched `gamma_MEP` and `Kpsp` matched
# `kPgp` -- all different quantities. Precision matters more than recall here,
# because this severity cannot be escaped.
.parameterNearMiss <- function(name, conv, stems = .registeredParameterStems()) {
  target <- .normalizedParameterName(name, conv)
  if (!nzchar(target)) {
    return(NA_character_)
  }
  exact <- which(stems$normalized == target)
  if (!length(exact)) {
    return(NA_character_)
  }
  hits <- stems$concepts[exact]
  # `concepts` holds canonical names and source-alias spellings together, so a
  # match can land on either. Prefer a canonical: only a canonical is a name a
  # model may use, and the caller puts this value in a message that tells the
  # reader to use it.
  canonical <- hits[hits %in% stems$names]
  if (length(canonical)) {
    return(canonical[[1L]])
  }
  # The match landed on a source alias, so report the canonical that alias
  # belongs to rather than the alias itself. `lK0C` matches the alias `K0C`,
  # whose entry is `lk0`; naming `K0C` would tell the reader to use a spelling
  # the register does not accept.
  owner <- stems$aliases[[hits[[1L]]]]
  if (is.null(owner) || is.na(owner)) {
    return(NA_character_)
  }
  owner
}

# Short spellings of a body place and the words a parameter name uses instead.
# "or" marks a spelling that published models use for more than one place, so
# only the model's label() settles it. `csf`, `isf`, `ecf`, `elf`, `bbb`, `rbc`
# and `pbmc` are the accepted short forms. `int`, `col`, `tfv` and `cm` are left
# out because they are more often intrinsic, colistin, tenofovir and cervical.
.abbreviatedPlaces <- c(
  adi = "adipose",
  adip = "adipose",
  adp = "adipose",
  bld = "blood",
  bm = "bone_marrow",
  bn = "bone",
  bon = "bone",
  br = "brain",
  bra = "brain",
  brn = "brain",
  duo = "duodenum",
  hea = "heart",
  hep = "hepatic",
  hrt = "heart",
  ht = "heart",
  ile = "ileum",
  jej = "jejunum",
  kd = "kidney",
  ki = "kidney",
  kid = "kidney",
  kidn = "kidney",
  li = "liver or large_intestine",
  liv = "liver",
  ln = "lymph_node",
  lng = "lung",
  lu = "lung",
  lun = "lung",
  lv = "lateral_ventricle or left_ventricle",
  mam = "mammary",
  mu = "muscle",
  mus = "muscle",
  musc = "muscle",
  nonren = "nonrenal",
  panc = "pancreas",
  plac = "placenta",
  ren = "renal",
  sas = "subarachnoid_space",
  si = "small_intestine",
  ski = "skin",
  spl = "spleen",
  stm = "stomach",
  sto = "stomach",
  te = "testis",
  thym = "thymus",
  tum = "tumor"
)

# Single letters stand for a place only when they are fused to a volume, flow
# or partition stem and followed by the `c` of a per-kg constant (`vbc`, `qkc`).
.abbreviatedPlaceLetters <- c(
  b = "blood or brain",
  f = "fat",
  g = "gut",
  h = "heart or hepatic",
  k = "kidney",
  l = "liver or lung",
  m = "muscle",
  r = "rapidly_perfused or rest",
  s = "slowly_perfused or skin"
)

# Places written in full that models have fused to a stem (`vbrain`).
.fullPlaces <- c(
  "adipose",
  "blood",
  "bone",
  "brain",
  "fat",
  "gut",
  "heart",
  "kidney",
  "liver",
  "lung",
  "muscle",
  "plasma",
  "skin",
  "spleen",
  "stomach",
  "tumor"
)

# Stems a place follows, with the registered spelling of each.
.placeStems <- c(
  k = "k",
  kt = "kt",
  ktr = "ktr",
  v = "v",
  vc = "v",
  vt = "v",
  vol = "v",
  q = "q",
  cl = "cl",
  clint = "clint",
  kp = "kp",
  kpu = "kpu",
  kpuu = "kpuu",
  p = "kp",
  pc = "pc",
  ps = "ps",
  pa = "pa",
  bpr = "bpr",
  fv = "fvol",
  fvol = "fvol",
  fq = "fq",
  fvasc = "fvasc"
)

# The place a token of a name stands for, spelled out, or NULL. `fused` is TRUE
# for the rest of a token whose start is the stem (`bc` of `vbc`): only there is
# a trailing `c` the mark of a per-kg constant, and only there can a place that
# is already written in full be a fault.
.spelledOutPlace <- function(token, stem, fused) {
  # After `p` (`psi`, `pbc`) and `k` (`k_mu_at2`, `k_recovery_te`) one or two
  # letters are too often something else to be read as a place.
  readable <- !stem %in% c("p", "k") || nchar(token) > 2L
  perKg <- if (fused) sub("c$", "", token) else token
  for (place in unique(c(token, perKg))) {
    if (fused && place %in% .fullPlaces) {
      return(place)
    }
    if (readable && place %in% names(.abbreviatedPlaces)) {
      return(.abbreviatedPlaces[[place]])
    }
  }
  if (fused && stem %in% c("v", "q") && perKg != token && perKg %in% names(.abbreviatedPlaceLetters)) {
    return(.abbreviatedPlaceLetters[[perKg]])
  }
  NULL
}

# The spelled-out form of an abbreviated parameter name, or NA when the name has
# none of the three shapes models have drifted into:
#
#   v_bm, kpu_br       a place stem, then a short place as one of its tokens
#   qbr, vbc, vbrain   a place fused to its stem
#   lka2               a depot told apart by a number
#
# This recognises spellings, not meanings: "or" in the answer means that the
# label decides. With `registered = FALSE` a name that is itself a heading in
# parameter-names.md is a ruling and is not reported, which is what keeps
# `lvp2` and `ld1` valid; the check of the register's own headings passes TRUE.
.spelledOutParameterName <- function(name, stems = .registeredParameterStems(), registered = FALSE) {
  parts <- regmatches(tolower(name), regexec("^(logit|probit|l)?(.+)$", tolower(name)))[[1]]
  prefix <- parts[[2]]
  bare <- parts[[3]]
  if (!registered && any(c(name, substring(name, nchar(prefix) + 1L)) %in% c(stems$names, stems$exact))) {
    return(NA_character_)
  }
  numbered <- regmatches(bare, regexec("^ka([0-9]+)((_.+)?)$", bare))[[1]]
  if (length(numbered)) {
    return(paste0(prefix, "ka_depot", numbered[[2]], numbered[[3]]))
  }
  toks <- strsplit(bare, "_", fixed = TRUE)[[1]]
  first <- toks[[1]]
  rest <- toks[-1L]
  if (first %in% names(.placeStems) && length(rest)) {
    places <- lapply(rest, .spelledOutPlace, stem = first, fused = FALSE)
    short <- !vapply(places, is.null, logical(1))
    if (!any(short)) {
      return(NA_character_)
    }
    rest[short] <- unlist(places[short])
    return(.joinPlaceName(prefix, first, rest))
  }
  # Longest stem first, so that `kpubr` is read as `kpu` + `br`.
  # The rate constants are left out: `kte` or `kmu` is a name of its own.
  fusedStems <- Filter(function(s) startsWith(first, s) && first != s, setdiff(names(.placeStems), c("k", "kt", "ktr")))
  for (s in fusedStems[order(nchar(fusedStems), decreasing = TRUE)]) {
    place <- .spelledOutPlace(substring(first, nchar(s) + 1L), stem = s, fused = TRUE)
    if (!is.null(place)) {
      return(.joinPlaceName(prefix, s, c(place, rest)))
    }
  }
  NA_character_
}

# `<prefix><stem>_<tokens>`, written once per alternative when a token is
# ambiguous ("v_blood or v_brain").
.joinPlaceName <- function(prefix, stem, tokens) {
  choices <- strsplit(tokens, " or ", fixed = TRUE)
  grid <- do.call(expand.grid, c(choices, stringsAsFactors = FALSE))
  paste(
    paste0(prefix, .placeStems[[stem]], "_", do.call(paste, c(unname(grid), sep = "_"))),
    collapse = " or "
  )
}

# What a model declares its own mechanism contributes, from its meta. The two
# declaration forms are the ones `paper_specific_compartments` already uses for
# compartment names, which 1,238 models are written against, so parameters take
# the same idiom rather than a second one beside it:
#
#   paper_specific_parameters <- c("name1", "name2", ...)
#     a literal vector of parameter names
#
#   paper_specific_parameter_pattern <- "^g_"
#     one or more regexes matched against the name
#
# A mechanistic model carries constants specific to one publication -- 128
# ion-channel conductances and gating constants in the O'Hara-Rudy ventricular
# action potential, say -- which no other model will reuse. Registering those as
# canonical library vocabulary fills the register with names nobody searches.
# Declaring them puts the claim in the model's own file, where a reviewer sees
# it, instead of in an allowlist regenerated at merge time.
#
# A loose regex here cannot admit a synonym of a registered concept, because
# .parameterNearMiss() is checked first and a declaration never lowers it. That
# independence is what makes the regex form safe to offer.
.paperSpecificParameterMatcher <- function(ui) {
  meta <- tryCatch(as.list(ui$meta), error = function(e) list())
  names_decl <- meta$paper_specific_parameters %||% character()
  re_decl <- meta$paper_specific_parameter_pattern %||% character()
  if (!is.character(names_decl)) {
    names_decl <- character()
  }
  if (!is.character(re_decl)) {
    re_decl <- character()
  }
  names_decl <- names_decl[nzchar(names_decl)]
  re_decl <- re_decl[nzchar(re_decl)]
  if (!length(names_decl) && !length(re_decl)) {
    return(NULL)
  }
  list(names = names_decl, patterns = re_decl)
}

# TRUE when the model declared this name, by name or by pattern.
.isPaperSpecificParameter <- function(name, matcher) {
  if (is.null(matcher)) {
    return(FALSE)
  }
  if (length(matcher$names) && name %in% matcher$names) {
    return(TRUE)
  }
  if (
    length(matcher$patterns) &&
      any(vapply(matcher$patterns, function(p) grepl(p, name), logical(1)))
  ) {
    return(TRUE)
  }
  FALSE
}

# TRUE when `stem` is itself a registered name: listed, admitted by a
# placeholder heading, or the `l` / `logit` / `probit` transform of either.
.isRegisteredStem <- function(stem, stems, conv) {
  if (stem %in% stems$names || grepl(stems$pattern, stem, perl = TRUE)) {
    return(TRUE)
  }
  for (p in conv$transformPrefixes) {
    if (startsWith(stem, p) && nchar(stem) > nchar(p)) {
      rest <- substring(stem, nchar(p) + 1L)
      if (rest %in% stems$names || grepl(stems$pattern, rest, perl = TRUE)) {
        return(TRUE)
      }
    }
  }
  FALSE
}

# TRUE when a fixed-effect name is covered by parameter-names.md: a registered
# name, a member of a registered family (its stem is registered), a name of a
# model lineage, or a covariate effect `e_<cov>_<param>`.
.isRegisteredParameterName <- function(name, conv, stems = .registeredParameterStems()) {
  if (name %in% stems$exact || .isRegisteredStem(name, stems, conv)) {
    return(TRUE)
  }
  if (startsWith(name, "e_") && grepl(conv$covEffectPattern, name)) {
    return(TRUE)
  }
  # Stratum-suffixed (`lcl_female`) and metabolite-suffixed (`lcl_m1`) names
  # need no parser of their own here: their stem is registered.
  toks <- strsplit(name, "_", fixed = TRUE)[[1]]
  if (length(toks) < 2L || any(!nzchar(toks))) {
    return(FALSE)
  }
  for (k in seq_len(length(toks) - 1L)) {
    if (.isRegisteredStem(paste(toks[seq_len(k)], collapse = "_"), stems, conv)) {
      return(TRUE)
    }
  }
  FALSE
}

# Canonical name whose source aliases include `name` or its untransformed
# form (`lbl` -> `BL` -> `lrbase`), case-insensitively; NA when none does.
.parameterAliasCanonical <- function(name, conv, stems = .registeredParameterStems()) {
  cand <- name
  for (p in conv$transformPrefixes) {
    if (startsWith(name, p) && nchar(name) > nchar(p)) cand <- c(cand, substring(name, nchar(p) + 1L))
  }
  hit <- match(tolower(cand), tolower(names(stems$aliases)))
  hit <- hit[!is.na(hit)]
  if (!length(hit)) {
    return(NA_character_)
  }
  unname(stems$aliases[[hit[[1L]]]])
}

.unregisteredParameterNamesPath <- function() {
  p <- system.file("references", "unregistered-parameter-names.txt", package = "nlmixr2lib")
  if (nzchar(p)) {
    return(p)
  }
  stop(
    "Could not locate inst/references/unregistered-parameter-names.txt in the ",
    "nlmixr2lib package. Check the installation.",
    call. = FALSE
  )
}

# Fixed-effect names that shipped before the registration rule existed. One
# name per line; `#` starts a comment.
.readUnregisteredParameterNames <- function(path = .unregisteredParameterNamesPath()) {
  x <- trimws(sub("#.*$", "", readLines(path, warn = FALSE)))
  x[nzchar(x)]
}

.loadUnregisteredParameterNames <- function(force = FALSE) {
  if (!force && !is.null(.covariateRegisterCache$unregisteredParameterNames)) {
    return(.covariateRegisterCache$unregisteredParameterNames)
  }
  out <- .readUnregisteredParameterNames()
  .covariateRegisterCache$unregisteredParameterNames <- out
  out
}

.nlmixr2libCovariateAliasMap <- function() {
  conv <- .loadCanonicalCovariates()
  # Memoised beside the register it is derived from: the checker asks for it
  # once per model and once per covariate-effect parameter, and building it
  # was most of the per-model time in buildModelDb().
  if (is.null(.covariateRegisterCache$aliasMap)) {
    .covariateRegisterCache$aliasMap <- .buildCovariateAliasMap(conv)
  }
  .covariateRegisterCache$aliasMap
}

# Named character vector alias -> canonical name. An alias listed under more
# than one canonical maps to the one written last in the register, and keeps
# the position of its first appearance.
.buildCovariateAliasMap <- function(conv) {
  aliases <- unlist(lapply(conv, `[[`, "aliases"), use.names = FALSE)
  canons <- rep(names(conv), lengths(lapply(conv, `[[`, "aliases")))
  if (length(aliases) == 0L) {
    return(character())
  }
  keys <- unique(aliases)
  lastIdx <- length(aliases) + 1L - match(keys, rev(aliases))
  stats::setNames(canons[lastIdx], keys)
}

# Return TRUE when `name` is a canonical log-transformed PK parameter or
# a metabolite-suffixed PK parameter (`l<base>_<metab>`).
.isPkParam <- function(name, conv) {
  if (name %in% conv$pkParams) {
    return(TRUE)
  }
  for (metab in conv$registeredMetabolites) {
    suf <- paste0("_", metab)
    if (endsWith(name, suf)) {
      base <- substr(name, 1, nchar(name) - nchar(suf))
      if (base %in% conv$pkParams) return(TRUE)
    }
  }
  FALSE
}

# Return TRUE when `name` is a canonical bare PK parameter or a
# metabolite-suffixed bare PK parameter (`<base>_<metab>`).
.isPkBareParam <- function(name, conv) {
  if (name %in% conv$pkBareParams) {
    return(TRUE)
  }
  for (metab in conv$registeredMetabolites) {
    suf <- paste0("_", metab)
    if (endsWith(name, suf)) {
      base <- substr(name, 1, nchar(name) - nchar(suf))
      if (base %in% conv$pkBareParams) return(TRUE)
    }
  }
  FALSE
}

# Compartment name validator. Recognizes:
#   - canonical names from conv$compartments
#   - numbered chains via conv$compartmentRegex
#     (transit/effect/precursor/lat/depot/erythrocytes/reticulocytes/mch/
#     moderator/caseum)
#   - DAR-numbered ADC isoforms via conv$darCompartmentRegex
#   - target species in physiologic compartments via conv$targetLocationRegex
#   - intracellular red-cell analyte pools via conv$rbcCompartmentRegex
#   - method-of-lines diffusion slabs via conv$slabCompartmentRegex
#   - vessel-branching generations via conv$vascularGenerationRegex
#   - metabolite-suffixed compartments: <canonical>_<metab>
.matchesCompartment <- function(name, conv) {
  if (name %in% conv$compartments) {
    return(TRUE)
  }
  if (grepl(conv$compartmentRegex, name)) {
    return(TRUE)
  }
  if (grepl(conv$darCompartmentRegex, name)) {
    return(TRUE)
  }
  if (grepl(conv$targetLocationRegex, name)) {
    return(TRUE)
  }
  if (
    !is.null(conv$pbpkSubCompartmentRegex) &&
      grepl(conv$pbpkSubCompartmentRegex, name)
  ) {
    return(TRUE)
  }
  if (
    !is.null(conv$bacterialSubpopRegex) &&
      grepl(conv$bacterialSubpopRegex, name)
  ) {
    return(TRUE)
  }
  if (
    !is.null(conv$rbcCompartmentRegex) &&
      grepl(conv$rbcCompartmentRegex, name)
  ) {
    return(TRUE)
  }
  if (
    !is.null(conv$slabCompartmentRegex) &&
      grepl(conv$slabCompartmentRegex, name)
  ) {
    return(TRUE)
  }
  if (
    !is.null(conv$vascularGenerationRegex) &&
      grepl(conv$vascularGenerationRegex, name)
  ) {
    return(TRUE)
  }
  for (metab in conv$registeredMetabolites) {
    suf <- paste0("_", metab)
    if (endsWith(name, suf)) {
      base <- substr(name, 1, nchar(name) - nchar(suf))
      if (base %in% conv$compartments) {
        return(TRUE)
      }
      # Compositions of a numbered-chain prefix with a metabolite
      # suffix are canonical: e.g., `transit1_m3g`, `precursor2_dxd`,
      # `lat1_complex`. Used by formation-delay transit chains feeding
      # a metabolite central compartment (deHoogd 2017 morphine model:
      # transit1_m3g..transit5_m3g and transit1_m6g..transit2_m6g).
      if (grepl(conv$compartmentRegex, base)) {
        return(TRUE)
      }
      # Recursive: strip one metabolite suffix and re-check whether
      # the base matches another canonical pattern (compartment list,
      # chain regex, DAR regex, target-location regex, PBPK sub-
      # compartment regex, or another metabolite-suffixed canonical).
      # Lets multi-suffix compartments pass, e.g.
      # `liver_endo_asn1` -> strip `_asn1` -> `liver_endo` -> strip
      # `_endo` -> `liver` (canonical). Used by Ayyar 2024 givosiran
      # parent + metabolite PBPK extraction.
      if (.matchesCompartment(base, conv)) return(TRUE)
    }
  }
  FALSE
}

# TRUE when `name` is a canonical `prob_<endpoint>` PD probability output.
# Observation-variable validator only -- see conv$probOutputRegex for why
# this family is intentionally not accepted as a compartment name.
.matchesProbOutput <- function(name, conv) {
  if (is.null(conv$probOutputRegex)) {
    return(FALSE)
  }
  grepl(conv$probOutputRegex, name)
}

# TRUE when `name` ends with `_<metab>` for any registered metabolite.
.endsWithMetabolite <- function(name, conv) {
  for (metab in conv$registeredMetabolites) {
    if (endsWith(name, paste0("_", metab))) return(TRUE)
  }
  FALSE
}

# TRUE when `name` ends with `_<component>` for any registered CL component.
.endsWithClComponent <- function(name, conv) {
  for (comp in conv$clComponents) {
    if (endsWith(name, paste0("_", comp))) return(TRUE)
  }
  FALSE
}

# TRUE when `name` ends with `_<token>` for a body-weight-dependent-exponent
# shape token (`_bdecoef`, `_bdeexp`).
.endsWithBdeToken <- function(name, conv) {
  for (tok in conv$bdeShapeTokens) {
    if (endsWith(name, paste0("_", tok))) return(TRUE)
  }
  FALSE
}

# TRUE when `name` ends with `_<param>` for any bare PK parameter.
# Used to detect shared-exponent covariate effects like e_wt_cl_q.
.endsWithBarePkParam <- function(name, conv) {
  for (p in conv$pkBareParams) {
    if (endsWith(name, paste0("_", p))) return(TRUE)
  }
  FALSE
}

# Classify a covariate-effect name by its trailing suffix. Returns one of:
#   "two_token"  - matches e_<cov>_<param> with no third-token suffix
#   "metabolite" - matches e_<cov>_<param>_<metab>
#   "shared"     - matches e_<cov>_<param>_<param2> (shared exponent)
#   "component"  - matches e_<cov>_<param>_<component> (multi-CL arm)
#   "bde"        - matches e_<cov>_<param>_bdecoef / _bdeexp (coefficient
#                  or power of a body-weight-dependent exponent)
#   "stratum"    - matches e_<cov>_<param>_<level> for a registered stratum
#                  level (one estimate of the effect per subgroup)
#   "unknown"    - has a third-token suffix that doesn't match any
#                  registered category
.classifyCovEffect <- function(name, conv) {
  if (!startsWith(name, "e_")) {
    return(NA_character_)
  }
  if (!grepl(conv$covEffectPattern, name)) {
    return(NA_character_)
  }
  # A single `<cov>_<param>` pair after the leading `e_` has no third-token
  # suffix. Test this first: its final token is itself a bare PK parameter,
  # so the suffix checks below would otherwise call it "shared".
  rest <- substr(name, 3, nchar(name))
  parts <- strsplit(rest, "_", fixed = TRUE)[[1]]
  if (length(parts) == 2) {
    return("two_token")
  }
  if (.endsWithMetabolite(name, conv)) {
    return("metabolite")
  }
  if (.endsWithClComponent(name, conv)) {
    return("component")
  }
  if (.endsWithBdeToken(name, conv)) {
    return("bde")
  }
  if (.endsWithBarePkParam(name, conv)) {
    return("shared")
  }
  if (!is.null(.parseStratifiedName(name, conv))) {
    return("stratum")
  }
  "unknown"
}
