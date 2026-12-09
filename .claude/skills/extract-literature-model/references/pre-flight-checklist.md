# Pre-flight checklist — stop-and-ask triggers

Read this once at dispatch, before starting the 6-phase workflow. Every trigger below is a hard stop: sidecar-ask the operator and wait. A trigger is **not advisory** — silent best-guesses ship as bugs the operator cannot retroactively correct without re-running the whole extraction.

## Standing default — replicate the author's modeling structure

**Default — replicate the author's structure.** Policy and decision table live in `references/replicate-author-structure.md`. Sidecar ONLY when (a) NONMEM/other-platform features can't be expressed in rxode2/nlmixr2, or (b) the paper text leaves model intent genuinely ambiguous after careful reading. Do NOT sidecar to ask "which model do you want?"

## Standing default — author-surname normalization

**Author-surname normalization is a hard default — no sidecar.** Apply silently for filename, function name, vignette basename, branch, PR title. Full table + rules: `references/parameter-names.md` § "Author-surname normalization". A genuinely ambiguous corporate-author convention or a transliteration with multiple accepted literary forms remains a normal sidecar.

## Source acquisition (Phase 1)

- **Lead PDF or supplement missing and OA acquisition failed: not a trigger.** Record it in `needs_acquisition.jsonl` with the register's `append` command and defer (SKILL.md Phase 1 Step 0; `references/oa-acquisition.md`, When to give up and Writing the row).
- **Paper-identity mismatch.** The on-disk file's title / first-author / journal / year / drug disagrees with the task's `Paper metadata` block. Sidecar with both actual and expected metadata.
- **Abstract only on disk.** The trimmed `.md` is < ~3 KB or the raw PMC XML / PDF only contains front matter + abstract. Population-PK parameter values are not in an abstract.
- **Upstream popPK dependency missing.** The current paper's PD model fixes PK parameters from a separate publication that is not on disk. Sidecar with the identifiable upstream paper (queue as dependency) or with the unidentifiable case (operator decision).
- **Systematic review / meta-analysis source.** The source catalogs other authors' models without developing an original one. Default action: skip and queue cited primary papers. Sidecar with the cited-primary list.

## Multi-model and ambiguity (Phase 1)

- **Multiple models in one paper — sidecar only when infeasible or genuinely ambiguous.** Default: replicate the author's structure (see "Standing default" above). Sidecar ONLY when (a) replicating uses NONMEM features rxode2 / nlmixr2 cannot express, or (b) the paper text leaves the count + role of models genuinely uncertain after careful reading. Do NOT sidecar to ask "which one do you want?" — extract all of them as the authors built them.
- **Parameter values look like initial estimates, not final.** Confirm against published point-estimate tables before treating any `$THETA` / `$OMEGA` initial as final.
- **Covariate encoding ambiguous.** Reference category, units, transformation not fully specified.
- **Source column name not in `inst/references/covariate-columns.md`.** Propose a new entry and confirm before adding.
- **Source column is an alias of an existing canonical name with value inversion or reference-category flip.** Confirm sign and reference-category implications.
- **Parameter name not in `references/parameter-names.md`.** Trivial notation differences (case, NONMEM `V1`/`V2`/`V3` → `vc`/`vp`/`vp2`, paper's `Kel` → canonical `kel`, etc.) translate silently. Any *new structural concept* (new clearance-component suffix like `cl_renal_intermittent`, new transform prefix, new endogenous-system parameter family, etc.) requires a sidecar BEFORE drafting the model. Propose: canonical name, role (one sentence), source paper's local name(s) it replaces, and any cross-precedent in existing registered models. Do not invent a "seems obvious" name silently.
- **Compartment name not in `references/compartment-names.md`.** Trivial casing differences translate silently. Any *new compartment role* (new endogenous-state compartment, new drug-suffix pattern beyond the registered list, new effect-compartment variant) requires a sidecar BEFORE drafting. Never introduce numbered `cmt1` / `cmt2` / `compartment_3` placeholders silently — propose a canonical role-based name and confirm. Same applies to drug-specific suffix patterns: don't extend `_tfvdp` → `_newdrugX` without operator sign-off on the suffix.

## Worktree state (Phase 2)

- **Worktree branch already pushed in a prior run.** `git log origin/<branch>..HEAD` shows no new commits and the branch exists upstream with task content. Sidecar to decide: verify and exit, or tear down and re-extract.

## Mandatory pre-skip check - look inside the figure panels

**Before any report may record a "parameters unreported" skip - a `skip_reason` in the `no-structural-model` / `parameters-unreported` / `nca-only` family, or a sidecar option arguing the model cannot be reconstructed - pull the publisher's figure files and read them.** A parameter value printed as an annotation *inside a plot panel* is invisible to every text-based path: the `_trimmed.md` (where the figure collapses to `<!-- image -->`), `pdftotext`, and docling all miss it. Such a value is a printed value carrying full printed-value authority, not a digitised one - no curve is fitted and no pixel measured.

How to look:

- EuropePMC: `https://www.ebi.ac.uk/europepmc/webservices/rest/{PMCID}/supplementaryFiles` returns a zip containing the publisher's `grN.jpg` figure files at native resolution.
- Lead PDF on disk: `pdftoppm -r 300 -f <page> -l <page> -png <paper>.pdf out`, then crop the annotation region and upscale it before reading.

Record in the report *which* figures were looked at. The tell that makes this check high-yield: **a two-parameter model form (Emax / Imax / Hill / linear-slope) where exactly ONE parameter is reported in the text** - the missing one is very often in the panel.

Founding case: `Siemers_2025_sabirnetug`. That paper's `EC50 = 136 ng/mL` appears *only* inside the Fig. 3 plot panel - not in the prose, not in Table 3, not in the figure caption, not in the supplement. An earlier task (`agcand_13066760`) verified all four of those negatives, concluded the Emax model was unreconstructable, and skipped the paper. The value was there the whole time.

## Parameter sourcing (Phase 4)

- **Required parameter absent from every on-disk source.** Don't substitute from training data. Establish "absent" only after running the mandatory pre-skip figure-panel check above. Sidecar with options: (A) author-correspondence email, (B) approximate (QSS / steady-state / fixed-from-class) and document in vignette Errata, (C) skip.
- **`$THETA` reported with 0% RSE but no FIX flag.** Could be fixed or estimated; the encoding choice (`fixed()` wrapper or not) materially affects re-fits.
- **NCA disagreement > ~20%.** PKNCA output disagrees with published NCA after careful review. Do not tune — confirm the source has been correctly transcribed first.

## PBPK / QSP / MBMA specifics (Phase 1 Step 3a)

See `references/pbpk-qsp-mbma.md` for the discipline; this checklist enumerates only the stop-and-ask triggers.

- **PBPK / QSP parameter not in any on-disk source.** Stricter than popPK: never substitute from "a representative PBPK paper for the same drug class" unless that paper is explicitly cited AND on disk. Sidecar instead.
- **Source only states "we used SimCYP's standard whole-body model" without writing out ODEs.** The model is not reproducible from on-disk sources. Sidecar or skip — do not fill in from training-data knowledge of typical SimCYP parameterizations.
- **MBMA paper reports only summary parameter point estimates without per-study weights / variance estimates.** Sidecar before drafting.

## Environment failures (Phase 6)

- **C-level segfault during `devtools::check()` or vignette rendering.** Broken R / rxode2 / nlmixr2 install. Sidecar — do not paper over with `--no-build-vignettes`.
- **`timeout 300 rmarkdown::render()` exits 124.** Vignette > 5 minutes. Reduce simulation size before committing; do not skip the time budget.

## Erratum search inconclusive

- **Paywalled erratum journal or ambiguous correction notice.** Ask the user whether any corrections apply before treating the main paper's values as final.

## Refusal handling

- **Content-policy refusal on legitimate clinical-trial content.** Drug + dose + indication + AE language is normal in pharmacometric papers and is not a safety concern. Sidecar with: (A) rephrase and continue, (B) skip the affected section and document in Errata, (C) defer pending operator review.

## Ambiguity format

When a stop-and-ask trigger fires, use this fixed format:

> Ambiguity at [source location]. Two plausible interpretations: (A) …, (B) …. Which applies?

Stop, ask, wait. Do not guess past the trigger. If you find yourself thinking "I'll just pick the safest option and move on," that itself is a stop-and-ask signal.
