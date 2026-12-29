# FairVUS Atlas

**Every population has a rarity limit. This measures where each one goes blind.**

Research use only. FairVUS does not classify variants and must not be used for medical decisions.

## The finding

A variant seen **zero times** in a cohort is not proven rare. It is only proven rarer than about
3 / (number of alleles examined) — the classical rule of three. That single fact puts a floor
under every frequency argument in rare-disease genetics, and the floor is different for every
ancestry group, because the reference cohorts are different sizes.

Invert the Whiffin maximum-credible-allele-frequency formula and the floor becomes a statement
anyone can read: **the rarest disease that group can still serve.** We call it the diagnostic
horizon.

### Diagnostic horizon, gnomAD v4

| Ancestry group | People | Smallest threshold reachable | Rarest disease served |
|---|---:|---:|---:|
| European (non-Finnish) | 590,023 | 2.5 x 10^-6 | **1 in 5,909** |
| South Asian | 45,546 | 3.3 x 10^-5 | 1 in 456 |
| African / African American | 37,535 | 4.0 x 10^-5 | 1 in 376 |
| Admixed American | 30,017 | 5.0 x 10^-5 | 1 in 301 |
| East Asian | 22,450 | 6.7 x 10^-5 | 1 in 225 |

The horizon is 3/AN, so it scales linearly with cohort size: the 26-fold gap between the largest
and smallest cohort is also a **26-fold gap in the rarity of disease that can be investigated.**

At a Marfan-level threshold (5 x 10^-6) **one ancestry group out of five** can resolve a variant.
At a Noonan-level threshold (1 x 10^-4) all five can. The inequality is not uniform — it switches
on at a measurable point, and the page shows exactly where.

### What it would cost to close

For a Marfan-level disease every group needs 299,573 people sequenced. Four groups are short by a
combined **1,062,745 participants**. The page multiplies that by a price per genome that you set;
it does not assert one.


## The second finding: how much is unsettled

Across 13 major disease genes, gnomAD's mirror of ClinVar (release 2026-10-11) holds **104,136
classified variants. 49,553 of them — 48% — are still unsettled**: 35,055 classified *uncertain*
and 14,498 *conflicting*.

| Gene | ClinVar variants | Uncertain | Pathogenic / likely | LOEUF |
|---|---:|---:|---:|---:|
| ATM | 18,990 | 8,283 | 3,781 | 0.87 |
| RYR2 | 9,678 | 5,018 | 264 | 0.42 |
| BRCA2 | 20,890 | 4,214 | 5,631 | 0.82 |
| MYH7 | 5,815 | 2,990 | 439 | 0.66 |
| FBN1 | 9,252 | 2,785 | 3,671 | 0.11 |
| BRCA1 | 12,408 | 2,376 | 4,041 | 0.93 |
| SCN5A | 4,926 | 2,333 | 568 | 0.38 |
| CFTR | 5,771 | 2,327 | 1,447 | 1.19 |
| MLH1 | 5,975 | 2,037 | 1,859 | 0.53 |
| LDLR | 4,277 | 1,058 | 1,948 | 1.12 |
| TP53 | 3,702 | 917 | 1,150 | 0.42 |
| PTPN11 | 1,262 | 490 | 201 | 0.15 |
| HBB | 1,190 | 227 | 377 | 2.76 |

Unsettled means no line of evidence was decisive. Population frequency is one of the few things
that can be decisive — and the horizon above says it is available to one ancestry group in five
at Marfan-level rarity. **That is the join between the two halves of this page.**

Per-gene per-ancestry allele counts are not returned by gnomAD's public API; only HBB carries them
here, from the gnomAD browser. The rest of the panel contributes real ClinVar classifications and
constraint. Full per-ancestry counts for every gene need the gnomAD release files.


## The third finding: how thin the evidence is

ClinVar records how much review each classification has had. Across the 104,136 classifications in
this panel:

| Review status | Variants | Share |
|---|---:|---:|
| 0 star — no assertion criteria | 2,493 | 2.4% |
| 1 star — single submitter | 61,055 | 58.6% |
| 2 star — multiple submitters, no conflict | 31,751 | 30.5% |
| 3 star — expert panel | 8,815 | 8.5% |
| 4 star — practice guideline | 22 | 0.0% |

**61% rests on a single submitter or on no stated assertion criteria.** The backlog is both large
and thin.

## A null result, reported

A reasonable guess is that genes intolerant of being broken should accumulate more uncertain
variants. Tested across the 13 genes: Pearson r = -0.43 (p = 0.14), Spearman rho = -0.40 (p = 0.18).
**Not significant at n = 13**, and the panel was hand-picked rather than sampled. The trend leans
negative but the data do not support the claim. It is on the page because a null result is still a
result: the backlog is not explained by how constrained a gene is.


## The fourth finding: some of the backlog is the wrong question

Before any frequency argument there is a prior one: is the gene really tied to the disease? ClinGen's
expert panels grade exactly that. Across the **38 gene-disease assertions** covering this panel,
**11 (29%) are not established** — Limited, Disputed or Refuted.

| Gene | Disease | ClinGen |
|---|---|---|
| RYR2 | arrhythmogenic right ventricular cardiomyopathy | **Refuted** |
| MLH1 | hereditary breast carcinoma | **Refuted** |
| FBN1 | Shprintzen-Goldberg syndrome | Disputed |
| PTPN11 | Costello syndrome | Disputed |
| PTPN11 | cardiofaciocutaneous syndrome | Disputed |
| SCN5A | congenital heart disease | Disputed |
| RYR2 | hypertrophic cardiomyopathy | Limited |
| RYR2 | dilated cardiomyopathy | Limited |
| MYH7 | arrhythmogenic right ventricular cardiomyopathy | Limited |
| MYH7 | congenital heart disease | Limited |
| SCN5A | arrhythmogenic right ventricular cardiomyopathy | Limited |

**12,663 of 35,055 uncertain variants (36%) sit in genes carrying a Disputed or Refuted link.** A
variant cannot be uncertain for a disease the gene does not cause. That does not make those variants
benign — it means the question was aimed at the wrong target.

ClinGen also gives mode of inheritance: **6 of 13 genes have at least one recessive disease**
(ATM, BRCA1, BRCA2, CFTR, HBB, MLH1). The recessive formula uses the square root of prevalence, so
reading those with the dominant setting gives the wrong threshold. The page does not switch
automatically, because one gene can cause both — HBB causes beta-thalassemia recessively and
dominant beta-thalassemia dominantly.

ClinGen's clinical actionability tables refused the request (HTTP 403, "Please contact the site
owner for access"), so no actionability data is carried here.


## The fifth finding: the data gap is not the research gap

Sources: PubMed (NCBI) and RCSB PDB.

| Population | GWAS papers | Behind on literature | gnomAD alleles | Behind on data | Reading |
|---|---:|---:|---:|---:|---|
| European | 4,180 | 1.0x | 1,180,046 | 1.0x | the reference |
| East Asian | 2,969 | **1.4x** | 44,900 | **26.3x** | studied, not sampled |
| African | 945 | 4.4x | 75,070 | 15.7x | mixed |
| South Asian | 222 | **18.8x** | 91,092 | **13.0x** | behind on both |

**These are two different problems.** East Asian genomics has the papers but not the reference
cohort: the fix is sequencing, not more studies. South Asian genomics is behind on both and needs
both. Treating "diversity in genomics" as a single problem gets one of these wrong.

### A methodological warning, kept on the page

Searching the exact phrase "East Asian ancestry" returns 64 papers and implies a 25x gap. Searching
"East Asian" OR Chinese OR Japanese OR Korean returns 2,969 and gives 1.4x — **understated 46-fold
by one wording choice.** East Asian genetics is largely published under national terms, not the
ancestry label gnomAD uses. Any literature figure here is an order of magnitude, not a measurement.

### Evidence supply per uncertain variant

| Gene | Uncertain | Papers | PDB structures | VUS/paper | VUS/structure |
|---|---:|---:|---:|---:|---:|
| RYR2 | 5,018 | 202 | 60 | **24.8** | 84 |
| MYH7 | 2,990 | 322 | 43 | 9.3 | 70 |
| FBN1 | 2,785 | 321 | 5 | 8.7 | **557** |
| ATM | 8,283 | 1,049 | 211 | 7.9 | 39 |
| TP53 | 917 | 2,507 | 282 | 0.4 | 3 |

RYR2 carries 25 uncertain variants for every paper ever written about it. FBN1 carries 557 for every
solved structure — a large extracellular protein that resists crystallography, so the structural
route to resolving its variants barely exists.

## A second null result

Does more research mean fewer uncertain variants? Spearman rho = +0.03 (p = 0.92) for papers,
rho = -0.31 (p = 0.30) for structures. **No association either way.** Gene popularity does not clear
the backlog — consistent with the rest of the argument: what is missing is not attention but the
particular evidence that settles a frequency question, and that comes from cohorts, not citations.
n = 13 hand-picked genes, so a weak test rather than a refutation.



## The sixth finding: the power gap is independent of classification

Per-variant ClinVar records were joined to the HBB frequency rows by variant id — **255 of 399
matched.** Running the power analysis separately on each ClinVar class, at a 5x10^-6 threshold:

| ClinVar class | Variants | Too common somewhere | Undecidable in all 5 | Mean groups undecidable |
|---|---:|---:|---:|---:|
| Pathogenic / likely | 30 | 11 | 7 | 3.80 / 5 |
| Uncertain (VUS) | 61 | 18 | 14 | **4.02 / 5** |
| Conflicting | 34 | 21 | 2 | 3.38 / 5 |
| Benign / likely | 119 | 43 | 36 | 3.87 / 5 |

**The last column barely moves.** A benign variant and an uncertain one are equally hard to judge on
frequency in a small cohort. The shortfall is a property of the cohorts, not of the variants — which
is why the backlog is not a curation problem that more careful reading would fix.

### A quality check that catches a real mistake

16 gene-group pairs where a ClinVar *pathogenic* variant is too common for the threshold. These are
**not ClinVar errors.** HBB causes recessive disease, and carrier frequencies are high where the
disease is common. The top entry is **p.Glu122Gln (HBB c.364G>C, Hb D-Punjab)** at a 95% lower bound
of **4.7x10^-3 in South Asians** — genuinely pathogenic, and common precisely where the disease is.
Switching the model to Recessive changes the flags. The panel exists to catch the error, not to
accuse the database.

Hb D-Punjab identity confirmed against PubMed (Adekile et al., *Hemoglobin* 43:83-87, 2019,
doi:10.1080/03630269.2019.1610427), not asserted from memory.

### Variant types present

All classified variants are SNVs or small indels: missense (36 of the uncertain set), 3' UTR,
synonymous, intronic, splice region, splice acceptor/donor, frameshift, stop gained. **No copy-number,
structural or mitochondrial variants** — those need separate datasets, and the rule of three does not
transfer to them unchanged.


## The seventh finding: the variants that most need ancestry data are where it is scarcest

Every variant was tested against every ancestry group — **1,900 Fisher exact tests**, one-sided,
controlled at a 5% false discovery rate (Benjamini-Hochberg), keeping results with at least 3 copies.

**77 genuine enrichments survive. 28 of them are absent from every other group entirely.**

| Ancestry group | Significant enrichments | Resolvable at 5x10^-6? |
|---|---:|---|
| African | 25 | no, 8.0x short |
| South Asian | 23 | no, 6.6x short |
| East Asian | 12 | no, 13x short |
| European | 9 | **yes** |
| Admixed American | 8 | no, 10.0x short |

**12 of those enrichments are in variants ClinVar calls uncertain — and 6 of the 12 are South
Asian**, in a cohort too small to resolve them. African and South Asian variants carry the most
ancestry-specific signal and are among the least resolvable. The whole argument of this page,
arriving from a different direction.

Enrichment is **not** pathogenicity. Drift, founder effects and population structure all produce
real frequency differences in variants that do nothing. What enrichment shows is that a *pooled*
frequency would mislead for that variant.

## Evidence inventory: what is missing, not what is negative

Every worked example now ends with an inventory of the eight evidence lines — population frequency,
ancestry disparity, ClinVar record, consequence, structural context, literature, functional assay,
segregation — each marked available or **not retrieved**.

"Not retrieved" means the page did not look, or could not. It never means the evidence was sought
and found negative. That distinction is the difference between a research tool and a misleading one.


## The simulator, and a limit of our own headline number

The horizon says whether a cohort *could* settle a variant. The simulator says what that cohort
would actually observe, and with what probability — expected copies, a 95% interval, the chance of
seeing none, and the chance of reaching each verdict. Poisson, computed in the browser from the same
incomplete-gamma routine as the frequency bounds, and checked against scipy.

Building it exposed two things about our own figures.

**1. The boundary is exact, not strict.** AN = 3/limit is where the 95% upper bound *touches* the
limit, not where it falls below it. At exactly 599,146 alleles, afHigh(0) = 5.000000x10^-6 — equal to
the limit to floating point. To *strictly* exclude a never-observed variant you need one allele more.
The page treats touching as resolvable, which is the conventional reading of the rule of three, but
the distinction is real and is now stated.

**2. "299,573 people per group" is the best case, not a guarantee.** That figure assumes a variant
genuinely absent from the sample. A variant sitting exactly at the threshold, in a cohort of exactly
that size, has about a **3% chance** of being called too common and **no chance** of being excluded.

**Thresholds are not detectors.** They settle variants clearly on one side. Variants near the line
stay unresolved almost regardless of cohort size — a property of the question, not of the data.


## The eighth finding: the result holds at twelve times the scale

On 13 genes, 29% of ClinGen gene-disease assertions were not established. That could have been an
artefact of a small hand-picked panel, so the panel was expanded to **154 genes and 275 assertions**.

| | Assertions | Not established | Rate |
|---|---:|---:|---:|
| Original 13 genes | 38 | 11 | 28.9% |
| Expansion (141 genes) | 237 | 54 | 22.8% |
| **Combined** | **275** | **65** | **23.6%** |

Fisher exact p = 0.41 between the two panels — no detectable difference. **The finding holds**
(95% CI 18.9-28.9%).

### Scaling up found something new

Disputed gene-disease links are not spread evenly. They cluster hard by disease area.

| Disease area | Genes | Assertions | Not established |
|---|---:|---:|---:|
| Inherited cardiac | 22 | 58 | **41%** |
| Hereditary cancer | 30 | 63 | 35% |
| Renal/eye/ear/muscle/blood | 40 | 57 | 9% |
| Neurological | 29 | 32 | 6% |
| Metabolic / endocrine | 20 | 27 | **4%** |

chi-square across five areas: **p = 9.0x10^-7**. Cardiac vs metabolic: odds ratio 18.4,
Fisher exact p = 2.4x10^-4. A gene-disease claim in cardiac genetics is about **11x more likely**
to be unestablished than one in metabolic genetics.

**This is about curation, not biology.** Cardiac and cancer panels were among the first curated at
scale and carry many candidate genes proposed before exome sequencing, so there is more for ClinGen
to have disputed. A low rate can mean the links are solid *or* that fewer have been examined. The
denominator is assertions ClinGen has made, not every claim in the literature.

**52 of 154 genes (34%)** have at least one recessive disease, where the dominant default gives the
wrong threshold.

What this panel is **not**: variant-level data. Only HBB carries per-ancestry allele counts, so the
power analysis cannot run on the other 141 genes.

## Research-integrity features

- **Sources tab** — every database with its release, retrieval date, genome build, what it is used
  for, and its licence. Eight sources, nothing from memory.
- **Genome build is explicit.** All coordinate data is **GRCh38** (gnomAD v4). The page holds no
  GRCh37 data and does not convert between builds; a GRCh37 coordinate will not match.
- **Downloadable analysis record** (.txt) — every model parameter, every cohort size, the computed
  horizon per group, all source releases, and the formulas, with an ISO timestamp. Attach it to a
  notebook or manuscript so a reader can reproduce exactly what you saw.
- **Downloadable cohort table** (.csv) — machine-readable, with gnomAD's real allele numbers kept
  alongside any edited ones.
- **Batch file upload** — .csv, .tsv or .txt, header row ignored, read in your browser with nothing
  uploaded. Unrecognised lines are listed, with a count of how many of N were recognised.
- **Batch CSV download** of results.

## What this page deliberately does not do

These are decisions, not gaps.

- **It does not classify variants.** No ACMG/AMP codes are assigned and no pathogenicity is called.
  The page's integrity rests on reporting evidence rather than verdicts; a half-implemented ACMG
  engine would invite exactly the clinical use the disclaimer warns against.
- **It has no accounts, server or database.** Everything runs in the browser. There is nothing to
  breach, nothing to pay for, and nothing to maintain.
- **It does not convert genome builds.**
- **It makes no predictions.** No pathogenicity predictor and no AI-generated interpretation. Every
  number traces to a source in the Sources tab.

## The cohort planner

Every allele number on the page is editable. Enter the size of a cohort you are proposing and all
eight views recompute, with a banner marking the figures as a projection rather than gnomAD v4.

Setting South Asian to 500,000 people moves that group's horizon from 1 in 456 to **1 in 5,007** —
past the Marfan threshold — taking the panel from 1 of 5 groups resolvable to 2 of 5, and dropping
the cost to close from $531 m to $404 m at $500 per genome.

## The eighteen views

| View | What it answers |
|---|---|
| **Start here** | What the page argues, the four findings, and where to go |
| **Horizon** | Where does each ancestry group go blind, and how far apart are they? |
| **Closing the gap** | How many people and how much money would parity take? Edit any cohort size and watch every view recompute. |
| **Variant** | Is this variant too common in any group — and was each group large enough to tell? |
| **Gene** | All 399 HBB variants, filterable by "too common", "hidden by the worldwide average", "undecidable" |
| **Power gap** | Required against actual allele number per group, and the share of variants that cannot be judged |
| **Simulator** | What a cohort of any size would observe: expected copies, intervals, decision probabilities |
| **Batch** | Paste variant IDs, protein changes or raw allele counts; copy the result as CSV |
| **VUS atlas** | 104,136 real ClinVar classifications across 13 genes, review quality, the constraint test, against the power limit |
| **Spectrum** | All five ClinVar classes and every variant type against the power verdict; pathogenic-variant quality check |
| **Disparity** | Which variants genuinely differ by ancestry: 1,900 tests, FDR-controlled |
| **Panel** | 154 genes, 275 ClinGen assertions: the 13-gene finding tested at scale |
| **Clinical** | ClinGen's grading of all 38 gene-disease assertions, inheritance, dosage sensitivity |
| **Evidence** | PubMed and PDB: research attention against cohort size, and evidence supply per variant |
| **Example** | One variant worked end to end in six steps, every number shown |
| **Method** | The four-step derivation, failure modes, glossary, citations |
| **Audit** | 40 checks recomputing every published figure, plus a SHA-256 file manifest |
| **Sources** | Every database, release, retrieval date, build and licence; downloadable analysis record |



## Audit: every published figure recomputed from source

A dashboard can display a number that no longer matches the data behind it. So every figure on this
page is recomputed from its source file and checked.

**40 checks. 0 failures.**

| Group | What is verified |
|---|---|
| Variant record integrity | IDs parse, no duplicates, one chromosome, contiguous 1,222 bp region, 10 fields per row |
| Allele arithmetic | ac <= an per group and worldwide, no negatives, group sums never exceed worldwide, frequencies in [0,1], cohort sizes match the published horizon figures |
| Cross-file references | Every ClinVar join and every disparity result maps to a real variant (0 orphans); gene sets nest correctly across all five data files; every ac/an in disparity.js re-read from data.js |
| Headline figures | 104,136 ClinVar total, 35,055 uncertain, 49,553 unsettled, 61.0% at 0-1 star, 275 panel assertions, 65 not established (23.6%), 52 recessive genes, 77 significant disparities |
| Provenance | Source, build, retrieval date, ClinVar release identical across files, groups declared, coverage caveat present |

Plus a **SHA-256 manifest** of all ten files. If a file changes, its checksum changes, and the
figures are no longer the audited ones.

### What the audit cannot tell you

- It checks that the page agrees with *its own data*. It cannot check the data against gnomAD,
  ClinVar or ClinGen — that needs a re-fetch.
- It checks arithmetic and references, not scientific judgement. A number can be internally
  consistent and still answer the wrong question.
- **Passing is the floor, not the ceiling.** It means nothing is broken, not that anything is important.

## Verify it yourself

```
python3 validate.py        # needs node and scipy
```

`validate.py` pulls the statistics straight out of `fairvus.js` and re-derives every quantity with
scipy — so the two implementations are genuinely independent, not one copied from the other. It
covers the inverse incomplete gamma, the rule-of-three constant, filtering allele frequency, the 95%
upper bound, Whiffin Table 2 (dominant and recessive), required cohort size, the boundary case,
degenerate inputs, and cohorts from 100 to 10^8 alleles. **29 checks, all passing.** It exits
non-zero on failure, so it runs in CI.

### What writing the tests found

An external audit noticed `classify()` comparing strictly (`afHigh < limit`) while the horizon
compared inclusively (`limit >= 3/AN`). That was a genuine inconsistency and is now fixed — one
convention: a bound at or below the limit counts as resolved.

Testing it exposed something sharper. **The exact boundary is not representable.** The browser
inverts the incomplete gamma by bisection to about 1e-13 relative, so the bound lands a few units in
the last place either side of the limit and never exactly on it (measured: 3.4e-14 relative). The
test suite therefore checks each side of the boundary rather than equality on it.

## Method and sources

- Frequency threshold: Whiffin N, Minikel E, Walsh R, et al. *Genetics in Medicine* 19:1151-1158 (2017).
  The three presets reproduce their Table 2 exactly (Marfan 5e-6, Noonan 1e-4, CPVT 1e-5).
- Allele counts: gnomAD v4 joint frequencies, gnomad.broadinstitute.org
- ClinVar classifications as mirrored by gnomAD v4, release 2026-10-11, via the gnomAD GraphQL API.
  Not for clinical or diagnostic use.
- ClinGen Gene-Disease Validity and Dosage Sensitivity, clinicalgenome.org. CC0.
- PubMed, pubmed.ncbi.nlm.nih.gov, retrieved 2026-12-29.
- RCSB PDB, rcsb.org. CC0.
- Loss-of-function constraint from gnomad_r4. gnomAD flags some scores as unreliable and does not
  return the flags through this API.
- 95% filtering allele frequency per genetic ancestry group; Poisson bounds for the power model.
- The JavaScript statistics were checked against scipy (agreement to 1e-13) and against gnomAD's
  own published filtering allele frequency.

## What this is not

- A statement about **cohort size**, not about any population's biology or health.
- The rule of three describes the best case: a variant genuinely absent from the sample.
- Frequency is one line of evidence. A variant inside its horizon is not thereby benign, and one
  beyond it is not thereby pathogenic — it is unresolved.
- Cohort sizes are read from the allele numbers in the loaded gene, which vary a little site to site.

## Put it online for free (GitHub Pages)

1. On github.com click **New repository**. Name it `fairvus`. Choose **Public**. Create it.
2. Click **uploading an existing file** and drag in all twelve files.
3. Open **Settings**, then **Pages** in the left menu.
4. Set Source to **Deploy from a branch**, branch **main**, folder **/ (root)**. Save.
5. Wait two or three minutes and reload. Your address appears at the top.

Hosted this way the search box can also query gnomAD live for any gene. That code path is written
but untested, so check it once the site is up.

## Files

| File | What it is |
|---|---|
| `index.html` | Layout and styles |
| `fairvus.js` | Statistics, the seven views, charts |
| `data.js` | 399 real HBB variants from gnomAD v4, with per-ancestry counts |
| `genes.js` | ClinVar classifications and constraint for 13 disease genes |
| `clingen.js` | ClinGen gene-disease validity and dosage sensitivity |
| `evidence.js` | PubMed article counts and RCSB PDB structure counts |
| `hbb_clinvar.js` | 255 per-variant ClinVar records joined to HBB by variant id |
| `disparity.js` | 77 FDR-significant ancestry enrichments across 72 variants |
| `panel.js` | ClinGen validity for 154 genes, 275 assertions |
| `qa.js` | The 40-check audit result and file manifest |
