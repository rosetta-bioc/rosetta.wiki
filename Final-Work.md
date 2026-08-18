<p align="center">
  <img src="https://raw.githubusercontent.com/rosetta-bioc/rosetta/main/assets/icon-square.svg" width="110" alt="rosetta logo"/>
</p>

<h1 align="center">GSoC 2026 Final Report — <code>rosetta</code></h1>

<p align="center">
  <b>Hardening Bioconductor Wrappers for Python</b><br/>
  <sub>Google Summer of Code 2026 · The R Project for Statistical Computing</sub>
</p>

<p align="center">
  <a href="https://pypi.org/project/rosetta-bioc/"><img src="https://img.shields.io/pypi/v/rosetta-bioc" alt="PyPI"/></a>
  <a href="https://doi.org/10.5281/zenodo.21181564"><img src="https://zenodo.org/badge/DOI/10.5281/zenodo.21181564.svg" alt="DOI"/></a>
  <a href="https://opensource.org/licenses/MIT"><img src="https://img.shields.io/badge/License-MIT-green.svg" alt="MIT"/></a>
</p>

---

## At a glance

| | |
|---|---|
| **Contributor** | Catherine Chi Chung ([@usacchung](https://github.com/usacchung)) |
| **Organization** | The R Project for Statistical Computing |
| **Mentors** | John Muirhead-Gould (Nodes Bio, Inc.) · Prof. Matias Salibian-Barrera (UBC Statistics) |
| **Project size** | Large — 350 hours, 12 weeks |
| **Coding period** | May 26 – August 25, 2026 |
| **Project repository** | https://github.com/rosetta-bioc/rosetta |
| **Package on PyPI** | [`rosetta-bioc`](https://pypi.org/project/rosetta-bioc/) |
| **Documentation** | <!-- TODO: mkdocs site URL, e.g. https://rosetta-bioc.github.io/rosetta/ --> |
| **Archived release** | [10.5281/zenodo.21181564](https://doi.org/10.5281/zenodo.21181564) |
| **Version at start / end** | `v0.1.0.dev` → `v0.3.2` |
| **License** | MIT |

> **How to read this report.** Everything described below lives in the
> [`rosetta-bioc/rosetta`](https://github.com/rosetta-bioc/rosetta) repository. Each
> deliverable links to the release that contains it; the
> [CHANGELOG](https://github.com/rosetta-bioc/rosetta/blob/main/CHANGELOG.md) is the
> authoritative, dated record of what landed when.

---

## 1. Goals of the project

Bioinformaticians routinely work in Python for data wrangling, machine learning, and
plotting — but the gold-standard differential expression tools (DESeq2, edgeR, limma)
are R/Bioconductor packages. The usual workarounds all hurt: switch to RStudio
mid-analysis, hand-write `rpy2` boilerplate with manual type conversion, or rely on
partial Python reimplementations that risk subtle statistical differences.

**`rosetta` wraps the real R packages instead of reimplementing them.** pandas
DataFrames go in, pandas DataFrames come out, and the statistics run in the original,
peer-reviewed R code.

At the start of GSoC, `rosetta` was a working prototype: a bridge layer, basic type
conversion, six thin wrappers, and 33 tests. The project's goal for the summer was to
turn that prototype into something a researcher could actually publish with. Three
concrete objectives:

1. **Deepen the wrappers** — expose the parameters that matter for publication-quality
   analysis (shrinkage, contrasts, LFC thresholds, GSEA, `FindMarkers`, ordination),
   not just the happy path.
2. **Give the library a real API shape** — a three-tier design so a one-liner in a
   notebook and a fully-specified multi-factor model are both first-class, with an
   escape hatch to raw R for anything not yet wrapped.
3. **Make it trustworthy** — expand the test suite, validate output against direct R
   on published datasets, and document everything.

---

## 2. What I did

### 2.1 Timeline

```mermaid
gantt
    title rosetta — GSoC 2026 coding period
    dateFormat  YYYY-MM-DD
    axisFormat  %b %d

    section Phase 1 · Deepen wrappers
    DESeq2 — shrinkage, contrasts, LFC   :p1a, 2026-05-26, 7d
    edgeR + limma — TREAT, QL, decideTests :p1b, after p1a, 7d
    clusterProfiler — ORA + GSEA          :p1c, after p1b, 7d
    Seurat + phyloseq — markers, ordination :p1d, after p1c, 7d

    section Phase 2 · API + backends
    Tier 1 Quick API                      :p2a, 2026-06-23, 7d
    Tier 2 class-based API                :p2b, after p2a, 7d
    Tier 3 R escape hatch                 :p2c, after p2b, 7d
    subprocess/Rscript fallback           :p2d, after p2c, 7d
    Midterm evaluation                    :milestone, m1, 2026-07-14, 0d

    section Phase 3 · Trust + docs
    Validation vs direct R                :p3a, 2026-07-21, 7d
    Property-based + integration tests    :p3b, after p3a, 7d
    Docs site, tutorial, guides           :p3c, after p3b, 7d
    JOSS paper, polish, final report      :p3d, after p3c, 7d
    Final evaluation                      :milestone, m2, 2026-08-25, 0d
```

<!-- GitHub wiki renders the Mermaid block above natively. If you prefer a static
     image (or the wiki theme mangles it), delete the block and use this instead:
     ![12-week timeline](timeline.svg)   — upload timeline.svg to the wiki repo first. -->


### 2.2 Phase 1 — Deepening the wrappers (Weeks 1–4)

The prototype could run DESeq2. It could not run the DESeq2 analysis that appears in
a paper. Phase 1 closed that gap.

| R package | What was added | Landed in |
|---|---|---|
| **DESeq2** | Modular `run_deseq2()` / `get_results()` / `lfc_shrink()` split; `lfcShrink` with apeglm / ashr / normal; `contrast=[...]`; `resultsNames()`; `preview_design()`; `lfcThreshold` as proper hypothesis testing rather than post-hoc filtering | [`v0.1.0`](https://github.com/rosetta-bioc/rosetta/releases/tag/v0.1.0) |
| **edgeR** | Quasi-likelihood pipeline, `glmTreat()` TREAT threshold testing, contrast matrices | [`v0.2.0`](https://github.com/rosetta-bioc/rosetta/releases/tag/v0.2.0) |
| **limma** | limma-voom with `contrast.matrix`, `treat()`, `decideTests()`; new `rosetta/stats/` module (`treat.py`, `design.py`, `decide.py`) shared across wrappers | [`v0.2.0`](https://github.com/rosetta-bioc/rosetta/releases/tag/v0.2.0) |
| **clusterProfiler** | ORA **and** GSEA class wrappers; `enrichGO`, `enrichKEGG`, `gseGO`, `gseKEGG`; `_run_r_enrichment()` facade so all four share one code path | [`v0.2.1`](https://github.com/rosetta-bioc/rosetta/releases/tag/v0.2.1) |
| **Seurat** | Class-based wrapper with `run_standard_pipeline()` and `find_markers()`; correct `ident.1`/`ident.2` R naming; `Idents<-` setter through rpy2 | [`v0.2.2`](https://github.com/rosetta-bioc/rosetta/releases/tag/v0.2.2) |
| **phyloseq** | Class wrapper with `estimate_richness()` and `run_ordination()` | [`v0.2.2`](https://github.com/rosetta-bioc/rosetta/releases/tag/v0.2.2) |

Beyond the original six, two wrappers were added that were not in the proposal:
**normalization** (`vst()`, `rlog()`, `tmm_normalize()`) and **VariantAnnotation**
(`read_vcf`, `locate_variants`, `predict_coding`, `VCF` class), both in
[`v0.3.0`](https://github.com/rosetta-bioc/rosetta/releases/tag/v0.3.0).

*(Pull requests for every row are listed week-by-week in [§5](#5-code-merged-upstream).)*

### 2.3 Phase 2 — The three-tier API (Weeks 5–8)

The central design question of the summer: how do you serve a graduate student who
wants one line in a notebook *and* a statistician who needs `duplicateCorrelation`
and a custom contrast matrix, without building two libraries?

The answer was three tiers over one implementation.

```mermaid
flowchart TB
    subgraph U["Your Python code"]
        T1["<b>Tier 1 — Quick</b><br/>quick_deseq2 · quick_edger<br/>quick_seurat · quick_phyloseq<br/><i>one call, notebook-ready</i>"]
        T2["<b>Tier 2 — Class-based</b><br/>DESeq2() · Seurat() · Phyloseq()<br/>Limma() · EdgeR() · ClusterProfiler()<br/><i>stateful, chainable, every R kwarg</i>"]
        T3["<b>Tier 3 — Escape hatch</b><br/>model.r_obj<br/>model.run_r_script()<br/><i>raw rpy2, nothing hidden</i>"]
    end

    T1 --> BR
    T2 --> BR
    T3 --> BR

    subgraph CORE["rosetta core"]
        BR["_bridge.py<br/><sub>one lazy R session · pandas &#8596; data.frame</sub>"]
        DEP["_deps.py / _detect.py<br/><sub>Bioconductor detection</sub>"]
        ERR["_errors.py<br/><sub>R errors &#8594; Python exceptions</sub>"]
        CG["codegen.py<br/><sub>emits the equivalent R script</sub>"]
    end

    BR --> DEP
    BR --> ERR
    BR --> CG

    BR --> R

    subgraph R["R / Bioconductor"]
        RP["DESeq2 · edgeR · limma<br/>clusterProfiler · Seurat · phyloseq<br/>VariantAnnotation"]
    end

    R --> OUT["<b>RosettaDataFrame</b><br/><sub>pandas subclass · .report() · .volcano() · .ma_plot()</sub>"]

    style T1 fill:#e8f1fc,stroke:#2a78d6,color:#0b0b0b
    style T2 fill:#fdefe7,stroke:#eb6834,color:#0b0b0b
    style T3 fill:#e4f6ef,stroke:#1baf7a,color:#0b0b0b
    style OUT fill:#f6f5f2,stroke:#8a8880,color:#0b0b0b
```

<!-- Static alternative if you'd rather not use Mermaid:
     ![rosetta architecture](architecture.svg)   — upload architecture.svg to the wiki repo first. -->


**What each tier looks like in practice:**

```python
import rosetta as rb

# Tier 1 — one call, done
results = rb.quick_deseq2(counts_df, metadata_df, design="~ condition")
results.report()

# Tier 2 — build up state, chain, control every step
model = rb.DESeq2(counts_df, metadata_df, design="~ batch + condition")
model.run_deseq()
res    = model.get_results(contrast=["condition", "treated", "control"], alpha=0.05)
shrunk = model.lfc_shrink(coef="condition_treated_vs_control", type="apeglm")

# Tier 3 — drop to raw R when rosetta doesn't wrap it yet
dds_r = model.r_obj
names = model.run_r_script("resultsNames(obj)")
```

Two supporting pieces shipped alongside the tiers:

- **`codegen`** — `rb.codegen.enable()` prints the exact R commands `rosetta` is
  executing, and `rb.codegen.last()` returns them as a string you can paste into R.
  This was the answer to "how do I know this black box is doing the right thing?"
- **subprocess / `Rscript` fallback backend** — auto-detected, with Bioconductor
  version pinning, so the library degrades gracefully in environments where `rpy2`
  won't build ([`v0.3.2`](https://github.com/rosetta-bioc/rosetta/releases/tag/v0.3.2)).

### 2.4 Phase 3 — Trust, tooling, and documentation (Weeks 9–12)

| Area | What shipped |
|---|---|
| **Validation suite** | `tests/validation/` — 9 scripts that run **real R** (not mocks) and compare `rosetta` output to direct R on published datasets (airway, pasilla). Acceptance: log2FoldChange and padj within ±1e-6, gene-ranking Spearman ρ > 0.999. Kept separate from the main suite because they're slow and need a full Bioconductor install. |
| **Property-based tests** | `tests/property/` — Hypothesis-driven invariant tests for all six wrappers (e.g. *padj ≥ pvalue always*, *result row count matches input gene count*) |
| **CI** | GitHub Actions across Python 3.9/3.12 with R 4.4 and cached Bioconductor; `zizmor` security scanning; all action SHAs pinned; Dependabot |
| **Docs site** | mkdocs site: quickstart, per-tier API reference, six analysis guides (DESeq2, edgeR, enrichment, microbiome, single-cell, variant annotation), setup + R-package pages, Posit Cloud zero-config guide, and a runnable `tutorial.ipynb` |
| **Ecosystem integration** | `rosetta.sklearn_compat` — `DESeq2Transformer`, `EdgeRTransformer`, `LimmaTransformer` as scikit-learn `TransformerMixin`s, so a Bioconductor method can sit inside an `sklearn.pipeline.Pipeline` |
| **Plotting** | `RosettaDataFrame.volcano()`, `.ma_plot()`, and `plots.pca()` with automatic column detection for DESeq2/edgeR/limma output |
| **Reproducibility** | Docker image with the full Bioconductor stack; `install.R` one-shot R-side setup; Zenodo archival DOI |
| **Publication** | JOSS paper draft (`paper/paper.md` + `paper.bib`) with architecture figure and a worked three-tier example; CI workflow that compiles the paper on every push |
| **Outreach** | Biostars tutorial, Stack Overflow answers, a blog post, and social threads under `docs/distribution/` |

---

## 3. Current state

### 3.1 What works today

Installable from PyPI in one line, with an `install.R` for the R side:

```bash
pip install rosetta-bioc
Rscript install.R
```

| R package | Tier 1 | Tier 2 | Coverage of the analysis |
|---|---|---|---|
| DESeq2 | `quick_deseq2()` | `DESeq2()` | Full: design formulas, contrasts, shrinkage, LFC thresholds, size factors, Cook's distance, independent filtering |
| edgeR | `quick_edger()` | `EdgeR()` | Quasi-likelihood, `glmTreat`, contrast matrices |
| limma | — | `Limma()` | limma-voom, `treat()`, `decideTests()`, `duplicateCorrelation` via kwargs |
| clusterProfiler | — | `ClusterProfiler()` | ORA + GSEA over GO / KEGG / Reactome |
| Seurat | `quick_seurat()` | `Seurat()` | Standard pipeline, `FindMarkers` |
| phyloseq | `quick_phyloseq()` | `Phyloseq()` | Richness estimation, ordination |
| VariantAnnotation | — | `VCF()` | VCF parsing, `locate_variants`, `predict_coding` |
| Normalization | `vst()`, `rlog()`, `tmm_normalize()` | — | — |

Every function returns a `RosettaDataFrame` (a pandas subclass) with `.report()`:

```
DESeq2 Results Summary
──────────────────────────────
Total genes tested:      12,000
Significant (padj<0.05): 843 (7.0%)
  ↑ Upregulated:         428
  ↓ Downregulated:       415
LFC range:               [-4.71, 3.50]
```

### 3.2 Test coverage

![Statement coverage by area](coverage-by-module.svg)

<!-- If the wiki won't render the SVG, upload coverage-by-module.svg to the wiki repo
     and reference it as ![Coverage](coverage-by-module.svg), or paste the PNG. -->

| Metric | At project start | At final commit |
|---|---|---|
| Tests | 33 passing | **234 passing, 10 skipped** (244 collected) |
| Statement coverage | not measured | **76%** (1,255 / 1,654) |
| — of the six core wrappers | — | **92%** |
| Wrappers | 6 | 9 |
| Documentation pages | 0 | 20+ |
| Releases | — | 6 (`v0.1.0` → `v0.3.2`) |

Measured on 2026-08-18 with `pytest --cov=rosetta` inside the project's Docker image
(R 4.x + Bioconductor 3.18).

**The headline number understates the wrappers.** 76% is the whole package, and the
package grew well past its original scope: `variant_annotation.py` and `vcf.py` (195
statements, 24% covered) and `sklearn_pipeline.py` (95 statements, 18%) were added
opportunistically and never had a testing week budgeted for them. The code the project
actually set out to harden is in much better shape — every one of the six core wrappers
clears the 80% target:

<details>
<summary>Per-module coverage (click to expand)</summary>

| Module | Stmts | Miss | Cover |
|---|---:|---:|---:|
| `wrappers/edger.py` | 57 | 3 | 95% |
| `wrappers/limma.py` | 65 | 3 | 95% |
| `wrappers/phyloseq.py` | 58 | 3 | 95% |
| `wrappers/seurat.py` | 99 | 8 | 92% |
| `wrappers/clusterprofiler.py` | 48 | 4 | 92% |
| `wrappers/normalize.py` | 80 | 7 | 91% |
| `wrappers/deseq2.py` | 61 | 7 | 89% |
| `_detect.py` · `codegen.py` · `pipelines.py` · `plots/volcano.py` | 176 | 0 | 100% |
| `plots/ma.py` | 37 | 1 | 97% |
| `sklearn_compat.py` | 107 | 13 | 88% |
| `__init__.py` | 70 | 9 | 87% |
| `_deps.py` | 14 | 2 | 86% |
| `_bridge.py` | 120 | 18 | 85% |
| `plots/pca.py` | 45 | 7 | 84% |
| `quick_result.py` | 118 | 20 | 83% |
| `results.py` | 81 | 16 | 80% |
| `stats/decide.py` · `stats/design.py` · `utils/kwargs.py` | 59 | 18 | 69% |
| `sklearn_pipeline.py` | 95 | 78 | 18% |
| `wrappers/variant_annotation.py` | 131 | 98 | 25% |
| `wrappers/vcf.py` | 64 | 50 | 22% |
| `example.py` · `__main__.py` | 33 | 33 | 0% |
| **TOTAL** | **1,654** | **399** | **76%** |

</details>

Reproduce it yourself:

```bash
docker build -t rosetta-dev .
docker run -it -v "$(pwd)":/app rosetta-dev pytest --cov=rosetta --cov-report=term-missing
```

### 3.3 Release history

| Release | Date | Headline |
|---|---|---|
| [`v0.3.2`](https://github.com/rosetta-bioc/rosetta/releases/tag/v0.3.2) | 2026-08-11 | sklearn compatibility layer, volcano/MA plots, subprocess fallback backend |
| [`v0.3.1`](https://github.com/rosetta-bioc/rosetta/releases/tag/v0.3.1) | 2026-07-03 | JOSS paper draft, Zenodo DOI, CI hardening |
| [`v0.3.0`](https://github.com/rosetta-bioc/rosetta/releases/tag/v0.3.0) | 2026-07-01 | Tier 1 Quick API, plotting module, normalization + VariantAnnotation wrappers, docs site |
| [`v0.2.2`](https://github.com/rosetta-bioc/rosetta/releases/tag/v0.2.2) | 2026-06-26 | Seurat + phyloseq class wrappers |
| [`v0.2.1`](https://github.com/rosetta-bioc/rosetta/releases/tag/v0.2.1) | 2026-06-18 | clusterProfiler ORA + GSEA |
| [`v0.2.0`](https://github.com/rosetta-bioc/rosetta/releases/tag/v0.2.0) | 2026-06-09 | `rosetta/stats/` module, edgeR `glmTreat` |
| [`v0.1.0`](https://github.com/rosetta-bioc/rosetta/releases/tag/v0.1.0) | 2026-06-03 | Modular DESeq2 API, Docker environment |

---

## 4. What's left to do

Nothing here is a blocker for using the library — these are the honest edges.

| Item | Why it matters | Where to start |
|---|---|---|
| **Test the VCF / variant-annotation path (24%)** | 195 statements with almost no coverage — it was added mid-project and never got a testing week. The single largest gap between the package and the 80% target | `rosetta/wrappers/vcf.py`, `variant_annotation.py`; see [`docs/guides/variant-annotation-scope.md`](https://github.com/rosetta-bioc/rosetta/blob/main/docs/guides/variant-annotation-scope.md) |
| **Test `sklearn_pipeline.py` (18%)** | The `TransformerMixin` classes in `sklearn_compat.py` are at 88%, but the pipeline helper beside them is essentially untested | `tests/test_sklearn_pipeline.py` — currently 2 skipped tests |
| **Add `pytest-cov` to the `dev` extra** | Coverage is measured in CI but `pip install -e '.[dev]'` doesn't pull `pytest-cov`, so a fresh clone can't reproduce the number without knowing to install it separately | `pyproject.toml` → `[project.optional-dependencies] dev` |
| **Run the validation suite in CI** | It exists and passes locally but is excluded from the default run because it needs a full Bioconductor install; a nightly job would catch upstream Bioconductor drift | `.github/workflows/tests.yml` + `tests/validation/` |
| **Widen the subprocess backend** | The fallback covers the DESeq2/edgeR/limma path; Seurat and phyloseq still require `rpy2` | `rosetta/_bridge.py` |
| **JOSS submission** | The paper draft and CI compilation are done; the submission itself is pending | `paper/paper.md`, `paper/JOSS_REVISION_SPEC.md` |
| **More Bioconductor packages** | The wrapper pattern generalizes — `tximport`, `fgsea`, `ComplexHeatmap`, `DEXSeq` are natural next targets | `rosetta/wrappers/` — copy any existing wrapper as a template |
| **`.report()` enhancements** | Tracked as the project's designated good-first-issue | [Issue #1](https://github.com/rosetta-bioc/rosetta/issues/1) |

---

## 5. Code merged upstream

All work was done in the open in
[`rosetta-bioc/rosetta`](https://github.com/rosetta-bioc/rosetta), on `gsoc/week-N-*`
branches, one focused PR per wrapper or feature, reviewed by the mentors and merged to
`main`. **Everything described in this report is merged.** No work is sitting in an
unmerged branch.

### Every pull request, week by week

<!-- TODO: fill in the PR column. Find the numbers here:
     https://github.com/rosetta-bioc/rosetta/pulls?q=is%3Apr+author%3Ausacchung+is%3Amerged
     Delete any row that didn't have its own PR; add rows if a week had more than one. -->

| Week | Deliverable | Pull request |
|---|---|---|
| 1 | DESeq2 — `lfcShrink`, contrasts, `resultsNames()`, LFC thresholds | [#__](https://github.com/rosetta-bioc/rosetta/pull/__) |
| 2 | edgeR + limma — TREAT, quasi-likelihood, `decideTests()`, `rosetta/stats/` | [#__](https://github.com/rosetta-bioc/rosetta/pull/__) |
| 3 | clusterProfiler — ORA + GSEA, GO / KEGG / Reactome | [#__](https://github.com/rosetta-bioc/rosetta/pull/__) |
| 4 | Seurat + phyloseq — `FindMarkers`, ordination, richness | [#__](https://github.com/rosetta-bioc/rosetta/pull/__) |
| 5 | Tier 1 — Quick API (`quick_*`), `QuickResult` | [#__](https://github.com/rosetta-bioc/rosetta/pull/__) |
| 6 | Tier 2 — class-based API | [#36](https://github.com/rosetta-bioc/rosetta/pull/36) |
| 7 | Tier 3 — R escape hatch (`r_obj`, `run_r_script()`) | [#__](https://github.com/rosetta-bioc/rosetta/pull/__) |
| 8 | subprocess / `Rscript` fallback backend | [#__](https://github.com/rosetta-bioc/rosetta/pull/__) |
| 9 | Validation suite vs direct R (airway, pasilla) | [#__](https://github.com/rosetta-bioc/rosetta/pull/__) |
| 10 | Property-based + integration tests, CI matrix | [#__](https://github.com/rosetta-bioc/rosetta/pull/__) |
| 11 | Docs site, analysis guides, tutorial notebook | [#__](https://github.com/rosetta-bioc/rosetta/pull/__) |
| 12 | JOSS paper, sklearn compat, plots, final polish | [#__](https://github.com/rosetta-bioc/rosetta/pull/__) |

Two other views of the same work:

- **By release** — the [CHANGELOG](https://github.com/rosetta-bioc/rosetta/blob/main/CHANGELOG.md)
  maps every feature to a dated version.
- **By commit** — <!-- TODO: paste the compare link for the coding period, e.g.
  https://github.com/rosetta-bioc/rosetta/compare/<first-commit>...<final-commit> -->

Released artifacts:

- **PyPI:** [`rosetta-bioc`](https://pypi.org/project/rosetta-bioc/) — published via a
  GitHub Actions release workflow
- **Zenodo:** [10.5281/zenodo.21181564](https://doi.org/10.5281/zenodo.21181564) —
  citable archive
- **Container:** Docker image with the full Bioconductor stack, built in CI

---

## 6. Challenges and what I learned

**Wrapping is a design problem, not a translation problem.**
My first instinct was to expose every R argument as a Python keyword. That produced
function signatures nobody could read. The three-tier design came out of accepting
that different users want genuinely different interfaces to the same computation — and
that the honest way to serve the advanced user is not more keywords, but an escape
hatch (`model.r_obj`) that admits the wrapper doesn't cover everything.

**R's naming conventions don't survive the trip.**
`rpy2` passes keyword arguments by name, and R is full of names Python cannot express:
`ident.1`, `ident.2`, `contrast.matrix`. Worse are the replacement functions —
`Idents(obj) <- ...` is not a call you can make from Python at all without going
through `` `Idents<-` `` explicitly. Each of these cost real debugging time and is now
covered by a regression test.

**"Show your work" beats "trust me."**
The single most useful feature I built was `codegen` — printing the equivalent R script
for whatever `rosetta` just ran. It started as a debugging aid for me and turned out to
be the answer to the question every reviewer asked first. A wrapper library's real
product is *confidence*, and confidence comes from being inspectable, not from being
convenient.

**Mocked tests are fast; only real R tests are true.**
The main suite mocks the R boundary so it runs in seconds in CI. That is the right
tradeoff, but it means a green suite proves the Python side is self-consistent, not
that the statistics are right. Splitting out `tests/validation/` — real R, published
datasets, ±1e-6 tolerances against direct R output — was the change that made me
willing to tell someone to use this for a paper. Property-based testing with Hypothesis
caught a class of bugs unit tests missed, particularly around type coercion of
bool/float/str R vectors.

**Cross-version Python is where the boring bugs live.**
Supporting 3.9 through 3.12 meant `str | None` unions needed
`from __future__ import annotations`, and a test patch target that worked on 3.10 broke
on 3.12 because the import machinery changed. Both were one-line fixes that took
disproportionately long to find, and both are now pinned down by CI running the matrix.

**Working in the open changes how you work.**
Design decisions went into GitHub issues, not into direct messages with my mentors, so
the reasoning is still readable by the next contributor. Weekly written updates to John
and Matias forced me to state what was blocked before it became a lost week. The habit
I'm keeping: open the draft PR on day one of the feature, not on day five.

---

## 7. Try it yourself

```bash
pip install rosetta-bioc
Rscript install.R   # installs DESeq2, edgeR, limma, clusterProfiler
```

```python
import pandas as pd, numpy as np, rosetta as rb

np.random.seed(42)
counts = pd.DataFrame(
    np.random.negative_binomial(5, 0.1, size=(1000, 6)),
    index=[f"gene_{i}" for i in range(1000)],
    columns=["ctrl_1", "ctrl_2", "ctrl_3", "treat_1", "treat_2", "treat_3"],
)
metadata = pd.DataFrame(
    {"condition": ["control"] * 3 + ["treated"] * 3}, index=counts.columns
)

results = rb.quick_deseq2(counts, metadata, design="~ condition")
results.report()
results.volcano()
```

Requirements: Python 3.9+, R 4.0+ with Bioconductor, `rpy2` ≥ 3.5.
Zero-config option: see [`docs/posit-cloud.md`](https://github.com/rosetta-bioc/rosetta/blob/main/docs/posit-cloud.md).

---

## 8. Acknowledgments

Thank you to **John Muirhead-Gould** for reviewing every PR and for pushing on the API
design until it was defensible, and to **Prof. Matias Salibian-Barrera** for the
statistical review that kept the shrinkage and contrast semantics honest. Thank you to
**The R Project for Statistical Computing** for hosting this project and to **Google
Summer of Code** for making the summer possible.

`rosetta` stands entirely on [rpy2](https://rpy2.github.io/) and on the R/Bioconductor
ecosystem. All credit for the statistical methods belongs to the original package
authors — this project only makes them easier to reach from Python.

Additional support: **Nodes Bio, Inc.** (project lead, CI and hosting), **JPMorgan
Chase** (Innovation Economy program), and **AWS**.

---

<p align="center"><sub>
GSoC 2026 · The R Project for Statistical Computing · MIT License<br/>
Report last updated <!-- TODO: date -->
</sub></p>
