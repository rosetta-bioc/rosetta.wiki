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
  <a href="https://doi.org/10.5281/zenodo.21181564"><img src="https://img.shields.io/badge/DOI-10.5281%2Fzenodo.21181564-1682D4" alt="DOI: 10.5281/zenodo.21181564"/></a>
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
| **Documentation** | https://rosetta-bioc.github.io/rosetta/ |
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

<!--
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
    Tier 2 class-based API + JOSS paper   :p2b, after p2a, 7d
    Tier 3 R escape hatch                 :p2c, after p2b, 7d
    subprocess/Rscript fallback           :p2d, after p2c, 7d
    Midterm evaluation                    :milestone, m1, 2026-07-14, 0d

    section Phase 3 · Trust + docs
    Validation vs direct R                :p3a, 2026-07-21, 7d
    Property-based + integration tests    :p3b, after p3a, 7d
    Docs site, tutorial, guides           :p3c, after p3b, 7d
    sklearn compat, plots, final polish   :p3d, after p3c, 7d
    Final evaluation                      :milestone, m2, 2026-08-25, 0d
```
-->
 <!--[GitHub wiki renders the Mermaid block above natively. If you prefer a static
     image (or the wiki theme mangles it), delete the block and use this instead:
     ![12-week timeline](timeline.svg)   — upload timeline.svg to the wiki repo first.]-->
![12-week timeline](https://raw.githubusercontent.com/rosetta-bioc/rosetta/89bd06d099289d815922daf71ee540ce8f21399f/assets/timeline.svg)


### 2.2 Phase 1 — Deepening the wrappers (Weeks 1–4)

The prototype could run DESeq2. It could not run the DESeq2 analysis that appears in
a paper. Phase 1 closed that gap.

| R package | What was added | Landed in |
|---|---|---|
| **DESeq2** | Modular `run_deseq2()` / `get_results()` / `lfc_shrink()` split; `lfcShrink` with apeglm / ashr / normal; `contrast=[...]`; `lfcThreshold` as proper hypothesis testing rather than post-hoc filtering (`preview_design()` and `resultsNames()` shipped in v0.1.0 and were dropped in the Tier 2 restructure — `resultsNames()` is now reached through the Tier 3 escape hatch) | [`v0.1.0`](https://github.com/rosetta-bioc/rosetta/releases/tag/v0.1.0) |
| **edgeR** | Quasi-likelihood pipeline, `glmTreat()` TREAT threshold testing, `contrast=` passthrough to `glmQLFTest` / `glmTreat` | [`v0.2.0`](https://github.com/rosetta-bioc/rosetta/releases/tag/v0.2.0) |
| **limma** | limma-voom with contrast-matrix construction (`apply_contrasts()` → `makeContrasts`) and `eBayes`; new `rosetta/stats/` module (`treat.py`, `design.py`, `decide.py`) — `design.py` is wired into the limma wrapper, `treat.py` and `decide.py` ship as standalone helpers not yet surfaced on the class | [`v0.2.0`](https://github.com/rosetta-bioc/rosetta/releases/tag/v0.2.0) |
| **clusterProfiler** | ORA **and** GSEA class wrappers; `enrichGO`, `enrichKEGG`, `gseGO`, sharing one `_run_enrich()` facade | [`v0.2.1`](https://github.com/rosetta-bioc/rosetta/releases/tag/v0.2.1) |
| **Seurat** | Class-based wrapper with `run_standard_pipeline()`, `run_sctransform()`, and the individual steps (`NormalizeData`, `FindVariableFeatures`, `ScaleData`, `RunPCA`, `FindNeighbors`, `FindClusters`, `RunUMAP`) each exposed with a kwarg allowlist; `find_markers()` with correct `ident.1`/`ident.2` R naming and the `Idents<-` setter through rpy2 | [`v0.2.2`](https://github.com/rosetta-bioc/rosetta/releases/tag/v0.2.2) |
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


<!--
Mermaid source for the diagram above. To use it instead of the SVG,
wrap this block in a fenced code block tagged "mermaid".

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
-->


<!-- Static alternative if you'd rather not use Mermaid:
     ![rosetta architecture](architecture.svg)   — upload architecture.svg to the wiki repo first. -->
![rosetta architecture](https://raw.githubusercontent.com/rosetta-bioc/rosetta/89bd06d099289d815922daf71ee540ce8f21399f/assets/architecture.svg)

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

- **`codegen`** — `rb.codegen.enable()` traces the sequence of R calls `rosetta` is
  making and `rb.codegen.last()` returns the trace as a string. Argument values are
  currently elided as `...` for most calls, so the trace shows *which* R functions run
  in *what order* rather than being paste-and-run reproducible — closing that gap is a
  follow-up. It was still the single most useful thing I built for answering "how do I
  know this black box is doing the right thing?"
- **subprocess / `Rscript` fallback backend (partial)** — backend auto-detection
  (`_detect.py`) and Bioconductor version pinning are implemented and working, and the
  wrappers branch on `ACTIVE_BACKEND`. The R-call marshalling inside
  `_call_r_subprocess()` is still a placeholder, so no wrapper runs end-to-end without
  `rpy2` yet — see §4
  ([`v0.3.2`](https://github.com/rosetta-bioc/rosetta/releases/tag/v0.3.2)).

### 2.4 Phase 3 — Trust, tooling, and documentation (Weeks 9–12)

| Area | What shipped |
|---|---|
| **Validation suite** | `tests/validation/` — 9 scripts that run **real R** (not mocks) and compare `rosetta` output to direct R on published datasets (airway, pasilla). Acceptance: log2FoldChange and padj within ±1e-6, gene-ranking Spearman ρ > 0.999. Deliberately named `validate_*.py` so the fast mocked suite doesn't pick them up — they take minutes, not seconds, and need the Bioconductor data packages installed. |
| **Property-based tests** | `tests/property/` — Hypothesis-driven invariant tests for all six wrappers (e.g. *padj ≥ pvalue always*, *result row count matches input gene count*) |
| **CI** | GitHub Actions across Python 3.9/3.12 with R 4.4 and cached Bioconductor; `zizmor` security scanning; all action SHAs pinned; Dependabot |
| **Docs site** | mkdocs site, 14 pages: quickstart, per-tier API reference, five analysis guides (DESeq2, edgeR, enrichment, single-cell, microbiome), setup + R-package pages, plus a runnable `tutorial.ipynb` and a Posit Cloud zero-config note |
| **Ecosystem integration** | `rosetta.sklearn_compat` — `DESeq2Transformer`, `EdgeRTransformer`, `LimmaTransformer` implementing the scikit-learn transformer protocol (`fit` / `transform` / `get_params` / `get_feature_names_out`, duck-typed so scikit-learn stays an optional dependency), letting a Bioconductor method sit inside an `sklearn.pipeline.Pipeline` |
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
| DESeq2 | `quick_deseq2()` | `DESeq2()` | Design formulas, contrasts, `lfcShrink` (apeglm / ashr / normal), LFC thresholds; DESeq2's own size-factor, Cook's-distance and independent-filtering behaviour runs untouched and its options pass through as kwargs |
| edgeR | `quick_edger()` | `EdgeR()` | Quasi-likelihood, `glmTreat`, contrast matrices |
| limma | *(no `quick_limma()` — see §4)* | `Limma()` | limma-voom, contrast matrices via `apply_contrasts()`, `eBayes`, `topTable` |
| clusterProfiler | `enrich_go()`, `enrich_kegg()` | `ClusterProfiler()` | ORA over GO and KEGG, GSEA over GO |
| Seurat | `quick_seurat()` | `Seurat()` | Standard pipeline, SCTransform, per-step control, `FindMarkers` |
| phyloseq | `quick_phyloseq()` | `Phyloseq()` | Richness estimation, ordination |
| VariantAnnotation | `quick_locate_variants()`, `quick_predict_coding()` | `VCF()` | VCF parsing, `locate_variants`, `predict_coding` |
| Normalization | `vst()`, `rlog()`, `tmm_normalize()` | — | Stateless transforms — no Tier 2 class needed |

The differential-expression and enrichment calls return a `RosettaDataFrame` (a pandas subclass) with `.report()`; the Seurat and phyloseq Quick-API calls return a `QuickResult` honouring the same `.report()` contract:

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

![Statement coverage by area](https://raw.githubusercontent.com/rosetta-bioc/rosetta/89bd06d099289d815922daf71ee540ce8f21399f/assets/coverage-by-module.svg)

<!-- If the wiki won't render the SVG, upload coverage-by-module.svg to the wiki repo
     and reference it as ![Coverage](coverage-by-module.svg), or paste the PNG. -->

| Metric | At project start | At final commit |
|---|---|---|
| Tests | 33 passing | **234 passing, 10 skipped** (244 collected) |
| Statement coverage | not measured | **76%** (1,255 / 1,654) |
| — of the six core wrappers | — | **92%** |
| Wrappers | 6 | 9 |
| Documentation pages | 0 | 14 |
| Releases | — | 6 (`v0.1.0` → `v0.3.2`) |

Measured on 2026-08-18 with `pytest --cov=rosetta` inside the project's Docker image
(R 4.x + Bioconductor 3.18).

**The headline number understates the wrappers.** 76% is the whole package, and the
package grew well past its original scope: `variant_annotation.py` and `vcf.py` (195
statements, 24% covered) were added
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
| **Make the VCF / variant-annotation tests actually exercise the code (24%)** | `tests/test_variant_annotation.py` has 15 tests, but the 9 that run unconditionally only cover argument validation and error paths; the 6 that touch real VCF parsing are `skipif`-guarded on VariantAnnotation being installed in R, and neither `install.R` nor the Dockerfile installs it. Getting real coverage here means fixing the R setup first, not writing more tests. At 195 statements this is the single largest gap between the package and the 80% target | `install.R`, then `tests/test_variant_annotation.py` |
| **Measure coverage in CI** | `pytest-cov` is in the `dev` extra, but `.github/workflows/tests.yml` runs `pytest --junitxml=results.xml` with no `--cov` flag, so the 76% figure is only ever produced on a developer's machine and nothing catches a regression in it | `.github/workflows/tests.yml` |
| **Add multi-sample integration to the Seurat wrapper** | The standard pipeline, SCTransform and `FindMarkers` all shipped, but integration (`FindIntegrationAnchors` / `IntegrateData`, or Seurat v5 `IntegrateLayers`) was in the proposal and didn't. `Seurat()` currently takes a single counts matrix, so this needs a constructor that accepts several — a structural change, not just another method. Single-cell is where a large share of this library's likely users spend their day (see §6), and batch correction is the first thing they hit with more than one run. This gap is specific to Seurat — the bulk wrappers handle batch through the design formula (`~ batch + condition`), which already works | `rosetta/wrappers/seurat.py` — `run_sctransform()` shows the kwarg-allowlist pattern to follow |
| **Finish Tier 1 for limma, and unify the naming** | limma is the one wrapper with no one-call entry point — a user who wants voom + `eBayes` + `topTable` has to go through `Limma()` even for the default case. clusterProfiler's shortcuts exist but are called `enrich_go()` / `enrich_kegg()` rather than `quick_*`, so the tier a function belongs to isn't readable from its name. Adding `quick_limma()` and `quick_enrich()` aliases would make the three-tier promise hold across all eight wrappers | `rosetta/__init__.py` — copy the `quick_edger()` pattern |
| **Wire the validation suite into CI** | The nine `validate_*.py` scripts pass when run by hand, but nothing runs them automatically: pytest's default collection pattern is `test_*.py`, and the `airway` / `pasilla` data packages aren't declared in `install.R` or the Dockerfile, so they'd skip at import even if collected. CI already installs R 4.4 + Bioconductor, so this is a naming-and-dependency fix rather than an infrastructure one — best as a nightly job, since a full airway DESeq2 run is too slow for every PR | `install.R`, `pyproject.toml` (`[tool.pytest.ini_options] python_files`), `.github/workflows/` |
| **Finish the subprocess backend** | Backend detection (`_detect.py`) and Bioconductor version pinning work, but `_call_r_subprocess()` still writes a fixed `{status: success}` payload and returns an empty DataFrame instead of marshalling the real call — and `ensure_installed()` raises in the wrapper constructors before that path is ever reached, since `is_installed()` returns `False` off the rpy2 backend. No wrapper runs without `rpy2` today | `rosetta/_bridge.py` (`_call_r_subprocess`), `rosetta/_deps.py` |
| **Repair or remove `rosetta/pipelines.py`** | Its convenience wrappers import names that the Tier 2 restructure removed — `get_results` / `lfc_shrink` from `wrappers.deseq2`, `edger` from `wrappers.edger`, `limma_voom` from `wrappers.limma`, `enrich_go` / `enrich_kegg` / `enrich_pathway` from `wrappers.clusterprofiler` — none of which exist as module-level functions any more, so every call path raises `ImportError`. The unit tests patch those imports, which is why the module still reports 100% coverage. It predates the Tier 2 restructure and nothing in the public API depends on it, so removing it from `__init__.py` is as valid a fix as repairing it | `rosetta/pipelines.py`, `tests/test_pipelines.py` |
| **Make `codegen` output paste-runnable** | The trace currently elides argument values (`results(dds, ...)`, `glmTreat(fit, ...)`), so it shows the call sequence but not the parameters actually sent to R — which is most of the value for a user checking the wrapper's work | `rosetta/codegen.py` and the `codegen.record(...)` call sites in each wrapper |
| **Wrap `gseKEGG` and Reactome** | GSEA currently covers GO only (`gse_go`); `gseKEGG` is unwrapped, and although `install.R` installs ReactomePA nothing in the package calls it | `rosetta/wrappers/clusterprofiler.py` — `_run_enrich()` is the facade to extend |
| **More Bioconductor packages** | The wrapper pattern generalizes — `tximport`, `fgsea`, `ComplexHeatmap`, `DEXSeq` are natural next targets | `rosetta/wrappers/` — copy any existing wrapper as a template |

---

## 5. Code merged upstream

All work was done in the open in
[`rosetta-bioc/rosetta`](https://github.com/rosetta-bioc/rosetta), on `gsoc/week-N-*`
branches, one focused PR per wrapper or feature, reviewed by the mentors and merged to
`main`. **Everything described in this report is merged.** No work is sitting in an
unmerged branch.

### Every pull request, week by week

| Week | Deliverable | Pull request |
|---|---|---|
| 1 | DESeq2 — `lfcShrink`, contrasts, `resultsNames()`, LFC thresholds | [#5](https://github.com/rosetta-bioc/rosetta/pull/5) |
| 2 | edgeR + limma — TREAT, quasi-likelihood, `decideTests()`, `rosetta/stats/` | [#12](https://github.com/rosetta-bioc/rosetta/pull/12) |
| 3 | clusterProfiler — ORA + GSEA, GO / KEGG | [#14](https://github.com/rosetta-bioc/rosetta/pull/14) |
| 4 | Seurat + phyloseq — `FindMarkers`, ordination, richness | [#20](https://github.com/rosetta-bioc/rosetta/pull/20) |
| 5 | Tier 1 — Quick API (`quick_*`), `QuickResult` | [#21](https://github.com/rosetta-bioc/rosetta/pull/21) |
| 6 | Tier 2 — class-based API, JOSS paper | [#36](https://github.com/rosetta-bioc/rosetta/pull/36) |
| 7 | Tier 3 — R escape hatch (`r_obj`, `run_r_script()`) | [#37](https://github.com/rosetta-bioc/rosetta/pull/37) |
| 8 | subprocess / `Rscript` fallback backend | [#40](https://github.com/rosetta-bioc/rosetta/pull/40) |
| 9 | Validation suite vs direct R (airway, pasilla) | [#41](https://github.com/rosetta-bioc/rosetta/pull/41) |
| 10 | Property-based + integration tests, CI matrix | [#41](https://github.com/rosetta-bioc/rosetta/pull/41) |
| 11 | Docs site, analysis guides, tutorial notebook | [#45](https://github.com/rosetta-bioc/rosetta/pull/45) |
| 12 | Sklearn compat, plots, final polish | [#46](https://github.com/rosetta-bioc/rosetta/pull/46) |

Another view of the same work: the
[CHANGELOG](https://github.com/rosetta-bioc/rosetta/blob/main/CHANGELOG.md) maps every
feature to a dated version.

Released artifacts:

- **PyPI:** [`rosetta-bioc`](https://pypi.org/project/rosetta-bioc/) — published via a
  GitHub Actions release workflow
- **Zenodo:** [10.5281/zenodo.21181564](https://doi.org/10.5281/zenodo.21181564) —
  citable archive
- **Container:** Docker image with the full Bioconductor stack, built in CI

---

## 6. Challenges and what I learned

**Design for the shape the code will need later, not the shape it needs today.**
In Phase 1 I built each wrapper as a set of standalone functions — whatever DESeq2
needed, written for DESeq2. It worked, and it was the wrong foundation. By Phase 2,
when my mentor John's three-tier design landed, I had to restructure most of it: the
same logic had to serve a one-line call, a stateful class, and a raw-R escape hatch at
once. The warning sign had already appeared in Phase 1 and I missed it — `treat()`,
design-matrix construction, and `decideTests()` turned out to be shared between edgeR
and limma, and I only pulled them into a common `rosetta/stats/` module after writing
them twice. The lesson isn't "design more up front"; it's that when I catch myself
writing something a second time, that is the moment to stop and ask what the general
shape is, rather than finishing the copy and moving on.

**Talk to the people who will use it, not just the people who review it.**
I built what the proposal specified, and the proposal was written around differential
expression. But at a conference this summer a professor in the field told me plainly
that Seurat is what most of the labs he knows actually spend their days
in. My Seurat wrapper covers the standard pipeline, SCTransform, and `FindMarkers`,
but multi-sample integration — the workflow those labs hit as soon as they have more
than one run — was in the proposal and never got built, because I was allocating time
by my plan rather than by what users reach for first. Going to workshops and asking
bioinformaticians what they open on a Monday morning was the cheapest, highest-signal
thing I did all summer, and I should have done it in week one instead of week nine.

**Collaborating on a real repository is a skill of its own.**
Before this summer I had never worked inside someone else's engineering process. I
learned to keep design discussion in GitHub issues so the reasoning stays readable to
whoever comes next, to open a draft PR of a feature,
and to send a written weekly update that forces me to name a blocker before it costs
me a week. I also learned what production CI actually involves: a test matrix across
Python versions with cached Bioconductor packages, every GitHub Action pinned to a
commit SHA, `zizmor` scanning the workflows, Dependabot keeping them current. None of
that is glamorous, and all of it is what makes a project safe for strangers to
contribute to.

**A test that only proves the code ran is not a test.**
The main suite mocks the R boundary so it finishes in seconds, which is the right
tradeoff for CI — but a green run only proves the Python side is self-consistent, not
that the statistics are correct. That is why I built `tests/validation/`: real R, the
published airway and pasilla datasets, and assertions that rosetta's log2FoldChange
and padj match direct R within ±1e-6. Property-based testing with Hypothesis then
caught a class of bug that example-based tests never would have — bool, float, and str
vectors coercing wrongly on the way back from R. The bugs that taught me the most came
from R names that Python simply cannot express: `ident.1`, `ident.2`,
`contrast.matrix`. Worse are R's replacement functions — `Idents(obj) <- value` is not
a call you can make from Python at all without reaching for `` `Idents<-` ``
explicitly. Every one of those cost me real debugging time, and every one is now
pinned down by a regression test. That is the distinction I care about now: a test
written after watching something break is worth more than a test written to make a
number go up.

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
Report last updated 18 August 2026
</sub></p>
