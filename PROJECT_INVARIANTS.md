# Project Invariants — UNIFAP Campus Marco Zero Free-Roaming Dogs (`marco_zero_dogs`)

This file is the canonical contract for all manuscript drafts (`.docx`), Quarto reports (`.qmd`), R scripts (`R/*.R`), figures, and repository documentation (`README.md`). Every revision round must satisfy all invariants below and pass `python3 check_sync.py`.

---

## 1. Controlled Ecological Vocabulary (Mandatory Everywhere)

| Required Term | Banned / Replaced Term(s) | Scope / Notes |
| :--- | :--- | :--- |
| `survey strip` | `corridor` (sampling geometry), `walkway corridor` | `corridor` is allowed **only** for physical campus architecture (e.g., ground-floor academic corridors or covered passageways). |
| `52 surveyed quadrats` | `strip-restricted` | Used across text, tables, and S1 captions. |
| `space use` / `range within the surveyed area` | `home range`, `within-campus range` | **Avoid `home range` in any context** across manuscript prose, tables, figures, S1/S2 captions, and code comments (verbatim published reference titles excluded). |
| `compresses space use` | `compresses home ranges` | Ecological framing in Intro/Discussion. |
| `unique quadrats used` | `unique quadrats visited` | Polygon-free individual metric (80 × 80 m quadrats). |
| `dog sighting rates` | `dog encounter rates` (when referring to effort-standardized counts) | Units: `unique dogs / km / survey day`. |
| `catalog turnover` | `population turnover` (when referring to photo-ID resighting drop) | 47.4% of cataloged dogs not resighted during 2024–2026. |
| `social aggregation` | claiming unmeasured `social cohesion` / `thermoregulation` as proven | Frame shade, social aggregation, and human tolerance as testable hypotheses. |
| `community feeding stations` / `community caretakers` | ambiguous `feeders` | Distinguish physical bowls/stations from human caretakers. |
| `photographic individual identification (photo-ID)` | unstandardized abbreviations | Define once at first mention. |
| `consecutive relocation distance` | `step length` (unqualified) | Median 45.3 m (IQR 6.2–165.8 m). |
| `full surveyed-area` | `full-domain` | Sensitivity grids (`n = 56–57`) and full-area space-use checks. |
| `un-offset` | `unconstrained exposure` | Building count sensitivity models with log strip-area as free covariate. |
| `non-juvenile` | `non-puppy` | Cataloged focal dog cohort (`n = 78` inside 26.18 ha). |
| `fine-scale daytime space-use model` / `conditional logistic space-use model` | `resource selection function`, `RSF` | Interpret RSS strictly as a statistical index of relative observed daytime space use, not behavioral preference. |
| `individual-weighted relative use` | `proportional occupancy`, `unit-residency` | Fractional quadrat response (`residency_dog`). |
| `Medoids In Window` | `Centroids In Window` | In medoid clustering tables (distinguishing 78 medoids from 72 arithmetic centroids). |

---

## 2. Manuscript Writing & Framing Guardrails (*PeerJ* Urban Ecology)

1. **Title:** Exact canonical title (locked across manuscript, `R/00_helpers.R` `MANUSCRIPT_TITLE`, S1/S2 QMDs, `README.md`, `manuscript_metrics.json`, and `check_sync.py`; never alter unless explicitly changed by the author): *Free-Roaming Dogs Aggregate Near Anthropogenic Resources While Observed Daytime Space-Use Extent Remains Unexplained in a Human-Subsidized Landscape* (148 characters; ≤ 250 characters).
2. **Abstract:** Strictly **< 500 words and < 3,000 characters with spaces** (*PeerJ* hard limit). Zero diagnostic *p*-values (e.g., matching balance `p = 0.052`), zero minor exclusion counts, and zero sensitivity-model caveats. Lead with the four ecological findings and tropical campus management takeaways.
3. **Introduction:** Bridge global urban ecology (predictable anthropogenic food subsidies + Global South tropical heat/built shade) → Amazonian/Brazilian gap → crisp ecological predictions (save operational boundaries for Methods) → local/regional/global significance bridge. Maintain strong ecological/One Health reference balance (≥ 50% of references).
4. **Materials & Methods:**
   - State the five operational definitions **once** in *Scope and Operational Definitions* (do not repeat parenthetical reminders across Results and Discussion).
   - State clearly that the **103 mapped building polygons are campus-wide** (85 intersecting the 26.18 ha surveyed area across Zones 1 and 2).
   - State once that the RDH test evaluates **individual daytime observed polygons** (not defended territories or group sizes) and includes a `Gamma(log)` GLM robustness check for 95% MCP area.
   - Keep *Sensitivity and Robustness Checks* in concise sentences with explicit supplemental callouts (`Figs. S1–S8`).
5. **Results:**
   - **Lead every paragraph with the biological finding**—never open a Results paragraph with model families, sample subsets, offsets, or diagnostic *p*-values.
   - Report primary ecological patterns and headline estimates, pointing to Tables 2–4 without repeating table CIs/*p*-values verbatim in prose.
   - Place secondary sensitivity statistics in a brief 2–3 sentence **`Robustness:`** closing note at the end of each Results subsection with exact `Fig. S#` / `Table S#` callouts.
   - Report base primary `≥10` log-MCP Shapiro–Wilk (`p = 0.031`; joint RDH `p = 0.106`) with `Gamma(log)` confirmation (`p ≥ 0.103`), and cat-adjusted reliability IRR **`0.503–0.550`** (never `0.500–0.550`).
   - No orphaned headings (*Cross-Scale Ecological Synthesis* must open with narrative prose introducing Table 5); no duplicated sample cells in Table 2; `w:tblHeader` and `w:cantSplit` on all tables.
6. **Discussion:**
   - Open with a jargon-free 4-sentence ecological synthesis of the four core findings (not a statistical recap).
   - Keep Section 2 split into three focused paragraphs: (a) permanent vs. community scale divergence; (b) hub proximity vs. KDE density; (c) coupled food–building shelter and ephemeral/weekly stations.
   - Keep Section 3 structured across **Local → Regional (Amazonia/Brazil) → Global** implications.
   - **Consolidate ALL methodological limitations once** in Section 4 (*Methodological Considerations and Future Directions*). Every caveat appears at most twice in the manuscript (brief scope in Methods + once in Discussion §4).
7. **Conclusions:** Ecology-first synthesis ending on tropical urban relevance with one forward-looking sentence; zero caveat recaps or sensitivity statistics.
8. **Claim Calibration:** Never claim energetic/nutritional sufficiency, isolated causal food effects at matched buildings, biological equivalence between sexes from null interactions, or that non-significance proves absence of biological effects.

---

## 3. Pipeline Versioning, Two-`.qmd` Split, & Repository Sync

1. **Sequential Versioning Only (Never `_final`):**
   - Pipeline archive: `peerj_unifap_reproducible_pipeline_vXX.zip`
   - Curated Supplemental Information S1 Quarto: `peerj_supplemental_analysis_vXX.qmd`
   - Manuscript draft: `PeerJ_Manuscript_UNIFAP_Free_Roaming_Dogs_vXX_<Descriptor>.docx`
2. **Fixed S2 GitHub Filename + Embedded Version:**
   - Keep filename `peerj_supplemental_analysis_git.qmd` **unchanged** so GitHub Actions (`.github/workflows/publish.yml`) and `_quarto.yml` never break.
   - Update `subtitle: "Supplemental Information S2 — Pipeline Version vXX"` and the Overview version tag inside `peerj_supplemental_analysis_git.qmd` on every version bump.
   - Keep `README.md` and `R/run_all.R` synchronized to the same `vXX`.
3. **Two-Deliverable Supplemental Split:**
   - **Supplemental Information S1 (`peerj_supplemental_analysis_vXX.qmd --to pdf`):** Curated *PeerJ* submission PDF containing only polished supplemental tables and **Figs. S1–S8** (zero raw console dumps, zero duplicated main-text figures, zero `mapview`/`sessionInfo()`, direct links to GitHub repo & live S2 HTML).
   - **Supplemental Information S2 (`peerj_supplemental_analysis_git.qmd --to html`):** Full interactive HTML report for GitHub Pages (`https://darrennorris.github.io/marco_zero_dogs/`) including interactive `mapview` QA maps, sanitized console logs, `sessionInfo()`, and standalone 300-DPI main-text figure scripts.
4. **Repository, DOI, and README Rules:**
   - Repository: `https://github.com/darrennorris/marco_zero_dogs`
   - Live HTML S2: `https://darrennorris.github.io/marco_zero_dogs/`
   - Zenodo DOI badge directly below `README.md` title:
     `[![DOI](https://zenodo.org/badge/github/1509323556.svg)](https://doi.org/10.5281/zenodo.25610948)`
   - Do **not** include a `"Not distributed publicly"` raw-data disclaimer in `README.md`.

---

## 4. Verified Supplemental Information S1/S2 Technical Invariants

- **Zero revision/rebuttal artifacts:** No `Major Comment`, `Minor Comment`, `Manuscript v66+`, `v8`, `proportional occupancy`, or `Restructured manuscript` text in rendered tables, captions, or console logs.
- **English table labels:** `clean_s1_labels()` translates all Portuguese categories/columns (`Desativada`, `Mensalmente`, `Semanalmente`, `Diariamente`, `Desconhecido`, `Ambos`, `Adolescente/Adulto/Idoso`, `recurso_clean`, `zona`, `predio`, `peso_z`, `B.Fisíca` → `Physics Building`, etc.) and renames `Centroids In Window` → `Medoids In Window`.
- **Verified statistical consistency:**
  - Single-bowl daily stations: 13 overall (12 at `30.0`, 1 at `12.867`).
  - Table S6 (5 m raster distance) vs. Table S23 (exact vector `sf::st_distance()`) distance methods stated in captions.
  - Table S28 `% Full MCP` defined; Figure S3(C) specifies lowest-AIC 2D multivariable surface.
  - `Gamma(log)` GLM MCP robustness table rendered cleanly after `sweep_tbl`.
  - Table S54 (`fig2_tweedie_diags`) includes the female-only bivariate DHARMa transparency footnote.
- **Figure & rendering polish:**
  - Figure 4 / S19: single centered bottom x-axis label (no colliding panel x-axis labels).
  - Figure 5 / S18: non-clipped legend and unified y-axis label (`Weekly community stations`).
  - No truncated `effort_bias_*` model names in Table S1; no stray `RStudioGD / 2` output; `"see static diagnostic map below"` (never `"above"`).


## Pipeline v26 Additions (Stage 6 & Primary Model-to-Figure Lock)
- **Stage 6 (`R/06_individual_buildings.R`):** Added non-parametric individual food-building selection (`P1a`: Wilcoxon signed-rank + Manly selection ratios + 10,000-rep bootstrap 95% CIs across campus-wide `18/67` and within-range `95% MCP + 50 m` benchmarks, plus Male vs. Female Mann-Whitney U comparisons), parsimonious 2-predictor `P1b` MCP check (`log(95% MCP) ~ prop_food_bldg + log(n_obs)`), primary-building fidelity / cross-building overlap (`Option 2`), and permanent-outlet vs. community-station generalist breakdown (`Option 3`).
- **Two-Panel Figure 2 (`Figure_2.png`):** Panel A plots full-period (`n = 37`) individual food-building sighting proportions by sex against campus-wide matched availability (`26.9%`, `18/67` buildings) with 10,000-rep bootstrap 95% CIs; Panel B retains the effort-adjusted `log 95% MCP` vs. body mass by sex plot (`n = 24`) justifying exclusion of `sex` from downstream spatial models, using a single unified bottom `Sex` legend.
- **Objective 2 Unification:** Survey-strip (`n = 52`) and matched-building (`n = 67`) primary models are unified around Tweedie log-link rate models matching Figures 3 and 4; negative binomial (NB) quadrat models remain documented in Supplemental Information S1.

### Zero-Drift Metrics Export & Full QA Gate
Running `R/run_all.R` (or rendering `peerj_supplemental_analysis_v30.qmd`) automatically writes `out_rds/manuscript_metrics.json`. After rendering S1 HTML and PDF, run:
```bash
python3 check_sync.py --version v30 --docx PeerJ_Manuscript_UNIFAP_Free_Roaming_Dogs_v102_InternationalTerms.docx --html peerj_supplemental_analysis_v30.html --pdf peerj_supplemental_analysis_v30.pdf --metrics out_rds/manuscript_metrics.json
```
