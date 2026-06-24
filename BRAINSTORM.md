# Brainstorm & Full Analysis — Three Rivers Metagenomics

## Central Question

**Is bacterial community composition driven more by *where* the sample was taken (site / river) or by *when* it was taken (season)?**

---

## Key Findings

### 1. Season is the dominant driver of beta diversity
Braddock across 4 seasons: mean BC distance = **0.811**. Fall within-season: mean BC = **0.492**. Braddock within Fall only: mean BC = **0.347**. Season causes 2.3x more variation than within-site noise.

### 2. Winter communities are significantly less rich
Winter mean richness = **52.1** vs. Fall/Spring/Summer = **76–79**. A 33% drop during the coldest months.

### 3. Sites within the same season are moderately similar
Fall cross-site mean BC distance = **0.492**. Lower than across-season distances, confirming season > location.

### 4. Controls show unexpected diversity
Fall controls: richness 104–136 (higher than most river samples). Spring control: 47. Winter control: 63. Suggests contamination, not a clean baseline.

---

## Alpha Diversity Summary

| Season | Mean Richness | Mean Simpson | Interpretation |
|--------|-------------|-------------|----------------|
| Spring | 78.5 | 0.0536 | High richness, moderate evenness |
| Summer | 76.5 | 0.0417 | High richness, most even |
| Fall | 79.1 | 0.0633 | Highest richness, least even |
| Winter | 52.1 | 0.0515 | Lowest richness, moderate evenness |

## Richness by Site (Fall only)

| Site | N | Mean Richness | Values |
|------|---|--------------|--------|
| Allegheny | 3 | 71.7 | 75, 75, 65 |
| Monongahela | 3 | 80.0 | 83, 85, 72 |
| Braddock | 3 | 87.7 | 79, 87, 97 |
| Neville | 3 | 75.0 | 80, 74, 71 |
| Sharpsburg | 4 | 80.5 | 54, 104, 78, 86 |

---

## Control Sample Analysis

| Control | Richness | Simpson |
|---------|----------|---------|
| Fall_Control_1 | 136 | 0.0496 |
| Fall_Control_2 | 114 | 0.0753 |
| Fall_Control_3 | 104 | 0.1037 |
| Spring_Control_1 | 47 | 0.0622 |
| Winter_Control_2 | 63 | 0.0333 |

**Finding:** Controls have unexpectedly high diversity. Fall controls exceed most river samples. Possible explanations: contamination, reagent DNA ("kitome"), sequencing artifacts, or controls not being true blanks. Between-sample comparisons remain valid if contamination is uniform.

---

## Bray-Curtis vs. Jaccard

- Scanned all 1,176 sample pairs for Jaccard < 0.3 and BC > 0.5: **zero pairs met threshold**
- Closest Jaccard pair: Fall Monongahela replicates (0.381)
- No two samples share more than 62% of species — these are highly diverse communities
- BC and Jaccard tell the same story → patterns are robust

### Top 5 Closest Pairs (Jaccard)
1. Fall_Monongahela_2 ↔ Fall_Monongahela_3: 0.381
2. Fall_Monongahela_1 ↔ Fall_Monongahela_3: 0.437
3. Winter_Neville_2 ↔ Winter_Neville_3: 0.450
4. Spring_Braddock_1 ↔ Spring_Monongahela_2: 0.464
5. Spring_Monongahela_1 ↔ Spring_Neville_1: 0.469

---

## Four Plots

1. **Bray-Curtis clustered heatmap** — shows seasonal clustering, especially Fall
2. **Jaccard clustered heatmap** — similar pattern, confirming robustness
3. **UMAP ordination** — Fall (red) forms tight cluster; Winter (blue) scattered; no site-specific clusters visible
4. **Simpson's Index by season** — Fall widest spread, Summer most even, Winter moderate

---

## Limitations

- Spring and Summer are undersampled (6–8 samples each); conclusions strongest for Fall/Winter
- No Spring Allegheny data — cannot study confluence effect in all seasons
- Controls show unexpected diversity — no clean zero-baseline
- No environmental metadata (temperature, pH, DO) — cannot link to specific drivers

## Open Questions

- Are Winter species a subset of Summer species, or a different cold-adapted community?
- How much variation comes from the rivers vs. the watershed?
- Would Spring Allegheny look like Spring Monongahela or Fall Allegheny? (Unknown — no Spring Allegheny data)

---

## Code Reference

```
Loading:         modules/p01_load_data.py
Diversity math:  modules/p02_diversity_metrics.py
Alpha diversity: modules/p03_alpha_diversity.py
Beta diversity:  modules/p04_beta_diversity.py
Visualization:   modules/p05_visualization.py
Tests:           tests/test_p01_*.py through test_p05_*.py
Runner:          setup/run.py
Display:         setup/display.html (plots), setup/analysis.html (full analysis)
```
