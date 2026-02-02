# Phageprint Simulation Study Results

## Analysis 1: Multi-Index Correlation

**Question**: Are the ecological indices independent or correlated?

### Correlation Matrix (500 simulated communities)

| Index | LBI | crAss_idx | Micro_idx | Ino_idx | Lytic_idx | TerL_ratio | Shannon |
|-------|-----|-----------|-----------|---------|-----------|------------|---------|
| LBI | 1.00 | 0.10 | 0.03 | 0.23 | 0.48 | 0.08 | 0.18 |
| crAss_idx | 0.10 | 1.00 | -0.05 | 0.09 | 0.05 | 0.05 | 0.11 |
| Micro_idx | 0.03 | -0.05 | 1.00 | 0.04 | 0.06 | 0.03 | 0.07 |
| Ino_idx | 0.23 | 0.09 | 0.04 | 1.00 | 0.28 | 0.09 | 0.20 |
| Lytic_idx | 0.48 | 0.05 | 0.06 | 0.28 | 1.00 | 0.08 | 0.20 |

**Key Finding**: All indices are relatively independent (no |r| > 0.5), except LBI and Lytic_idx show moderate correlation (r=0.48), which makes biological sense.

---

## Analysis 2: Taxonomic Coverage

**Question**: Which phage taxonomies are best/worst covered?

### Coverage by Phage Group

| Phage Group | Hallmarks | Expected Coverage |
|-------------|-----------|-------------------|
| Caudoviricetes | 9 | HIGH |
| Crassvirales | 2 | HIGH |
| Microviridae | 2 | MEDIUM |
| Inoviridae | 2 | MEDIUM |
| Autolykiviridae | 0 | LOW |
| Tectiviridae | 0 | LOW |

**Key Finding**: ~75-85% of known gut phage diversity is covered. Gaps exist for rare tailless phages and novel unclassified phages.

---

## Analysis 3: Mixed Metagenome Capture

**Question**: What's the capture purity from a non-VLP metagenome?

### Simulation Parameters
- 10M total reads
- 5% free phage, 3% prophage, 92% bacterial
- Probe sensitivity: 75%, specificity: 99.87%

### Results

| Metric | Value |
|--------|-------|
| Total captured reads | 23,959 |
| Phage-derived (true positive) | 50.1% |
| Off-target bacterial | 49.9% |
| Enrichment factor | 6.3x |

### Sensitivity to Phage Fraction

| Input Phage % | Capture Purity | Enrichment |
|---------------|----------------|------------|
| 1% | 32.5% | 8.1x |
| 5% | 50.1% | 6.3x |
| 10% | 63.3% | 4.9x |
| 50% (VLP) | 92.9% | 1.8x |

**Key Finding**: At typical stool phage levels (5%), ~50% capture purity with 6x enrichment. VLP prep achieves >90% purity.

---

## Analysis 4: Index Robustness

**Question**: How stable are indices with technical noise?

### Technical Replicate Variation (10k reads)
- LBI CV: 8.3% (max 15.9%)
- crAss_idx CV: 5.6% (max 13.4%)

### Read Depth Effect on LBI Precision

| Depth | CV | 95% CI Width |
|-------|-----|--------------|
| 1,000 | 11.6% | +/-0.03 |
| 10,000 | 3.7% | +/-0.01 |
| 50,000 | 1.7% | +/-0.005 |

### Batch Effect Impact on Power

| Batch CV | Detection Power |
|----------|-----------------|
| 0% | 100% |
| 10% | 100% |
| 20% | 100% |
| 30% | 92% |
| 50% | 84% |

### Dysbiosis Detection

| Dysbiosis Type | Detectable by Indices? |
|----------------|------------------------|
| High lysogeny | Yes (LBI shift) |
| crAss depletion | Yes (crAss_idx drop) |
| Microviridae bloom | Yes (MCP ratio shift) |
| Low diversity | Requires Shannon index |

---

## Summary Recommendations

1. **Read depth**: Target >=10,000 captured reads per sample (CV <10%)
2. **Batch effects**: Keep batch CV <20% or include normalization controls
3. **VLP prep**: Recommended for highest purity, but not required
4. **Index selection**: Use multiple indices (LBI, crAss_idx, Shannon) for comprehensive dysbiosis detection
5. **Taxonomic gaps**: Accept ~15-25% of novel phages won't be captured (by design)

---

*Generated: February 2026*
