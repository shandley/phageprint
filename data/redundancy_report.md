# Probe Redundancy Analysis Report

## Summary

- Total probes in panel: 12580
- Unique sequences: 10863
- Redundant sequences: 1717 (13.6%)

## Cross-Hallmark Duplicates

The following hallmark pairs have identical probe sequences:

| MCP_Myo | TerL | 576 sequences |
| MCP_Myo | MCP_Podo | 486 sequences |
| MCP_Myo | MCP_crAss | 486 sequences |
| MCP_Podo | MCP_crAss | 486 sequences |
| MCP_Podo | TerL | 486 sequences |
| MCP_crAss | TerL | 486 sequences |
| Endolysin | Lysin_T4 | 166 sequences |
| Acr_IE | Acr_IIA | 3 sequences |

## Root Cause

The duplication appears to be caused by:

1. **Keyword-based mapping**: The same PHROG families may match multiple hallmark keywords
2. **Multi-domain proteins**: Some genes may have both MCP and terminase domains
3. **Database annotation issues**: PHROGs may have broad functional annotations

## Impact

- **TerL lost ALL probes** after deduplication (100% overlap with MCP families)
- **Lysin_T4 lost ALL probes** (100% overlap with Endolysin)
- **Acr_IIA lost 3 probes** (100% overlap with Acr_IE)

## Recommendations

1. **Review PHROG-to-hallmark mappings**: Ensure each PHROG is assigned to only one hallmark
2. **Add TerL-specific probes**: Use INPHARED supplement workflow to get true TerL sequences
3. **Merge redundant hallmarks**: Consider combining Lysin_T4 with Endolysin, Acr_IIA with Acr_IE
4. **Use deduplicated panel** (`probes_core_dedup.fasta`) for ordering
