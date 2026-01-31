"""Primer and probe design for hallmark genes.

Supports two modes:
    - PCR primers: Degenerate primers for ~36-50 targets
    - Hybridization probes: Multiple probes per gene family (uses probesmith)

The choice depends on:
    - Sequence diversity within gene families
    - Desired target count
    - Cost constraints
"""
