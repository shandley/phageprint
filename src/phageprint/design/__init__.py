"""Probe and primer design for hallmark gene capture.

This module provides tools to design hybridization probes for
targeted capture of phage hallmark genes.

Two modes are available:
1. Simple mode: Amino acid probes from cluster representatives
2. Full mode: Nucleotide probes via probesmith integration

Usage:
    >>> from phageprint.design import generate_probe_panel, ProbePanel
    >>>
    >>> # Simple: Generate AA probes for core panel
    >>> panel = generate_probe_panel("core")
    >>> print(f"Generated {panel.total_probes} probes")
    >>>
    >>> # Full: Generate nucleotide probes with probesmith
    >>> from phageprint.design import generate_panel_with_probesmith
    >>> panel = generate_panel_with_probesmith("core")
    >>> panel.write("probes.fasta")
"""

from .models import (
    DesignConfig,
    OutputFormat,
    Probe,
    ProbePanel,
    ProbeSet,
    ProbeType,
)

from .probes import (
    calculate_probe_stats,
    estimate_panel_size,
    filter_probes,
    generate_probe_panel,
    generate_probes_for_hallmark,
)

from .nucleotides import (
    NucleotideSequence,
    parse_phrogs_header,
    get_nucleotides_for_hallmark,
    reverse_translate_degenerate,
)

from .probesmith_integration import (
    is_probesmith_available,
    generate_hallmark_probes_full,
    generate_panel_with_probesmith,
    export_for_twist,
    export_for_idt,
)

__all__ = [
    # Models
    "DesignConfig",
    "OutputFormat",
    "Probe",
    "ProbePanel",
    "ProbeSet",
    "ProbeType",
    # Simple probe generation (AA)
    "calculate_probe_stats",
    "estimate_panel_size",
    "filter_probes",
    "generate_probe_panel",
    "generate_probes_for_hallmark",
    # Nucleotide sequences
    "NucleotideSequence",
    "parse_phrogs_header",
    "get_nucleotides_for_hallmark",
    "reverse_translate_degenerate",
    # Probesmith integration
    "is_probesmith_available",
    "generate_hallmark_probes_full",
    "generate_panel_with_probesmith",
    "export_for_twist",
    "export_for_idt",
]
