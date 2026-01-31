"""Command-line interface for phageprint.

Commands:
    databases: Fetch and explore phage protein databases
    hallmarks: Define and curate hallmark gene families
    diversity: Analyze sequence diversity
    design: Generate primers or probes
"""

from typing import Optional

import typer
from rich.console import Console
from rich.table import Table

from phageprint.databases import (
    VALID_DATABASES,
    FunctionalCategory,
    get_all_status,
    get_backend,
    register_database,
    search,
)
from phageprint.databases.exceptions import (
    DatabaseError,
    DatabaseNotFoundError,
    InvalidDatabaseError,
)

app = typer.Typer(
    name="phageprint",
    help="Hallmark gene panel for phage ecology fingerprinting",
    no_args_is_help=True,
)
console = Console()


# --- Database commands ---
databases_app = typer.Typer(help="Fetch and explore phage protein databases")
app.add_typer(databases_app, name="databases")


@databases_app.command("fetch")
def databases_fetch(
    database: str = typer.Argument(
        "all",
        help="Database to fetch: phrogs, pvogs, inphared, or all",
    ),
    hmm: bool = typer.Option(
        False,
        "--hmm",
        help="Download HMM profiles (large files)",
    ),
    sequences: bool = typer.Option(
        False,
        "--sequences",
        help="Download sequence files",
    ),
    force: bool = typer.Option(
        False,
        "--force",
        "-f",
        help="Re-download even if files exist",
    ),
) -> None:
    """Download phage protein databases."""
    # Determine which databases to fetch
    if database == "all":
        databases_to_fetch = VALID_DATABASES
    elif database in VALID_DATABASES:
        databases_to_fetch = [database]
    else:
        console.print(f"[red]Invalid database: {database}[/red]")
        console.print(f"Valid options: {', '.join(VALID_DATABASES)}, all")
        raise typer.Exit(1)

    for db_name in databases_to_fetch:
        console.print(f"\n[bold blue]Fetching {db_name}...[/bold blue]")

        try:
            backend = get_backend(db_name)
            metadata = backend.fetch(
                force=force,
                include_hmm=hmm,
                include_sequences=sequences,
            )

            # Register in cache
            register_database(metadata)

            console.print(f"[green]✓ Downloaded {db_name}[/green]")
            console.print(f"  Version: {metadata.version}")
            console.print(f"  Families: {metadata.family_count:,}")
            console.print(f"  Size: {metadata.file_size_bytes / 1024:.1f} KB")

        except DatabaseError as e:
            console.print(f"[red]✗ Failed to fetch {db_name}: {e}[/red]")


@databases_app.command("status")
def databases_status() -> None:
    """Show database versions and status."""
    status = get_all_status()

    table = Table(title="Database Status")
    table.add_column("Database", style="cyan")
    table.add_column("Available", style="green")
    table.add_column("Version")
    table.add_column("Families", justify="right")
    table.add_column("Size", justify="right")
    table.add_column("Downloaded")

    for db_name, info in status.items():
        available = "✓" if info["available"] else "✗"
        version = info["version"] or "-"
        families = f"{info['families']:,}" if info["families"] else "-"
        size = f"{info['size_mb']:.1f} MB" if info["size_mb"] else "-"
        downloaded = info["downloaded"][:10] if info["downloaded"] else "-"

        table.add_row(
            db_name,
            available,
            version,
            families,
            size,
            downloaded,
        )

    console.print(table)

    # Show data directory
    from phageprint.databases import DEFAULT_DATA_DIR

    console.print(f"\n[dim]Data directory: {DEFAULT_DATA_DIR}[/dim]")


@databases_app.command("search")
def databases_search(
    query: str = typer.Argument(..., help="Search query"),
    db: Optional[str] = typer.Option(
        None,
        "--db",
        help="Limit to specific database",
    ),
    category: Optional[str] = typer.Option(
        None,
        "--category",
        "-c",
        help="Filter by category (lysis, integration, head, tail, etc.)",
    ),
    limit: int = typer.Option(
        20,
        "--limit",
        "-n",
        help="Maximum results to show",
    ),
) -> None:
    """Search for gene families in databases."""
    # Parse category if provided
    func_category = None
    if category:
        category_lower = category.lower()
        for cat in FunctionalCategory:
            if category_lower in cat.value.lower():
                func_category = cat
                break
        if func_category is None:
            console.print(f"[yellow]Warning: Unknown category '{category}'[/yellow]")

    # Parse databases
    databases = None
    if db:
        if db not in VALID_DATABASES:
            console.print(f"[red]Invalid database: {db}[/red]")
            raise typer.Exit(1)
        databases = [db]

    try:
        results = search(
            query,
            databases=databases,
            category=func_category,
            limit=limit,
        )

        if not results:
            console.print(f"[yellow]No results found for '{query}'[/yellow]")
            console.print("\n[dim]Try:[/dim]")
            console.print("  - Different search terms")
            console.print("  - Fetching databases: phageprint databases fetch all")
            return

        table = Table(title=f"Search Results for '{query}'")
        table.add_column("ID", style="cyan")
        table.add_column("Source")
        table.add_column("Name")
        table.add_column("Category")
        table.add_column("Score", justify="right")

        for result in results:
            f = result.family
            table.add_row(
                f.family_id,
                f.source,
                f.name[:50] + "..." if len(f.name) > 50 else f.name,
                f.category.value[:20],
                f"{result.score:.2f}",
            )

        console.print(table)
        console.print(f"\n[dim]Showing {len(results)} of {limit} max results[/dim]")

    except DatabaseNotFoundError as e:
        console.print(f"[red]{e}[/red]")
        console.print("\n[dim]Fetch databases first:[/dim]")
        console.print("  phageprint databases fetch all")


# --- Hallmarks commands ---
hallmarks_app = typer.Typer(help="Define and curate hallmark gene families")
app.add_typer(hallmarks_app, name="hallmarks")


@hallmarks_app.command("list")
def hallmarks_list(
    panel: str = typer.Option(
        "full",
        "--panel",
        "-p",
        help="Panel type: core, extended, or full",
    ),
    category: Optional[str] = typer.Option(
        None,
        "--category",
        "-c",
        help="Filter by category: structure, lysogeny, lysis, group_specific",
    ),
) -> None:
    """List defined hallmark gene families."""
    from phageprint.hallmarks import (
        ALL_HALLMARKS,
        EcologicalCategory,
        get_panel,
        get_hallmarks_by_category,
    )

    # Get hallmarks based on panel or category
    if category:
        try:
            cat = EcologicalCategory(category)
            hallmarks = get_hallmarks_by_category(cat)
            title = f"Hallmarks: {category}"
        except ValueError:
            console.print(f"[red]Invalid category: {category}[/red]")
            console.print("Valid: structure, lysogeny, lysis, group_specific")
            raise typer.Exit(1)
    else:
        panel_obj = get_panel(panel)
        hallmarks = panel_obj.hallmarks
        title = f"Hallmark Panel: {panel} ({len(hallmarks)} genes)"

    table = Table(title=title)
    table.add_column("ID", style="cyan")
    table.add_column("Name")
    table.add_column("Category")
    table.add_column("Priority", justify="center")
    table.add_column("Target Groups")

    for h in hallmarks:
        groups = ", ".join(g.value[:5] for g in h.target_groups)
        table.add_row(
            h.id,
            h.name[:40] + "..." if len(h.name) > 40 else h.name,
            h.category.value,
            str(h.priority),
            groups,
        )

    console.print(table)
    console.print(f"\n[dim]Use 'phageprint hallmarks info <id>' for details[/dim]")


@hallmarks_app.command("info")
def hallmarks_info(
    name: str = typer.Argument(..., help="Hallmark gene family ID"),
) -> None:
    """Show details for a hallmark gene family."""
    from phageprint.hallmarks import get_hallmark, map_hallmark_to_database

    hallmark = get_hallmark(name)
    if not hallmark:
        console.print(f"[red]Hallmark '{name}' not found[/red]")
        console.print("\n[dim]Use 'phageprint hallmarks list' to see all hallmarks[/dim]")
        raise typer.Exit(1)

    console.print(f"\n[bold cyan]{hallmark.id}[/bold cyan]: {hallmark.name}")
    console.print(f"\n[bold]Description:[/bold] {hallmark.description}")
    console.print(f"\n[bold]Category:[/bold] {hallmark.category.value}")
    console.print(f"[bold]Priority:[/bold] {hallmark.priority}")
    console.print(f"[bold]Target groups:[/bold] {', '.join(g.value for g in hallmark.target_groups)}")
    console.print(f"[bold]Keywords:[/bold] {', '.join(hallmark.keywords)}")

    if hallmark.notes:
        console.print(f"\n[bold]Notes:[/bold] {hallmark.notes}")

    # Show database mappings
    console.print("\n[bold]Database Mappings:[/bold]")

    phrogs = map_hallmark_to_database(hallmark, "phrogs", max_results=5)
    if phrogs:
        console.print(f"  PHROGs ({len(phrogs)} matches):")
        for f in phrogs[:5]:
            console.print(f"    - {f.family_id}: {f.name[:50]}")
    else:
        console.print("  PHROGs: [dim]No mappings (database may not be downloaded)[/dim]")

    pvogs = map_hallmark_to_database(hallmark, "pvogs", max_results=5)
    if pvogs:
        console.print(f"  pVOGs ({len(pvogs)} matches):")
        for f in pvogs[:5]:
            console.print(f"    - {f.family_id}: {f.name[:50]}")
    else:
        console.print("  pVOGs: [dim]No mappings (database may not be downloaded)[/dim]")


@hallmarks_app.command("mapping")
def hallmarks_mapping(
    output: Optional[str] = typer.Option(
        None,
        "--output",
        "-o",
        help="Export mappings to TSV file",
    ),
) -> None:
    """Show or export hallmark-to-database mappings."""
    from pathlib import Path
    from phageprint.hallmarks import get_mapping_summary, export_mappings_tsv

    if output:
        export_mappings_tsv(Path(output))
        console.print(f"[green]Mappings exported to {output}[/green]")
        return

    summary = get_mapping_summary()

    console.print("\n[bold blue]Hallmark Mapping Summary[/bold blue]")
    console.print(f"\nTotal hallmarks: {summary['total_hallmarks']}")
    console.print(f"Mapped hallmarks: {summary['mapped_hallmarks']}")
    console.print(f"Total PHROGs mapped: {summary['total_phrogs_mapped']}")
    console.print(f"Total pVOGs mapped: {summary['total_pvogs_mapped']}")

    console.print("\n[bold]By Category:[/bold]")
    for cat, counts in summary["by_category"].items():
        console.print(f"  {cat}: {counts['mapped']}/{counts['total']} mapped")

    console.print("\n[bold]By Confidence:[/bold]")
    for conf, count in summary["by_confidence"].items():
        console.print(f"  {conf}: {count}")

    console.print("\n[dim]Use --output to export full mappings to TSV[/dim]")


@hallmarks_app.command("panel")
def hallmarks_panel(
    panel_type: str = typer.Argument(
        "extended",
        help="Panel type: core, extended, or full",
    ),
) -> None:
    """Show panel statistics and coverage."""
    from phageprint.hallmarks import get_panel

    if panel_type not in ["core", "extended", "full"]:
        console.print(f"[red]Invalid panel type: {panel_type}[/red]")
        console.print("Valid options: core, extended, full")
        raise typer.Exit(1)

    panel = get_panel(panel_type)
    panel.load_mappings()
    stats = panel.get_statistics()

    console.print(f"\n[bold blue]Panel: {panel.name}[/bold blue]")
    console.print(f"{panel.description}")
    console.print(f"\n[bold]Statistics:[/bold]")
    console.print(f"  Total hallmarks: {stats.total_hallmarks}")

    console.print("\n[bold]By Category:[/bold]")
    for cat, count in stats.by_category.items():
        console.print(f"  {cat}: {count}")

    console.print("\n[bold]By Priority:[/bold]")
    for pri, count in sorted(stats.by_priority.items()):
        console.print(f"  Priority {pri}: {count}")

    console.print("\n[bold]Database Coverage:[/bold]")
    console.print(f"  PHROGs mapped: {stats.mapped_phrogs}")
    console.print(f"  pVOGs mapped: {stats.mapped_pvogs}")


# --- Diversity commands ---
diversity_app = typer.Typer(help="Analyze sequence diversity within gene families")
app.add_typer(diversity_app, name="diversity")


@diversity_app.command("analyze")
def diversity_analyze(
    hallmark: str = typer.Argument(..., help="Hallmark gene ID to analyze"),
    max_sequences: int = typer.Option(
        500,
        "--max-seqs",
        "-n",
        help="Maximum sequences to analyze",
    ),
) -> None:
    """Analyze sequence diversity for a hallmark gene."""
    from phageprint.diversity import (
        analyze_hallmark_diversity,
        assess_feasibility,
        is_sequences_available,
    )
    from phageprint.hallmarks import get_hallmark

    # Validate hallmark
    h = get_hallmark(hallmark)
    if not h:
        console.print(f"[red]Hallmark '{hallmark}' not found[/red]")
        console.print("\n[dim]Use 'phageprint hallmarks list' to see all hallmarks[/dim]")
        raise typer.Exit(1)

    # Check sequences availability
    if not is_sequences_available("phrogs"):
        console.print("[yellow]Warning: PHROGs sequences not available[/yellow]")
        console.print("Fetch sequences with: phageprint databases fetch phrogs --sequences")
        console.print()

    console.print(f"\n[bold blue]Analyzing diversity for {hallmark}[/bold blue]")
    console.print(f"Name: {h.name}")

    with console.status("Analyzing..."):
        metrics = analyze_hallmark_diversity(h, max_sequences=max_sequences)

    if metrics.total_sequences == 0:
        console.print("[yellow]No sequences found for this hallmark[/yellow]")
        console.print("\n[dim]Possible reasons:[/dim]")
        console.print("  - Sequences not downloaded")
        console.print("  - No database mappings for this hallmark")
        return

    # Display results
    console.print(f"\n[bold]Sequence Statistics:[/bold]")
    console.print(f"  Total sequences: {metrics.total_sequences}")
    if metrics.avg_sequence_length:
        console.print(f"  Average length: {metrics.avg_sequence_length:.0f} aa")
        console.print(f"  Length std dev: {metrics.length_std:.1f}")

    # Clustering results
    console.print(f"\n[bold]Clustering Results:[/bold]")
    if metrics.clustering_70:
        c70 = metrics.clustering_70
        console.print(f"  70% identity: {c70.num_clusters} clusters (compression: {c70.compression_ratio:.2f})")
    if metrics.clustering_80:
        c80 = metrics.clustering_80
        console.print(f"  80% identity: {c80.num_clusters} clusters (compression: {c80.compression_ratio:.2f})")
    if metrics.clustering_90:
        c90 = metrics.clustering_90
        console.print(f"  90% identity: {c90.num_clusters} clusters (compression: {c90.compression_ratio:.2f})")

    # Conservation if available
    if metrics.conservation:
        console.print(f"\n[bold]Conservation Analysis:[/bold]")
        console.print(f"  Overall conservation: {metrics.conservation.overall_conservation:.2%}")
        console.print(f"  Conserved regions: {metrics.conservation.num_conserved_regions}")
        if metrics.conservation.longest_conserved_region:
            console.print(f"  Longest conserved: {metrics.conservation.longest_conserved_region} positions")

    # Feasibility assessment
    assessment = assess_feasibility(metrics)

    console.print(f"\n[bold]Feasibility Assessment:[/bold]")
    rating_colors = {
        "excellent": "green",
        "good": "blue",
        "moderate": "yellow",
        "difficult": "red",
        "not_feasible": "red bold",
    }
    color = rating_colors.get(assessment.rating.value, "white")
    console.print(f"  Rating: [{color}]{assessment.rating.value.upper()}[/{color}]")
    console.print(f"  Primer feasible: {'Yes' if assessment.primer_feasible else 'No'}")
    if assessment.primer_feasible:
        console.print(f"  Primer sets needed: {assessment.num_primer_sets}")
    console.print(f"  Probe recommended: {'Yes' if assessment.probe_recommended else 'No'}")
    if assessment.probe_recommended:
        console.print(f"  Probes estimated: {assessment.num_probes_estimated}")
    console.print(f"\n[dim]{assessment.rationale}[/dim]")


@diversity_app.command("report")
def diversity_report(
    panel: str = typer.Option(
        "core",
        "--panel",
        "-p",
        help="Panel to analyze: core, extended, or full",
    ),
    max_sequences: int = typer.Option(
        200,
        "--max-seqs",
        "-n",
        help="Maximum sequences per hallmark",
    ),
    output: Optional[str] = typer.Option(
        None,
        "--output",
        "-o",
        help="Export report to JSON file",
    ),
) -> None:
    """Generate full diversity report for a hallmark panel."""
    from phageprint.diversity import (
        assess_panel_feasibility,
        generate_feasibility_summary,
        is_sequences_available,
    )
    from phageprint.hallmarks import get_panel
    import json

    # Check sequences availability
    if not is_sequences_available("phrogs"):
        console.print("[yellow]Warning: PHROGs sequences not available[/yellow]")
        console.print("Fetch sequences with: phageprint databases fetch phrogs --sequences")
        console.print()

    panel_obj = get_panel(panel)
    console.print(f"\n[bold blue]Diversity Report: {panel} panel ({len(panel_obj.hallmarks)} hallmarks)[/bold blue]")

    with console.status(f"Analyzing {len(panel_obj.hallmarks)} hallmarks..."):
        report = assess_panel_feasibility(
            panel_obj,
            max_sequences_per_hallmark=max_sequences,
        )

    summary = generate_feasibility_summary(report)

    # Display summary
    console.print(f"\n[bold]Summary:[/bold]")
    console.print(f"  Total hallmarks: {summary['total_hallmarks']}")
    console.print(f"  Primer feasible: {summary['primer_feasible']}")
    console.print(f"  Probe recommended: {summary['probe_recommended']}")
    console.print(f"  Total primer sets needed: {summary['total_primers_needed']}")
    console.print(f"  Total probes needed: {summary['total_probes_needed']}")

    console.print(f"\n[bold]By Rating:[/bold]")
    for rating, count in summary["by_rating"].items():
        if count > 0:
            console.print(f"  {rating}: {count}")

    # Show individual assessments in table
    table = Table(title="Individual Assessments")
    table.add_column("Hallmark", style="cyan")
    table.add_column("Sequences", justify="right")
    table.add_column("Clusters (80%)", justify="right")
    table.add_column("Rating")
    table.add_column("Approach")

    for assessment in report.assessments:
        seqs = str(assessment.metrics.total_sequences) if assessment.metrics else "-"
        clusters = str(assessment.metrics.clustering_80.num_clusters) if assessment.metrics and assessment.metrics.clustering_80 else "-"

        rating_colors = {
            "excellent": "green",
            "good": "blue",
            "moderate": "yellow",
            "difficult": "red",
            "not_feasible": "red",
        }
        color = rating_colors.get(assessment.rating.value, "white")
        rating = f"[{color}]{assessment.rating.value}[/{color}]"

        approach = "Primers" if assessment.primer_feasible else ("Probes" if assessment.probe_recommended else "N/A")

        table.add_row(
            assessment.hallmark_id,
            seqs,
            clusters,
            rating,
            approach,
        )

    console.print(table)

    console.print(f"\n[bold]Recommendation:[/bold]")
    console.print(f"  {summary['recommendation']}")

    # Export if requested
    if output:
        export_data = {
            "panel": panel,
            "summary": summary,
            "assessments": [
                {
                    "hallmark_id": a.hallmark_id,
                    "rating": a.rating.value,
                    "primer_feasible": a.primer_feasible,
                    "num_primer_sets": a.num_primer_sets,
                    "probe_recommended": a.probe_recommended,
                    "num_probes": a.num_probes_estimated,
                    "rationale": a.rationale,
                    "total_sequences": a.metrics.total_sequences if a.metrics else 0,
                    "clusters_80": a.metrics.clustering_80.num_clusters if a.metrics and a.metrics.clustering_80 else None,
                }
                for a in report.assessments
            ],
        }
        with open(output, "w") as f:
            json.dump(export_data, f, indent=2)
        console.print(f"\n[green]Report exported to {output}[/green]")


@diversity_app.command("feasibility")
def diversity_feasibility(
    hallmark: Optional[str] = typer.Argument(
        None,
        help="Specific hallmark to assess (or all if omitted)",
    ),
    panel: str = typer.Option(
        "core",
        "--panel",
        "-p",
        help="Panel to assess if no hallmark specified",
    ),
) -> None:
    """Assess primer vs probe feasibility for hallmark genes."""
    from phageprint.diversity import (
        analyze_hallmark_diversity,
        assess_feasibility,
        assess_panel_feasibility,
        is_sequences_available,
    )
    from phageprint.hallmarks import get_hallmark, get_panel

    if not is_sequences_available("phrogs"):
        console.print("[yellow]Warning: PHROGs sequences not available[/yellow]")
        console.print("Fetch sequences with: phageprint databases fetch phrogs --sequences")
        console.print()

    if hallmark:
        # Single hallmark
        h = get_hallmark(hallmark)
        if not h:
            console.print(f"[red]Hallmark '{hallmark}' not found[/red]")
            raise typer.Exit(1)

        with console.status("Analyzing..."):
            metrics = analyze_hallmark_diversity(h)
            assessment = assess_feasibility(metrics)

        console.print(f"\n[bold blue]Feasibility Assessment: {hallmark}[/bold blue]")
        console.print(f"\nRating: [bold]{assessment.rating.value.upper()}[/bold]")
        console.print(f"\n{assessment.rationale}")

        if assessment.primer_feasible:
            console.print(f"\n[green]✓ Primers feasible[/green]")
            console.print(f"  Recommended primer sets: {assessment.num_primer_sets}")
        else:
            console.print(f"\n[red]✗ Primers not recommended[/red]")

        if assessment.probe_recommended:
            console.print(f"\n[blue]→ Probes recommended[/blue]")
            console.print(f"  Estimated probes needed: {assessment.num_probes_estimated}")

    else:
        # Panel assessment
        panel_obj = get_panel(panel)
        console.print(f"\n[bold blue]Feasibility Assessment: {panel} panel[/bold blue]")

        with console.status(f"Analyzing {len(panel_obj.hallmarks)} hallmarks..."):
            report = assess_panel_feasibility(panel_obj)

        # Summary table
        table = Table(title="Feasibility Summary")
        table.add_column("Hallmark", style="cyan")
        table.add_column("Rating")
        table.add_column("Primers", justify="center")
        table.add_column("Probes", justify="center")
        table.add_column("Notes")

        for a in report.assessments:
            rating_colors = {
                "excellent": "green",
                "good": "blue",
                "moderate": "yellow",
                "difficult": "red",
                "not_feasible": "red",
            }
            color = rating_colors.get(a.rating.value, "white")

            primers = f"[green]{a.num_primer_sets}[/green]" if a.primer_feasible else "[red]✗[/red]"
            probes = f"[blue]{a.num_probes_estimated}[/blue]" if a.probe_recommended else "-"

            table.add_row(
                a.hallmark_id,
                f"[{color}]{a.rating.value}[/{color}]",
                primers,
                probes,
                a.rationale[:40] + "..." if len(a.rationale) > 40 else a.rationale,
            )

        console.print(table)

        # Totals
        console.print(f"\n[bold]Totals:[/bold]")
        console.print(f"  Primer-feasible hallmarks: {report.primer_feasible_count}/{report.total_hallmarks}")
        console.print(f"  Total primer sets needed: {report.total_primers_needed}")
        console.print(f"  Hallmarks needing probes: {report.probe_recommended_count}")
        console.print(f"  Total probes needed: {report.total_probes_needed}")


# --- Design commands ---
design_app = typer.Typer(help="Generate primers or probes for hallmark genes")
app.add_typer(design_app, name="design")


@design_app.command("probes")
def design_probes(
    panel: str = typer.Option(
        "core",
        "--panel",
        "-p",
        help="Panel to design probes for: core, extended, or full",
    ),
    output: str = typer.Option(
        "probes.fasta",
        "-o", "--output",
        help="Output file for probes",
    ),
    format: str = typer.Option(
        "fasta",
        "--format",
        "-f",
        help="Output format: fasta or tsv",
    ),
    max_sequences: int = typer.Option(
        500,
        "--max-seqs",
        "-n",
        help="Maximum sequences per hallmark for clustering",
    ),
) -> None:
    """Generate hybridization probes for hallmark genes.

    Creates one probe per cluster representative at 80% identity threshold.
    """
    from pathlib import Path
    from phageprint.design import (
        generate_probe_panel,
        calculate_probe_stats,
        OutputFormat,
    )
    from phageprint.diversity import is_sequences_available

    if not is_sequences_available("phrogs"):
        console.print("[red]Error: PHROGs sequences not available[/red]")
        console.print("Fetch sequences first: phageprint databases fetch phrogs --sequences")
        raise typer.Exit(1)

    console.print(f"\n[bold blue]Generating probes for {panel} panel[/bold blue]")

    with console.status("Clustering sequences and generating probes..."):
        probe_panel = generate_probe_panel(
            panel,
            max_sequences_per_hallmark=max_sequences,
        )

    stats = calculate_probe_stats(probe_panel)

    # Display summary
    console.print(f"\n[bold green]Generated {probe_panel.total_probes} probes[/bold green]")
    console.print(f"\n[bold]Summary:[/bold]")
    console.print(f"  Hallmarks covered: {probe_panel.total_hallmarks}")
    console.print(f"  Total probes: {probe_panel.total_probes}")
    console.print(f"  Total sequence length: {stats['total_length']:,} aa")
    console.print(f"  Average probe length: {stats['avg_length']:.1f} aa")
    console.print(f"  Length range: {stats['min_length']}-{stats['max_length']} aa")

    # Show per-hallmark breakdown
    console.print(f"\n[bold]Probes per hallmark:[/bold]")
    table = Table()
    table.add_column("Hallmark", style="cyan")
    table.add_column("Probes", justify="right")

    for ps in probe_panel.probe_sets:
        table.add_row(ps.hallmark_id, str(ps.num_probes))

    console.print(table)

    # Write output
    output_path = Path(output)
    output_fmt = OutputFormat.TSV if format.lower() == "tsv" else OutputFormat.FASTA

    probe_panel.write(output_path, output_fmt)
    console.print(f"\n[green]✓ Probes written to {output}[/green]")


@design_app.command("estimate")
def design_estimate(
    panel: str = typer.Option(
        "core",
        "--panel",
        "-p",
        help="Panel to estimate: core, extended, or full",
    ),
    max_sequences: int = typer.Option(
        200,
        "--max-seqs",
        "-n",
        help="Maximum sequences per hallmark",
    ),
) -> None:
    """Estimate probe panel size without generating probes."""
    from phageprint.design import estimate_panel_size
    from phageprint.diversity import is_sequences_available

    if not is_sequences_available("phrogs"):
        console.print("[yellow]Warning: PHROGs sequences not available[/yellow]")
        console.print("Estimates may be inaccurate without sequence data.")
        console.print()

    console.print(f"\n[bold blue]Estimating probe panel size for {panel}[/bold blue]")

    with console.status("Analyzing diversity..."):
        estimates = estimate_panel_size(
            panel,
            max_sequences_per_hallmark=max_sequences,
        )

    console.print(f"\n[bold]Panel: {estimates['panel_name']}[/bold]")
    console.print(f"\n[bold]Estimated probes needed: {estimates['total_probes_estimated']}[/bold]")

    table = Table(title="Per-Hallmark Estimates")
    table.add_column("Hallmark", style="cyan")
    table.add_column("Sequences", justify="right")
    table.add_column("Clusters (80%)", justify="right")

    for h in estimates["hallmarks"]:
        table.add_row(
            h["id"],
            str(h["sequences"]),
            str(h["clusters"]),
        )

    console.print(table)

    console.print(f"\n[dim]Total clusters at 80% identity: {estimates['total_clusters']}[/dim]")
    console.print(f"[dim]This equals approximately {estimates['total_probes_estimated']} probes[/dim]")


@design_app.command("info")
def design_info(
    probe_file: str = typer.Argument(..., help="Probe file (FASTA or TSV)"),
) -> None:
    """Show information about a probe file."""
    from pathlib import Path

    path = Path(probe_file)
    if not path.exists():
        console.print(f"[red]File not found: {probe_file}[/red]")
        raise typer.Exit(1)

    # Count probes
    probe_count = 0
    hallmarks = set()

    if path.suffix in [".fasta", ".fa", ".faa"]:
        with open(path) as f:
            for line in f:
                if line.startswith(">"):
                    probe_count += 1
                    # Extract hallmark from header
                    if "hallmark=" in line:
                        h = line.split("hallmark=")[1].split()[0]
                        hallmarks.add(h)
    elif path.suffix == ".tsv":
        with open(path) as f:
            header = f.readline()  # Skip header
            for line in f:
                if line.strip():
                    probe_count += 1
                    parts = line.strip().split("\t")
                    if len(parts) > 1:
                        hallmarks.add(parts[1])

    console.print(f"\n[bold blue]Probe File Info: {probe_file}[/bold blue]")
    console.print(f"\n[bold]Statistics:[/bold]")
    console.print(f"  Total probes: {probe_count}")
    console.print(f"  Hallmarks covered: {len(hallmarks)}")
    console.print(f"  File size: {path.stat().st_size / 1024:.1f} KB")

    if hallmarks:
        console.print(f"\n[bold]Hallmarks:[/bold]")
        for h in sorted(hallmarks):
            console.print(f"  - {h}")


@design_app.command("nucleotide")
def design_nucleotide(
    panel: str = typer.Option(
        "core",
        "--panel",
        "-p",
        help="Panel to design probes for: core, extended, or full",
    ),
    output: str = typer.Option(
        "probes_nt.fasta",
        "-o", "--output",
        help="Output file for probes",
    ),
    format: str = typer.Option(
        "fasta",
        "--format",
        "-f",
        help="Output format: fasta, tsv, twist, or idt",
    ),
    probe_length: int = typer.Option(
        120,
        "--length",
        "-l",
        help="Target probe length in bp",
    ),
    tiling: float = typer.Option(
        1.5,
        "--tiling",
        "-t",
        help="Tiling density (1.0=no overlap, 2.0=50%% overlap)",
    ),
    max_genbank: int = typer.Option(
        50,
        "--max-genbank",
        "-g",
        help="Maximum sequences to fetch from GenBank per hallmark",
    ),
    email: str = typer.Option(
        "phageprint@example.com",
        "--email",
        "-e",
        help="Email for NCBI Entrez (required for GenBank access)",
    ),
    no_fetch: bool = typer.Option(
        False,
        "--no-fetch",
        help="Skip GenBank fetching, use reverse translation only",
    ),
) -> None:
    """Generate nucleotide probes using probesmith integration.

    This command:
    1. Clusters hallmark gene sequences at 80% identity
    2. Fetches nucleotide CDS from GenBank for cluster representatives
    3. Generates tiled probes using probesmith (if installed)
    4. Deduplicates and optimizes probe panel
    5. Exports in various formats for synthesis
    """
    from pathlib import Path
    from phageprint.design import (
        is_probesmith_available,
        generate_panel_with_probesmith,
        calculate_probe_stats,
        export_for_twist,
        export_for_idt,
        OutputFormat,
    )
    from phageprint.diversity import is_sequences_available

    if not is_sequences_available("phrogs"):
        console.print("[red]Error: PHROGs sequences not available[/red]")
        console.print("Fetch sequences first: phageprint databases fetch phrogs --sequences")
        raise typer.Exit(1)

    # Check probesmith
    if is_probesmith_available():
        console.print("[green]✓ probesmith detected[/green]")
    else:
        console.print("[yellow]⚠ probesmith not installed - using basic mode[/yellow]")
        console.print("  Install for full features: pip install phageprint[probes]")

    console.print(f"\n[bold blue]Generating nucleotide probes for {panel} panel[/bold blue]")
    console.print(f"  Probe length: {probe_length} bp")
    console.print(f"  Tiling density: {tiling}x")
    if not no_fetch:
        console.print(f"  GenBank fetch: up to {max_genbank} per hallmark")
    else:
        console.print("  GenBank fetch: disabled (using reverse translation)")

    with console.status("Fetching sequences and generating probes (this may take a while)..."):
        probe_panel = generate_panel_with_probesmith(
            panel,
            max_genbank_fetch=0 if no_fetch else max_genbank,
            probe_length=probe_length,
            tiling_density=tiling,
            email=email,
        )

    if probe_panel.total_probes == 0:
        console.print("[red]No probes generated. Check that sequences are available.[/red]")
        raise typer.Exit(1)

    stats = calculate_probe_stats(probe_panel)

    # Display summary
    console.print(f"\n[bold green]Generated {probe_panel.total_probes} nucleotide probes[/bold green]")
    console.print(f"\n[bold]Summary:[/bold]")
    console.print(f"  Hallmarks covered: {probe_panel.total_hallmarks}")
    console.print(f"  Total probes: {probe_panel.total_probes}")
    console.print(f"  Total sequence length: {stats['total_length']:,} bp")
    console.print(f"  Average probe length: {stats['avg_length']:.1f} bp")
    console.print(f"  Length range: {stats['min_length']}-{stats['max_length']} bp")

    # Show per-hallmark breakdown
    table = Table(title="Probes per Hallmark")
    table.add_column("Hallmark", style="cyan")
    table.add_column("Probes", justify="right")

    for ps in probe_panel.probe_sets:
        table.add_row(ps.hallmark_id, str(ps.num_probes))

    console.print(table)

    # Write output
    output_path = Path(output)
    fmt = format.lower()

    if fmt == "twist":
        count = export_for_twist(probe_panel, output_path)
        console.print(f"\n[green]✓ {count} probes exported in Twist format to {output}[/green]")
    elif fmt == "idt":
        count = export_for_idt(probe_panel, output_path)
        console.print(f"\n[green]✓ {count} probes exported in IDT format to {output}[/green]")
    elif fmt == "tsv":
        probe_panel.write(output_path, OutputFormat.TSV)
        console.print(f"\n[green]✓ Probes written to {output}[/green]")
    else:
        probe_panel.write(output_path, OutputFormat.FASTA)
        console.print(f"\n[green]✓ Probes written to {output}[/green]")

    console.print(f"\n[dim]Ready for synthesis ordering![/dim]")


# --- Simulation commands ---
simulation_app = typer.Typer(help="Power analysis and simulation for dysbiosis detection")
app.add_typer(simulation_app, name="simulation")


@simulation_app.command("power")
def simulation_power(
    markers: str = typer.Option(
        "10,25,50,100,250",
        "--markers",
        "-m",
        help="Comma-separated marker counts to test",
    ),
    samples: str = typer.Option(
        "20,50",
        "--samples",
        "-s",
        help="Comma-separated sample sizes per group",
    ),
    effects: str = typer.Option(
        "0.2,0.5,0.8",
        "--effects",
        "-e",
        help="Comma-separated effect sizes (Cohen's d)",
    ),
    iterations: int = typer.Option(
        1000,
        "--iterations",
        "-n",
        help="Number of Monte Carlo iterations per condition",
    ),
    method: str = typer.Option(
        "permanova",
        "--method",
        help="Detection method: permanova, ttest, ecological_index, random_forest",
    ),
    dysbiosis: str = typer.Option(
        "alpha_diversity",
        "--dysbiosis",
        "-d",
        help="Dysbiosis type: alpha_diversity, beta_diversity, group_depletion, combined",
    ),
    output: Optional[str] = typer.Option(
        None,
        "--output",
        "-o",
        help="Output file for results (JSON)",
    ),
    quick: bool = typer.Option(
        False,
        "--quick",
        "-q",
        help="Use quick mode with reduced permutations",
    ),
    seed: Optional[int] = typer.Option(
        None,
        "--seed",
        help="Random seed for reproducibility",
    ),
) -> None:
    """Run power analysis to determine minimum markers for dysbiosis detection.

    Performs Monte Carlo simulation to estimate statistical power at
    different marker counts, sample sizes, and effect sizes.

    Example:
        phageprint simulation power --markers 25,50,100 --samples 20 --iterations 100 --quick
    """
    from phageprint.simulation import (
        SimulationConfig,
        DysbiosisType,
        DetectionMethod,
        run_power_study,
        save_power_report,
        generate_power_table,
        find_minimum_markers,
        summarize_power_report,
    )

    # Parse parameters
    try:
        marker_counts = [int(m.strip()) for m in markers.split(",")]
        sample_sizes = [int(s.strip()) for s in samples.split(",")]
        effect_sizes = [float(e.strip()) for e in effects.split(",")]
    except ValueError as e:
        console.print(f"[red]Error parsing parameters: {e}[/red]")
        raise typer.Exit(1)

    # Parse detection method
    try:
        detection_method = DetectionMethod(method)
    except ValueError:
        console.print(f"[red]Invalid detection method: {method}[/red]")
        console.print("Valid options: permanova, ttest, ecological_index, random_forest")
        raise typer.Exit(1)

    # Parse dysbiosis type
    try:
        dysbiosis_type = DysbiosisType(dysbiosis)
    except ValueError:
        console.print(f"[red]Invalid dysbiosis type: {dysbiosis}[/red]")
        console.print("Valid options: alpha_diversity, beta_diversity, group_depletion, combined")
        raise typer.Exit(1)

    # Create configuration
    config = SimulationConfig(
        n_iterations=iterations,
        marker_counts=marker_counts,
        sample_sizes=sample_sizes,
        effect_sizes=effect_sizes,
        dysbiosis_types=[dysbiosis_type],
        detection_methods=[detection_method],
        random_seed=seed,
    )

    console.print(f"\n[bold blue]Power Analysis Simulation[/bold blue]")
    console.print(f"Markers: {marker_counts}")
    console.print(f"Sample sizes: {sample_sizes}")
    console.print(f"Effect sizes: {effect_sizes}")
    console.print(f"Method: {detection_method.value}")
    console.print(f"Dysbiosis: {dysbiosis_type.value}")
    console.print(f"Iterations: {iterations}")
    console.print(f"Total conditions: {config.total_conditions}")

    # Progress callback
    def progress_cb(desc: str, current: int, total: int) -> None:
        console.print(f"  [{current}/{total}] {desc}", end="\r")

    console.print("\n[dim]Running simulations...[/dim]")

    with console.status("Running power analysis..."):
        report = run_power_study(
            config,
            quick_detection=quick,
            progress_callback=progress_cb,
        )

    console.print(f"\n[green]Completed in {report.runtime_seconds:.1f} seconds[/green]")

    # Display results table
    table = Table(title="Power Analysis Results")
    table.add_column("Markers", style="cyan", justify="right")
    table.add_column("N/group", justify="right")
    table.add_column("Effect", justify="right")
    table.add_column("Power", justify="right")
    table.add_column("95% CI")

    power_data = generate_power_table(report)
    for row in power_data:
        power_str = f"{row['power']:.0%}"
        if row["power"] >= 0.80:
            power_str = f"[green]{power_str}[/green]"
        elif row["power"] >= 0.50:
            power_str = f"[yellow]{power_str}[/yellow]"
        else:
            power_str = f"[red]{power_str}[/red]"

        table.add_row(
            str(row["markers"]),
            str(row["n_per_group"]),
            f"{row['effect_size']:.1f}",
            power_str,
            row["ci_str"],
        )

    console.print(table)

    # Show minimum marker recommendations
    console.print("\n[bold]Minimum Markers for 80% Power:[/bold]")
    recommendations = find_minimum_markers(report, target_power=0.80)

    if "recommendations" in recommendations:
        for key, rec in recommendations["recommendations"].items():
            effect = rec["effect_size"]
            if rec.get("minimum_markers"):
                console.print(
                    f"  Effect d={effect}: [green]{rec['minimum_markers']} markers[/green] "
                    f"(power={rec['achieved_power']:.0%})"
                )
            else:
                console.print(
                    f"  Effect d={effect}: [yellow]Target not achieved[/yellow] "
                    f"(best: {rec.get('best_markers', 'N/A')} markers, "
                    f"power={rec.get('best_power', 0):.0%})"
                )

    # Save results if requested
    if output:
        save_power_report(report, output)
        console.print(f"\n[green]Results saved to {output}[/green]")


@simulation_app.command("community")
def simulation_community(
    samples: int = typer.Option(
        100,
        "--samples",
        "-s",
        help="Number of samples to generate (split evenly healthy/dysbiotic)",
    ),
    markers: int = typer.Option(
        50,
        "--markers",
        "-m",
        help="Number of markers per sample",
    ),
    dysbiosis: str = typer.Option(
        "alpha_diversity",
        "--dysbiosis",
        "-d",
        help="Dysbiosis type: alpha_diversity, beta_diversity, group_depletion, combined",
    ),
    effect: float = typer.Option(
        0.5,
        "--effect",
        "-e",
        help="Effect size (Cohen's d) for dysbiosis",
    ),
    output: str = typer.Option(
        "communities.tsv",
        "--output",
        "-o",
        help="Output file (TSV format)",
    ),
    seed: Optional[int] = typer.Option(
        None,
        "--seed",
        help="Random seed for reproducibility",
    ),
) -> None:
    """Generate synthetic phage community profiles.

    Creates a TSV file with simulated community abundance data
    for healthy and dysbiotic samples.

    Example:
        phageprint simulation community --samples 100 --markers 50 --effect 0.5
    """
    from phageprint.simulation import (
        DysbiosisType,
        generate_study_cohort,
        export_cohort_tsv,
        calculate_cohort_diversity_stats,
    )

    # Parse dysbiosis type
    try:
        dysbiosis_type = DysbiosisType(dysbiosis)
    except ValueError:
        console.print(f"[red]Invalid dysbiosis type: {dysbiosis}[/red]")
        raise typer.Exit(1)

    n_per_group = samples // 2

    console.print(f"\n[bold blue]Generating Synthetic Communities[/bold blue]")
    console.print(f"Samples: {n_per_group} healthy + {n_per_group} dysbiotic")
    console.print(f"Markers: {markers}")
    console.print(f"Dysbiosis: {dysbiosis_type.value}")
    console.print(f"Effect size: {effect}")

    with console.status("Generating communities..."):
        cohort = generate_study_cohort(
            n_healthy=n_per_group,
            n_dysbiotic=n_per_group,
            n_markers=markers,
            dysbiosis_type=dysbiosis_type,
            effect_size=effect,
            random_seed=seed,
        )

    # Calculate diversity statistics
    stats = calculate_cohort_diversity_stats(cohort)

    console.print(f"\n[bold]Diversity Statistics:[/bold]")
    console.print(f"  Healthy Shannon: {stats['healthy']['shannon_mean']:.2f} "
                  f"(±{stats['healthy']['shannon_std']:.2f})")
    console.print(f"  Dysbiotic Shannon: {stats['dysbiotic']['shannon_mean']:.2f} "
                  f"(±{stats['dysbiotic']['shannon_std']:.2f})")
    console.print(f"  Healthy richness: {stats['healthy']['richness_mean']:.1f} "
                  f"(±{stats['healthy']['richness_std']:.1f})")
    console.print(f"  Dysbiotic richness: {stats['dysbiotic']['richness_mean']:.1f} "
                  f"(±{stats['dysbiotic']['richness_std']:.1f})")

    # Export
    export_cohort_tsv(cohort, output)
    console.print(f"\n[green]Communities exported to {output}[/green]")


@simulation_app.command("validate")
def simulation_validate(
    panel: str = typer.Option(
        "core",
        "--panel",
        "-p",
        help="Panel to validate: core, extended, or full",
    ),
    database: str = typer.Option(
        "phrogs",
        "--database",
        "-d",
        help="Database to validate against: phrogs or pvogs",
    ),
    output: Optional[str] = typer.Option(
        None,
        "--output",
        "-o",
        help="Output file for validation report (JSON)",
    ),
) -> None:
    """Validate probe panel coverage against sequence databases.

    Tests how well the designed probes would capture sequences
    in the reference databases.

    Example:
        phageprint simulation validate --panel core --database phrogs
    """
    from phageprint.simulation import (
        validate_probe_coverage,
        save_validation_report,
        estimate_capture_rate,
        identify_coverage_gaps,
    )
    from phageprint.diversity import is_sequences_available

    console.print(f"\n[bold blue]Probe Validation[/bold blue]")
    console.print(f"Panel: {panel}")
    console.print(f"Database: {database}")

    # Check if sequences are available
    if not is_sequences_available(database):
        console.print(f"\n[yellow]Warning: {database} sequences not available[/yellow]")
        console.print(f"Fetch sequences first: phageprint databases fetch {database} --sequences")
        console.print("\n[dim]Running validation with available data...[/dim]")

    with console.status("Validating probe coverage..."):
        report = validate_probe_coverage(panel, database)

    # Display results
    table = Table(title=f"Coverage Results: {panel} panel")
    table.add_column("Hallmark", style="cyan")
    table.add_column("Sequences", justify="right")
    table.add_column("Covered", justify="right")
    table.add_column("Coverage", justify="right")
    table.add_column("Status")

    for result in sorted(report.results, key=lambda r: r.coverage_rate):
        coverage_str = f"{result.coverage_rate:.0%}"
        if result.coverage_rate >= 0.80:
            status = "[green]OK[/green]"
        elif result.coverage_rate >= 0.50:
            status = "[yellow]LOW[/yellow]"
        else:
            status = "[red]POOR[/red]"

        table.add_row(
            result.hallmark_id,
            str(result.total_sequences),
            str(result.sequences_covered),
            coverage_str,
            status,
        )

    console.print(table)

    # Summary
    console.print(f"\n[bold]Summary:[/bold]")
    console.print(f"  Overall coverage: {report.overall_coverage:.1%}")
    console.print(f"  Hallmarks analyzed: {report.n_hallmarks}")
    console.print(f"  Hallmarks with gaps: {report.hallmarks_with_gaps}")

    # Identify gaps
    gaps = identify_coverage_gaps(panel, database)
    if gaps:
        console.print(f"\n[bold yellow]Hallmarks with low coverage (<70%):[/bold yellow]")
        for gap in gaps[:5]:
            console.print(f"  - {gap['hallmark_id']}: {gap['coverage_rate']:.0%}")

    # Save if requested
    if output:
        save_validation_report(report, output)
        console.print(f"\n[green]Report saved to {output}[/green]")


if __name__ == "__main__":
    app()
