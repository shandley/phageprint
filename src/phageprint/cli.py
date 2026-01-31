"""Command-line interface for phageprint.

Commands:
    databases: Fetch and explore phage protein databases
    hallmarks: Define and curate hallmark gene families
    diversity: Analyze sequence diversity
    design: Generate primers or probes
"""

import typer
from rich.console import Console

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
) -> None:
    """Download phage protein databases."""
    console.print(f"[yellow]TODO: Fetch {database} database[/yellow]")
    console.print("This will download and parse:")
    console.print("  - PHROGs: https://phrogs.lmge.uca.fr/")
    console.print("  - pVOGs: http://dmk-brain.ecn.uiowa.edu/pVOGs/")
    console.print("  - INPHARED: https://github.com/RyanCook94/inphared")


@databases_app.command("status")
def databases_status() -> None:
    """Show database versions and status."""
    console.print("[yellow]TODO: Show database status[/yellow]")


@databases_app.command("search")
def databases_search(
    query: str = typer.Argument(..., help="Search query"),
) -> None:
    """Search for gene families in databases."""
    console.print(f"[yellow]TODO: Search for '{query}'[/yellow]")


# --- Hallmarks commands ---
hallmarks_app = typer.Typer(help="Define and curate hallmark gene families")
app.add_typer(hallmarks_app, name="hallmarks")


@hallmarks_app.command("list")
def hallmarks_list() -> None:
    """List defined hallmark gene families."""
    console.print("[bold blue]Hallmark Gene Categories[/bold blue]")
    console.print()
    console.print("[cyan]Capsid proteins[/cyan]")
    console.print("  - MCP_HK97: Major capsid protein, HK97-fold (tailed phages)")
    console.print("  - MCP_Microviridae: VP1-like capsid (ssDNA phages)")
    console.print("  - MCP_crAss: crAss-like major capsid")
    console.print()
    console.print("[cyan]Terminases[/cyan]")
    console.print("  - TerL: Large terminase subunit (DNA packaging)")
    console.print()
    console.print("[cyan]Lysogeny markers[/cyan]")
    console.print("  - Int_Tyr: Tyrosine recombinase integrases")
    console.print("  - Int_Ser: Serine recombinase integrases")
    console.print()
    console.print("[cyan]Lysis genes[/cyan]")
    console.print("  - Holin: Membrane timing proteins")
    console.print("  - Endolysin: Peptidoglycan hydrolases")
    console.print()
    console.print("[cyan]Group-specific[/cyan]")
    console.print("  - crAss_RNAP: crAss-like RNA polymerase")
    console.print("  - Microviridae_gpA: Replication initiation")
    console.print("  - Inovirus_pI: Assembly ATPase")
    console.print()
    console.print("[dim]Use 'phageprint hallmarks info <name>' for details[/dim]")


@hallmarks_app.command("info")
def hallmarks_info(
    name: str = typer.Argument(..., help="Hallmark gene family name"),
) -> None:
    """Show details for a hallmark gene family."""
    console.print(f"[yellow]TODO: Show details for {name}[/yellow]")


# --- Diversity commands ---
diversity_app = typer.Typer(help="Analyze sequence diversity within gene families")
app.add_typer(diversity_app, name="diversity")


@diversity_app.command("analyze")
def diversity_analyze(
    family: str = typer.Argument(..., help="Gene family to analyze"),
) -> None:
    """Analyze sequence diversity for a gene family."""
    console.print(f"[yellow]TODO: Analyze diversity for {family}[/yellow]")
    console.print("This will:")
    console.print("  1. Fetch all sequences for the family")
    console.print("  2. Cluster at 70%, 80%, 90% identity")
    console.print("  3. Calculate conservation scores")
    console.print("  4. Identify conserved regions")


@diversity_app.command("report")
def diversity_report() -> None:
    """Generate full diversity report for all hallmark genes."""
    console.print("[yellow]TODO: Generate diversity report[/yellow]")


@diversity_app.command("feasibility")
def diversity_feasibility() -> None:
    """Assess primer vs probe feasibility for each gene family."""
    console.print("[yellow]TODO: Assess feasibility[/yellow]")
    console.print("This will determine for each family:")
    console.print("  - Can degenerate primers capture diversity?")
    console.print("  - How many probes would be needed?")
    console.print("  - Recommended approach (PCR vs probes)")


# --- Design commands ---
design_app = typer.Typer(help="Generate primers or probes for hallmark genes")
app.add_typer(design_app, name="design")


@design_app.command("primers")
def design_primers(
    output: str = typer.Option(
        "primers.fasta",
        "-o", "--output",
        help="Output file for primers",
    ),
) -> None:
    """Generate PCR primers for hallmark genes."""
    console.print("[yellow]TODO: Design primers[/yellow]")
    console.print(f"Output: {output}")


@design_app.command("probes")
def design_probes(
    output: str = typer.Option(
        "probes.tsv",
        "-o", "--output",
        help="Output file for probes",
    ),
) -> None:
    """Generate hybridization probes for hallmark genes.

    Uses probesmith for probe design if installed.
    """
    console.print("[yellow]TODO: Design probes[/yellow]")
    console.print(f"Output: {output}")
    console.print()
    console.print("This will use probesmith for probe design.")
    console.print("Install with: pip install probesmith")


@design_app.command("validate")
def design_validate(
    primers: str = typer.Argument(..., help="Primers or probes file"),
) -> None:
    """Validate primers/probes in silico."""
    console.print(f"[yellow]TODO: Validate {primers}[/yellow]")


if __name__ == "__main__":
    app()
