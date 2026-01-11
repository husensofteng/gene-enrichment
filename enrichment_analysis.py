#!/usr/bin/env python3
"""
Standalone enrichment analysis script for GO and KEGG enrichment.

This script performs functional enrichment analysis on a list of target genes
using a background gene set. It generates GO (Biological Process, Cellular Component,
Molecular Function) and KEGG pathway enrichment results with visualizations.

Usage:
    python enrichment_analysis.py --target_genes genes.txt --background_genes background.txt --output_dir results/
"""

import os
import argparse
from typing import List, Dict
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import gprofiler
from openpyxl import Workbook
from openpyxl.utils.dataframe import dataframe_to_rows


# ============================================================================
# CONSTANTS
# ============================================================================

DEFAULT_ORGANISM = "hsapiens" # default for human
DEFAULT_FDR_THRESHOLD = 0.05
DEFAULT_TOP_N = 20
DEFAULT_MAX_CIRCLE_SIZE = 300  # Maximum size for circles in plots


# ============================================================================
# UTILITY FUNCTIONS
# ============================================================================

def load_genes_from_file(filepath: str) -> List[str]:
    """
    Load gene IDs from a file (one per line or comma-separated).
    
    Args:
        filepath: Path to file containing gene IDs
        
    Returns:
        List of gene IDs (strings)
    """
    genes = []
    with open(filepath, 'r') as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith('#'):
                continue
            # Handle comma-separated or space-separated
            if ',' in line:
                genes.extend([g.strip() for g in line.split(',') if g.strip()])
            elif ' ' in line:
                genes.extend([g.strip() for g in line.split() if g.strip()])
            else:
                genes.append(line)
    return [g for g in genes if g]  # Remove empty strings


def bh_fdr(pvals: np.ndarray) -> np.ndarray:
    """
    Benjamini-Hochberg FDR adjustment.
    
    Args:
        pvals: Array of p-values
        
    Returns:
        Array of FDR-adjusted p-values
    """
    pvals = np.asarray(pvals, dtype=float)
    n = pvals.size
    if n == 0:
        return pvals
    
    order = np.argsort(pvals)
    ranked = np.empty(n, dtype=float)
    prev = 1.0
    
    for i in range(n - 1, -1, -1):
        idx = order[i]
        rank = i + 1
        val = (pvals[idx] * n) / rank
        prev = min(prev, val)
        ranked[idx] = min(prev, 1.0)
    
    return ranked


# ============================================================================
# ENRICHMENT ANALYSIS FUNCTIONS
# ============================================================================

def run_go_enrichment(
    target_genes: List[str],
    background_genes: List[str],
    organism: str = DEFAULT_ORGANISM,
    fdr_threshold: float = DEFAULT_FDR_THRESHOLD
) -> Dict[str, pd.DataFrame]:
    """
    Run GO enrichment analysis for BP, CC, and MF.
    
    Args:
        target_genes: List of target gene IDs
        background_genes: List of background gene IDs
        organism: Organism code
        fdr_threshold: FDR threshold for filtering results
        
    Returns:
        Dictionary with keys 'BP', 'CC', 'MF' containing DataFrames
    """
    target_genes = [str(g) for g in target_genes]
    background_genes = [str(g) for g in background_genes]
    
    # Filter target genes to those in background
    target_genes = [g for g in target_genes if g in background_genes]
    
    if len(target_genes) == 0:
        print("Warning: No target genes found in background set.")
        return {'BP': pd.DataFrame(), 'CC': pd.DataFrame(), 'MF': pd.DataFrame()}
    
    print(f"Running GO enrichment with {len(target_genes)} target genes "
          f"and {len(background_genes)} background genes...")
    
    results = {}
    
    for ontology in ['BP', 'CC', 'MF']:
        try:
            gp_instance = gprofiler.GProfiler(return_dataframe=True)
            
            result = gp_instance.profile(
                query=target_genes,
                organism=organism,
                sources=[f"GO:{ontology}"],
                background=background_genes,
                significance_threshold_method="fdr",
                user_threshold=fdr_threshold,
                all_results=False,
            )
            
            if result is None or result.empty:
                print(f"No GO:{ontology} enrichment results found.")
                results[ontology] = pd.DataFrame()
                continue
            
            df = result.copy()
            
            # Rename columns for consistency
            column_mapping = {
                'native': 'go_id',
                'name': 'name',
                'p_value': 'pval',
                'intersection_size': 'study_hits',
                'term_size': 'pop_hits',
            }
            
            for old_col, new_col in column_mapping.items():
                if old_col in df.columns:
                    df = df.rename(columns={old_col: new_col})
            
            # Calculate FDR if not present
            if 'pval' in df.columns:
                df['fdr_bh'] = bh_fdr(df['pval'].values)
            elif 'p_value' in df.columns:
                df['fdr_bh'] = bh_fdr(df['p_value'].values)
                df['pval'] = df['p_value']
            
            # Add metadata
            df['query_size'] = len(target_genes)
            df['effective_domain_size'] = len(background_genes)
            df['namespace'] = ontology
            
            # Select and reorder columns
            cols = ['go_id', 'name', 'pval', 'fdr_bh', 'study_hits', 'pop_hits', 
                   'namespace', 'query_size', 'effective_domain_size']
            df = df[[c for c in cols if c in df.columns]].copy()
            
            # Filter by FDR threshold
            if 'fdr_bh' in df.columns:
                df = df[df['fdr_bh'] < fdr_threshold].copy()
            
            df = df.sort_values('fdr_bh', ascending=True)
            results[ontology] = df
            
            print(f"GO:{ontology}: Found {len(df)} enriched terms (FDR < {fdr_threshold})")
            
        except Exception as e:
            print(f"Error in GO:{ontology} enrichment: {e}")
            results[ontology] = pd.DataFrame()
    
    return results


def run_kegg_enrichment(
    target_genes: List[str],
    background_genes: List[str],
    organism: str = DEFAULT_ORGANISM,
    fdr_threshold: float = DEFAULT_FDR_THRESHOLD
) -> pd.DataFrame:
    """
    Run KEGG pathway enrichment analysis.
    
    Args:
        target_genes: List of target gene IDs
        background_genes: List of background gene IDs
        organism: Organism code
        fdr_threshold: FDR threshold for filtering results
        
    Returns:
        DataFrame with KEGG enrichment results
    """
    target_genes = [str(g) for g in target_genes]
    background_genes = [str(g) for g in background_genes]
    
    # Filter target genes to those in background
    target_genes = [g for g in target_genes if g in background_genes]
    
    if len(target_genes) == 0:
        print("Warning: No target genes found in background set.")
        return pd.DataFrame()
    
    print(f"Running KEGG enrichment with {len(target_genes)} target genes "
          f"and {len(background_genes)} background genes...")
    
    try:
        gp_instance = gprofiler.GProfiler(return_dataframe=True)
        
        result = gp_instance.profile(
            query=target_genes,
            organism=organism,
            sources=["KEGG"],
            background=background_genes,
            significance_threshold_method="fdr",
            user_threshold=fdr_threshold,
            all_results=False,
        )
        
        if result is None or result.empty:
            print("No KEGG enrichment results found.")
            return pd.DataFrame()
        
        df = result.copy()
        
        # Rename columns for consistency
        column_mapping = {
            'native': 'kegg_id',
            'name': 'name',
            'p_value': 'pval',
            'intersection_size': 'study_hits',
            'term_size': 'pop_hits',
        }
        
        for old_col, new_col in column_mapping.items():
            if old_col in df.columns:
                df = df.rename(columns={old_col: new_col})
        
        # Calculate FDR if not present
        if 'pval' in df.columns:
            df['fdr_bh'] = bh_fdr(df['pval'].values)
        elif 'p_value' in df.columns:
            df['fdr_bh'] = bh_fdr(df['p_value'].values)
            df['pval'] = df['p_value']
        
        # Add metadata
        df['query_size'] = len(target_genes)
        df['effective_domain_size'] = len(background_genes)
        
        # Select and reorder columns
        cols = ['kegg_id', 'name', 'pval', 'fdr_bh', 'study_hits', 'pop_hits',
               'query_size', 'effective_domain_size']
        df = df[[c for c in cols if c in df.columns]].copy()
        
        # Filter by FDR threshold
        if 'fdr_bh' in df.columns:
            df = df[df['fdr_bh'] < fdr_threshold].copy()
        
        df = df.sort_values('fdr_bh', ascending=True)
        
        print(f"KEGG: Found {len(df)} enriched pathways (FDR < {fdr_threshold})")
        
        return df
        
    except Exception as e:
        print(f"Error in KEGG enrichment: {e}")
        return pd.DataFrame()


# ============================================================================
# VISUALIZATION FUNCTIONS
# ============================================================================

def create_dotplot(
    df: pd.DataFrame,
    id_col: str,
    name_col: str,
    title: str,
    output_path: str,
    top_n: int = DEFAULT_TOP_N,
    fdr_col: str = 'fdr_bh',
    max_size: float = DEFAULT_MAX_CIRCLE_SIZE
) -> None:
    """
    Create a dotplot for enrichment results (similar to clusterProfiler dotplot).
    
    Args:
        df: DataFrame with enrichment results
        id_col: Column name for term ID
        name_col: Column name for term name
        title: Plot title
        output_path: Output file path
        top_n: Number of top terms to plot
        fdr_col: Column name for FDR values
    """
    # Set font type to ensure text is saved as text in SVG (not converted to paths)
    # This makes text editable in SVG editors
    plt.rcParams['svg.fonttype'] = 'none'
    plt.rcParams['pdf.fonttype'] = 42
    
    if df.empty:
        fig, ax = plt.subplots(figsize=(8, 4))
        ax.axis("off")
        ax.text(0.5, 0.5, "No enrichment results", ha="center", va="center", fontsize=12)
        # Save both PDF and SVG
        fig.savefig(output_path, bbox_inches="tight", dpi=300)
        svg_path = output_path.replace('.pdf', '.svg')
        # Save SVG with editable text - text is saved as text elements, not paths
        fig.savefig(svg_path, bbox_inches="tight", format='svg', metadata={'Creator': None})
        plt.close(fig)
        return
    
    # Select top N terms
    plot_df = df.head(top_n).copy()
    
    # Calculate GeneRatio (study_hits / query_size)
    if 'study_hits' in plot_df.columns and 'query_size' in plot_df.columns:
        plot_df['GeneRatio'] = plot_df['study_hits'].astype(float) / plot_df['query_size'].astype(float)
    else:
        plot_df['GeneRatio'] = 0.0
    
    # Truncate long names
    plot_df['name_short'] = plot_df[name_col].astype(str).apply(
        lambda x: x[:50] + '...' if len(x) > 50 else x
    )
    
    # Sort by FDR (ascending) for display
    plot_df = plot_df.sort_values(fdr_col, ascending=True).reset_index(drop=True)
    
    # Create figure
    fig, ax = plt.subplots(figsize=(10, max(6, len(plot_df) * 0.4)))
    
    # Calculate sizes with square root scaling and maximum limit
    if 'study_hits' in plot_df.columns:
        sizes_raw = plot_df['study_hits'].astype(float).values
        # Use square root scaling to reduce impact of large values
        sizes_scaled = np.sqrt(sizes_raw)
        # Normalize to max_size range (min 20, max max_size)
        if sizes_scaled.max() > 0:
            sizes = 20 + (sizes_scaled / sizes_scaled.max()) * (max_size - 20)
        else:
            sizes = np.full(len(sizes_raw), 20)
    else:
        sizes = np.full(len(plot_df), 50)
    
    # Create scatter plot
    scatter = ax.scatter(
        plot_df['GeneRatio'],
        range(len(plot_df)),
        s=sizes,  # Size by number of hits (scaled)
        c=-np.log10(plot_df[fdr_col].astype(float) + 1e-300),  # Color by -log10(FDR)
        cmap='Reds',
        alpha=0.7,
        edgecolors='black',
        linewidth=0.5
    )
    
    # Set y-axis
    ax.set_yticks(range(len(plot_df)))
    ax.set_yticklabels(plot_df['name_short'].tolist(), fontsize=9)
    ax.invert_yaxis()
    ax.set_ylabel("", fontsize=10)
    
    # Set x-axis
    ax.set_xlabel("Gene Ratio", fontsize=11)
    ax.set_title(title, fontsize=12, pad=15)
    
    # Colorbar
    cbar = plt.colorbar(scatter, ax=ax, label="-log10(FDR)", shrink=0.6, pad=0.02)
    
    # Add size legend
    if 'study_hits' in plot_df.columns:
        unique_hits = sorted(plot_df['study_hits'].unique())
        if len(unique_hits) >= 3:
            legend_hits = [unique_hits[0], unique_hits[len(unique_hits)//2], unique_hits[-1]]
        else:
            legend_hits = unique_hits
        
        size_handles = []
        legend_labels = []
        # Use same scaling as main plot
        sizes_raw_legend = np.array([float(v) for v in legend_hits])
        sizes_scaled_legend = np.sqrt(sizes_raw_legend)
        if sizes_scaled_legend.max() > 0:
            sizes_legend = 20 + (sizes_scaled_legend / sizes_scaled_legend.max()) * (max_size - 20)
        else:
            sizes_legend = np.full(len(sizes_raw_legend), 20)
        
        for i, val in enumerate(reversed(legend_hits)):
            ss = sizes_legend[len(legend_hits) - 1 - i]
            size_handles.append(
                plt.scatter([], [], s=ss, color='gray', edgecolor='black', 
                           linewidth=0.5, alpha=0.7)
            )
            legend_labels.append(f"{int(val)}")
        
        if size_handles:
            leg = ax.legend(
                size_handles, legend_labels, title="Gene Count",
                bbox_to_anchor=(1.05, 1.0), loc="upper left", frameon=True,
                fontsize=9, title_fontsize=10, labelspacing=1.2
            )
            for handle in leg.legend_handles:
                handle.set_sizes([handle.get_sizes()[0]])
    
    plt.tight_layout()
    # Save both PDF and SVG
    fig.savefig(output_path, bbox_inches="tight", dpi=300)
    svg_path = output_path.replace('.pdf', '.svg')
    # Save SVG with editable text - text is saved as text elements, not paths
    fig.savefig(svg_path, bbox_inches="tight", format='svg', metadata={'Creator': None})
    plt.close(fig)


def create_bubble_plot(
    df: pd.DataFrame,
    id_col: str,
    name_col: str,
    title: str,
    output_path: str,
    top_n: int = DEFAULT_TOP_N,
    fdr_col: str = 'fdr_bh',
    max_size: float = DEFAULT_MAX_CIRCLE_SIZE
) -> None:
    """
    Create a bubble plot for enrichment results (alternative visualization).
    
    Args:
        df: DataFrame with enrichment results
        id_col: Column name for term ID
        name_col: Column name for term name
        title: Plot title
        output_path: Output file path
        top_n: Number of top terms to plot
        fdr_col: Column name for FDR values
    """
    # Set font type to ensure text is saved as text in SVG (not converted to paths)
    plt.rcParams['svg.fonttype'] = 'none'
    plt.rcParams['pdf.fonttype'] = 42
    
    if df.empty:
        fig, ax = plt.subplots(figsize=(8, 4))
        ax.axis("off")
        ax.text(0.5, 0.5, "No enrichment results", ha="center", va="center", fontsize=12)
        # Save both PDF and SVG
        fig.savefig(output_path, bbox_inches="tight", dpi=300)
        svg_path = output_path.replace('.pdf', '.svg')
        # Save SVG with editable text - text is saved as text elements, not paths
        fig.savefig(svg_path, bbox_inches="tight", format='svg', metadata={'Creator': None})
        plt.close(fig)
        return
    
    # Select top N terms
    plot_df = df.head(top_n).copy()
    
    # Calculate fold enrichment
    if 'study_hits' in plot_df.columns and 'pop_hits' in plot_df.columns:
        if 'query_size' in plot_df.columns and 'effective_domain_size' in plot_df.columns:
            plot_df['fold_enrichment'] = (
                plot_df['study_hits'].astype(float) * plot_df['effective_domain_size'].astype(float)
            ) / (
                plot_df['pop_hits'].astype(float) * plot_df['query_size'].astype(float)
            )
        else:
            plot_df['fold_enrichment'] = (
                plot_df['study_hits'].astype(float) / plot_df['pop_hits'].astype(float)
            )
    else:
        plot_df['fold_enrichment'] = 1.0
    
    # Truncate long names
    plot_df['name_short'] = plot_df[name_col].astype(str).apply(
        lambda x: x[:50] + '...' if len(x) > 50 else x
    )
    
    # Sort by FDR (ascending) for display
    plot_df = plot_df.sort_values(fdr_col, ascending=True).reset_index(drop=True)
    
    # Create figure
    fig, ax = plt.subplots(figsize=(10, max(6, len(plot_df) * 0.4)))
    
    # Prepare data
    y_pos = np.arange(len(plot_df))
    x_vals = plot_df['fold_enrichment'].astype(float).values
    sizes_raw = plot_df['study_hits'].astype(float).values if 'study_hits' in plot_df.columns else np.ones(len(plot_df))
    colors = -np.log10(plot_df[fdr_col].astype(float).values + 1e-300)
    
    # Scale bubble sizes with square root scaling and maximum limit
    sizes_scaled = np.sqrt(sizes_raw)
    if sizes_scaled.max() > 0:
        s = 20 + (sizes_scaled / sizes_scaled.max()) * (max_size - 20)
    else:
        s = np.full(len(sizes_raw), 20)
    
    # Create scatter plot
    scatter = ax.scatter(
        x_vals, y_pos, s=s, c=colors, cmap="RdBu_r", alpha=0.6,
        edgecolor="gray", linewidth=0.5
    )
    
    # Set y-axis
    ax.set_yticks(y_pos)
    ax.set_yticklabels(plot_df['name_short'].tolist(), fontsize=9)
    ax.set_ylabel("", fontsize=10)
    ax.invert_yaxis()
    
    # Set x-axis
    ax.set_xlabel("Fold Enrichment", fontsize=11)
    ax.set_title(title, fontsize=12, pad=15)
    
    # Colorbar
    cbar = plt.colorbar(scatter, ax=ax, label="-log10(FDR)", shrink=0.6, pad=0.02)
    cbar.ax.invert_yaxis()
    
    # Size legend
    if len(sizes_raw) > 0:
        uniq_sizes = sorted(set(sizes_raw))
        if len(uniq_sizes) >= 3:
            legend_sizes = [uniq_sizes[0], uniq_sizes[len(uniq_sizes)//2], uniq_sizes[-1]]
        else:
            legend_sizes = uniq_sizes
        
        size_handles = []
        legend_labels = []
        # Use same scaling as main plot
        sizes_raw_legend = np.array([float(v) for v in legend_sizes])
        sizes_scaled_legend = np.sqrt(sizes_raw_legend)
        if sizes_scaled_legend.max() > 0:
            sizes_legend = 20 + (sizes_scaled_legend / sizes_scaled_legend.max()) * (max_size - 20)
        else:
            sizes_legend = np.full(len(sizes_raw_legend), 20)
        
        for i, val in enumerate(reversed(legend_sizes)):
            ss = sizes_legend[len(legend_sizes) - 1 - i]
            size_handles.append(
                plt.scatter([], [], s=ss, color="gray", edgecolor="black", 
                           linewidth=0.5, alpha=0.6)
            )
            legend_labels.append(f"{int(val)}")
        
        if size_handles:
            leg = ax.legend(
                size_handles, legend_labels, title="Gene Count",
                bbox_to_anchor=(1.05, 1.0), loc="upper left", frameon=True,
                fontsize=9, title_fontsize=10, labelspacing=1.2
            )
            for handle in leg.legend_handles:
                handle.set_sizes([handle.get_sizes()[0]])
    
    plt.tight_layout()
    # Save both PDF and SVG
    fig.savefig(output_path, bbox_inches="tight", dpi=300)
    svg_path = output_path.replace('.pdf', '.svg')
    # Save SVG with editable text - text is saved as text elements, not paths
    fig.savefig(svg_path, bbox_inches="tight", format='svg', metadata={'Creator': None})
    plt.close(fig)


# ============================================================================
# OUTPUT FUNCTIONS
# ============================================================================

def save_results_to_excel(
    go_results: Dict[str, pd.DataFrame],
    kegg_results: pd.DataFrame,
    output_path: str
) -> None:
    """
    Save enrichment results to an Excel file with multiple sheets.
    
    Args:
        go_results: Dictionary with GO results (keys: 'BP', 'CC', 'MF')
        kegg_results: DataFrame with KEGG results
        output_path: Path to output Excel file
    """
    wb = Workbook()
    wb.remove(wb.active)  # Remove default sheet
    
    # Add GO sheets
    for ontology in ['BP', 'CC', 'MF']:
        if ontology in go_results and not go_results[ontology].empty:
            ws = wb.create_sheet(title=f"GO_{ontology}")
            for r in dataframe_to_rows(go_results[ontology], index=False, header=True):
                ws.append(r)
    
    # Add KEGG sheet
    if not kegg_results.empty:
        ws = wb.create_sheet(title="KEGG")
        for r in dataframe_to_rows(kegg_results, index=False, header=True):
            ws.append(r)
    
    # If no results, create an empty sheet with a message
    if len(wb.worksheets) == 0:
        ws = wb.create_sheet(title="No_Results")
        ws.append(["No enrichment results found."])
    
    wb.save(output_path)
    print(f"Results saved to {output_path}")


# ============================================================================
# MAIN FUNCTION
# ============================================================================

def main():
    """Main function to run enrichment analysis."""
    parser = argparse.ArgumentParser(
        description="Run GO and KEGG enrichment analysis on target genes",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  # Using gene list files
  python enrichment_analysis.py --target_genes target.txt --background_genes background.txt --output_dir results/ --organism hsapiens
    """
    )
    
    parser.add_argument(
        '--target_genes',
        type=str,
        required=True,
        help='Path to file with target gene IDs (one per line) or comma-separated gene list'
    )
    parser.add_argument(
        '--background_genes',
        type=str,
        required=True,
        help='Path to file with background gene IDs (one per line) or comma-separated gene list'
    )
    parser.add_argument(
        '--output_dir',
        type=str,
        default='enrichment_results',
        help='Output directory for results (default: enrichment_results)'
    )
    parser.add_argument(
        '--organism',
        type=str,
        default=DEFAULT_ORGANISM,
        help=f'Organism code for gprofiler (default: {DEFAULT_ORGANISM})'
    )
    parser.add_argument(
        '--fdr_threshold',
        type=float,
        default=DEFAULT_FDR_THRESHOLD,
        help=f'FDR threshold for filtering results (default: {DEFAULT_FDR_THRESHOLD})'
    )
    parser.add_argument(
        '--top_n',
        type=int,
        default=DEFAULT_TOP_N,
        help=f'Number of top terms to plot (default: {DEFAULT_TOP_N})'
    )
    parser.add_argument(
        '--plot_type',
        type=str,
        choices=['dotplot', 'bubble', 'both'],
        default='both',
        help='Type of plot to generate: dotplot, bubble, or both (default: both)'
    )
    parser.add_argument(
        '--prefix',
        type=str,
        default='enrichment',
        help='Prefix for output files (default: enrichment)'
    )
    parser.add_argument(
        '--max_circle_size',
        type=float,
        default=DEFAULT_MAX_CIRCLE_SIZE,
        help=f'Maximum size for circles in plots (default: {DEFAULT_MAX_CIRCLE_SIZE})'
    )
    
    args = parser.parse_args()
    
    # Create output directory
    os.makedirs(args.output_dir, exist_ok=True)
    
    # Load gene lists
    print("Loading gene lists...")
    
    # Check if target_genes is a file or a comma-separated list
    if os.path.isfile(args.target_genes):
        target_genes = load_genes_from_file(args.target_genes)
    else:
        # Assume comma-separated list
        target_genes = [g.strip() for g in args.target_genes.split(',') if g.strip()]
    
    # Check if background_genes is a file or a comma-separated list
    if os.path.isfile(args.background_genes):
        background_genes = load_genes_from_file(args.background_genes)
    else:
        # Assume comma-separated list
        background_genes = [g.strip() for g in args.background_genes.split(',') if g.strip()]
    
    print(f"Loaded {len(target_genes)} target genes and {len(background_genes)} background genes")
    
    # Run GO enrichment
    go_results = run_go_enrichment(
        target_genes,
        background_genes,
        organism=args.organism,
        fdr_threshold=args.fdr_threshold
    )
    
    # Run KEGG enrichment
    kegg_results = run_kegg_enrichment(
        target_genes,
        background_genes,
        organism=args.organism,
        fdr_threshold=args.fdr_threshold
    )
    
    # Save results to Excel
    excel_path = os.path.join(args.output_dir, f"{args.prefix}_results.xlsx")
    save_results_to_excel(go_results, kegg_results, excel_path)
    
    # Create plots
    print("\nGenerating plots...")
    
    # GO plots
    for ontology in ['BP', 'CC', 'MF']:
        if ontology in go_results and not go_results[ontology].empty:
            title = f"GO {ontology} Enrichment"
            
            if args.plot_type in ['dotplot', 'both']:
                dotplot_path = os.path.join(
                    args.output_dir, 
                    f"{args.prefix}_GO_{ontology}_dotplot.pdf"
                )
                create_dotplot(
                    go_results[ontology],
                    'go_id',
                    'name',
                    title,
                    dotplot_path,
                    top_n=args.top_n,
                    max_size=args.max_circle_size
                )
                svg_path = dotplot_path.replace('.pdf', '.svg')
                print(f"Created dotplot: {dotplot_path} and {svg_path}")
            
            if args.plot_type in ['bubble', 'both']:
                bubble_path = os.path.join(
                    args.output_dir,
                    f"{args.prefix}_GO_{ontology}_bubble.pdf"
                )
                create_bubble_plot(
                    go_results[ontology],
                    'go_id',
                    'name',
                    title,
                    bubble_path,
                    top_n=args.top_n,
                    max_size=args.max_circle_size
                )
                svg_path = bubble_path.replace('.pdf', '.svg')
                print(f"Created bubble plot: {bubble_path} and {svg_path}")
    
    # KEGG plots
    if not kegg_results.empty:
        title = "KEGG Pathway Enrichment"
        
        if args.plot_type in ['dotplot', 'both']:
            dotplot_path = os.path.join(
                args.output_dir,
                f"{args.prefix}_KEGG_dotplot.pdf"
            )
            create_dotplot(
                kegg_results,
                'kegg_id',
                'name',
                title,
                dotplot_path,
                top_n=args.top_n,
                max_size=args.max_circle_size
            )
            svg_path = dotplot_path.replace('.pdf', '.svg')
            print(f"Created dotplot: {dotplot_path} and {svg_path}")
        
        if args.plot_type in ['bubble', 'both']:
            bubble_path = os.path.join(
                args.output_dir,
                f"{args.prefix}_KEGG_bubble.pdf"
            )
            create_bubble_plot(
                kegg_results,
                'kegg_id',
                'name',
                title,
                bubble_path,
                top_n=args.top_n,
                max_size=args.max_circle_size
            )
            svg_path = bubble_path.replace('.pdf', '.svg')
            print(f"Created bubble plot: {bubble_path} and {svg_path}")
    
    print(f"\nEnrichment analysis complete! Results saved to {args.output_dir}")


if __name__ == "__main__":
    main()

