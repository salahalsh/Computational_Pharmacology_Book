# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 6: Network Analysis Techniques
# Section: 6.5 Network Visualization and Interpretation > 6.5.4 Publication-Quality Network Figures > Exporting for Publication
# Source file: section_6_5_network_visualization_interpretation.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

def export_publication_figure(fig, filename='network_figure'):
    """
    Export figure in multiple formats for publication.
    """
    # Vector formats (preferred for journals)
    fig.savefig(f'{filename}.pdf', dpi=300, bbox_inches='tight', format='pdf')
    fig.savefig(f'{filename}.svg', dpi=300, bbox_inches='tight', format='svg')
    
    # Raster format (for presentations, online)
    fig.savefig(f'{filename}.png', dpi=300, bbox_inches='tight', format='png')
    
    print(f"✓ Saved: {filename}.pdf (vector, journal submission)")
    print(f"✓ Saved: {filename}.svg (vector, editable)")
    print(f"✓ Saved: {filename}.png (raster, presentations)")

# Example export (commented to prevent file creation in this demo)
# export_publication_figure(fig, 'network_figure')
