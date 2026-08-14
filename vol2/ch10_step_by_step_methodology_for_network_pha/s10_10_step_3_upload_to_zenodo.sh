# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: 10.10.4 Open Science and FAIR Principles > Making Data FAIR > Step 3: Upload to Zenodo
# Source file: chapter_10_section_10_reproducible_research.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

# Install Zenodo client
pip install zenodo-cli

# Authenticate
zenodo-cli auth login

# Create deposit
zenodo-cli deposit create

# Upload files
zenodo-cli deposit upload \
    --id <deposit_id> \
    data/processed/berberine_targets.csv \
    results/network.graphml \
    results/pathway_enrichment.xlsx

# Upload metadata
zenodo-cli deposit metadata \
    --id <deposit_id> \
    --file metadata.json

# Publish (get DOI)
zenodo-cli deposit publish --id <deposit_id>

# Output: DOI: 10.5281/zenodo.1234567
