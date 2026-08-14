# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: 10.10.4 Open Science and FAIR Principles > Making Data FAIR > Step 4: Link GitHub to Zenodo
# Source file: chapter_10_section_10_reproducible_research.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

# Enable Zenodo integration on GitHub
# 1. Go to https://zenodo.org/account/settings/github/
# 2. Login with GitHub
# 3. Enable repository
# 4. Create GitHub release

git tag -a v1.0-published -m "Published version with DOI"
git push origin v1.0-published

# Zenodo automatically creates DOI for this release!
# DOI: 10.5281/zenodo.1234567
