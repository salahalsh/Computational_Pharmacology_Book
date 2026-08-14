# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: 10.10.1 Version Control for Analysis Scripts > Tagging Releases
# Source file: chapter_10_section_10_reproducible_research.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

# Tag important versions
git tag -a v1.0-paper-submission -m "Version submitted to Nature Communications"
git push origin v1.0-paper-submission

# Tag after revisions
git tag -a v1.1-revision1 -m "After reviewer comments, round 1"
git push origin v1.1-revision1

# Tag final published version
git tag -a v1.2-published -m "Final published version, DOI: 10.1038/xxx"
git push origin v1.2-published

# List all tags
git tag -l
# Output:
# v1.0-paper-submission
# v1.1-revision1
# v1.2-published

# Checkout specific version
git checkout v1.0-paper-submission
# Now you're at exact code state when paper was submitted!
