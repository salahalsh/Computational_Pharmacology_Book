# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: 10.7 Reporting and Publication > 10.7.2 Step 20: Data Deposition Requirements > 20.2 GEO Submission Workflow
# Source file: chapter_10_section_7_reporting_publication.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import pandas as pd

def generate_geo_metadata(sample_info, experiment_info):
    """
    Generate GEO-compliant metadata spreadsheet
    """
    metadata = []
    
    for idx, row in sample_info.iterrows():
        sample_name = f"{row['group']}_rep{row['replicate']}"
        
        metadata.append({
            'Sample name': sample_name,
            'Title': f"{experiment_info['title']} - {row['group']} rep{row['replicate']}",
            'Source name': row['tissue'],
            'Organism': experiment_info['organism'],
            'Characteristics: treatment': row['treatment'],
            'Characteristics: time point': f"{row['timepoint']}h",
            'Extract protocol': experiment_info['extraction'],
            'Data processing': experiment_info['processing'],
            'Platform': experiment_info['platform_id']
        })
    
    metadata_df = pd.DataFrame(metadata)
    metadata_df.to_excel('GEO_metadata.xlsx', index=False)
    
    print(f"✅ GEO Metadata: {len(metadata_df)} samples")
    return metadata_df
