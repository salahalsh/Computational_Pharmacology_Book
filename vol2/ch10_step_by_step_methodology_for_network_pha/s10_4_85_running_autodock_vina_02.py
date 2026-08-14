# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: 10.4 Phase 3: Molecular Validation > 10.4.1 Step 8: Molecular Docking > 8.5 Running AutoDock Vina
# Source file: chapter_10_section_4_phase3_validation.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import subprocess

def run_vina_docking(config_file='vina_config.txt', cpu=4):
    """
    Execute AutoDock Vina docking
    
    Parameters:
    -----------
    config_file : str
        Vina configuration file
    cpu : int
        Number of CPU cores to use
        
    Returns:
    --------
    str : Output from Vina
    """
    cmd = f"vina --config {config_file} --cpu {cpu}"
    
    print(f"🚀 Starting AutoDock Vina...")
    print(f"   Command: {cmd}")
    
    result = subprocess.run(cmd, shell=True, capture_output=True, text=True)
    
    if result.returncode == 0:
        print("✅ Docking completed successfully!")
        print("\n" + "="*50)
        print("RESULTS:")
        print("="*50)
        print(result.stdout)
        
        return result.stdout
    else:
        print("❌ Docking failed!")
        print(result.stderr)
        return None

# Run docking
output = run_vina_docking('vina_config.txt', cpu=4)
