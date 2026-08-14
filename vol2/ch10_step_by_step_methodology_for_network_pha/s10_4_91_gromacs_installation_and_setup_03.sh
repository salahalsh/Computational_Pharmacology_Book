# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: 10.4 Phase 3: Molecular Validation > 10.4.2 Step 9: Molecular Dynamics (MD) Simulations > 9.1 GROMACS Installation and Setup
# Source file: chapter_10_section_4_phase3_validation.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

# Download from: http://www.gromacs.org/Downloads

# Install dependencies
sudo apt-get install cmake build-essential libfftw3-dev

# Compile
wget http://ftp.gromacs.org/gromacs/gromacs-2023.tar.gz
tar xfz gromacs-2023.tar.gz
cd gromacs-2023
mkdir build
cd build
cmake .. -DGMX_BUILD_OWN_FFTW=ON -DREGRESSIONTEST_DOWNLOAD=ON
make -j4
sudo make install

# Source GROMACS
source /usr/local/gromacs/bin/GMXRC
