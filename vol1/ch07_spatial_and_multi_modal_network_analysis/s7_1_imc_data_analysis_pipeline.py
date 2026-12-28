# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 7: Spatial and Multi-Modal Network Analysis
# Section: 7.1 Spatial Transcriptomics and Proteomics > 7.1.2 Imaging Mass Cytometry (IMC) > IMC Data Analysis Pipeline
# Source file: section_7_1_spatial_transcriptomics_proteomics.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import pandas as pd

def load_imc_data(tiff_path, panel_csv):
    """
    Load IMC data from multi-channel TIFF.
    
    Parameters
    ----------
    tiff_path : str
        Path to multi-channel TIFF (channels = antibodies)
    panel_csv : str
        CSV with columns: ['Channel', 'Target', 'Metal']
    
    Returns
    -------
    img : ndarray
        Image array (H × W × C)
    panel : DataFrame
        Panel information
    """
    from skimage import io
    
    # Load multi-channel image
    img = io.imread(tiff_path)
    
    # Load panel
    panel = pd.read_csv(panel_csv)
    
    print(f"Loaded IMC image: {img.shape[0]}×{img.shape[1]} pixels, {img.shape[2]} channels")
    print(f"Panel: {len(panel)} antibodies")
    print(panel[['Channel', 'Target', 'Metal']].head(10))
    
    return img, panel

def segment_cells_imc(img, nuclear_channel, membrane_channel):
    """
    Segment cells from nuclear and membrane markers.
    
    Parameters
    ----------
    img : ndarray
        Multi-channel image (H × W × C)
    nuclear_channel : int
        Channel index for nuclear marker (e.g., DNA1)
    membrane_channel : int
        Channel index for membrane marker (e.g., CD298)
    
    Returns
    -------
    masks : ndarray
        Cell segmentation mask (H × W), each cell has unique ID
    """
    from skimage.filters import threshold_otsu, gaussian
    from skimage.segmentation import watershed
    from skimage.morphology import remove_small_objects, binary_erosion, binary_dilation
    from skimage.measure import label
    from scipy import ndimage as ndi
    
    # Extract channels
    nuclear = img[:, :, nuclear_channel]
    membrane = img[:, :, membrane_channel]
    
    # Smooth
    nuclear_smooth = gaussian(nuclear, sigma=2)
    membrane_smooth = gaussian(membrane, sigma=1)
    
    # Threshold nuclear channel
    nuclear_thresh = threshold_otsu(nuclear_smooth)
    nuclear_mask = nuclear_smooth > nuclear_thresh
    nuclear_mask = remove_small_objects(nuclear_mask, min_size=50)
    
    # Label nuclei
    nuclear_labels = label(nuclear_mask)
    
    # Expand nuclei using watershed with membrane as boundaries
    membrane_thresh = threshold_otsu(membrane_smooth)
    membrane_edges = membrane_smooth > membrane_thresh
    
    # Distance transform from nuclei
    distance = ndi.distance_transform_edt(~nuclear_mask)
    
    # Watershed expansion
    masks = watershed(-distance, markers=nuclear_labels, mask=membrane_edges)
    
    print(f"Segmented {masks.max()} cells")
    
    return masks

def extract_single_cell_data(img, masks, panel):
    """
    Extract single-cell protein expression from segmented image.
    
    Parameters
    ----------
    img : ndarray
        Multi-channel image (H × W × C)
    masks : ndarray
        Cell segmentation mask (H × W)
    panel : DataFrame
        Panel information
    
    Returns
    -------
    sc_data : DataFrame
        Single-cell data: rows=cells, columns=proteins + spatial coordinates
    """
    from skimage.measure import regionprops_table
    
    # Get cell properties
    props = regionprops_table(masks, intensity_image=img,
                              properties=('label', 'centroid', 'area'))
    
    # Create DataFrame
    sc_data = pd.DataFrame(props)
    sc_data.rename(columns={'label': 'cell_id', 
                            'centroid-0': 'Y', 
                            'centroid-1': 'X',
                            'area': 'cell_area'}, inplace=True)
    
    # Extract mean intensity per channel per cell
    for i, row in panel.iterrows():
        channel_idx = row['Channel']
        target = row['Target']
        
        # Mean intensity for this channel
        intensities = []
        for cell_id in range(1, masks.max() + 1):
            cell_mask = masks == cell_id
            mean_intensity = img[:, :, channel_idx][cell_mask].mean()
            intensities.append(mean_intensity)
        
        sc_data[target] = intensities
    
    print(f"Extracted {len(sc_data)} cells × {len(panel)} proteins")
    print(f"Median proteins per cell: {sc_data[panel['Target']].median(axis=1).median():.1f}")
    
    return sc_data

# Simulated example
print("\n=== IMC Analysis Workflow ===")
print("(Code ready for actual IMC data)")
print("\nTypical workflow:")
print("1. img, panel = load_imc_data('image.tiff', 'panel.csv')")
print("2. masks = segment_cells_imc(img, nuclear_channel=0, membrane_channel=5)")
print("3. sc_data = extract_single_cell_data(img, masks, panel)")
print("\nOutputs single-cell dataframe: cell_id, X, Y, protein1, protein2, ...")
