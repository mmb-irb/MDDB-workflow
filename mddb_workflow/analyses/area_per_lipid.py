from biobb_mem.fatslim.fatslim_apl import fatslim_apl
from mddb_workflow.utils.auxiliar import save_json, load_json
from mddb_workflow.utils.constants import OUTPUT_APL_FILENAME, APL_ANALYSIS_VERSION
from mddb_workflow.tools.membrane_mapping import get_bilayers, get_bilayer_polar_atoms
from mddb_workflow.tools.get_reduced_trajectory import get_reduced_trajectory
from mddb_workflow.utils.type_hints import *
from scipy.interpolate import griddata
from contextlib import redirect_stdout
import pandas as pd
import numpy as np
import os
import warnings


def area_per_lipid(
    membrane_map: dict,
    structure_file: 'File',
    trajectory_file: 'File',
    universe: 'Universe',
    output_directory: str,
    snapshots: int,
    frames_limit: int = 100,
):
    """Area per lipid analysis."""
    bilayers = get_bilayers(membrane_map)
    if len(bilayers) == 0:
        print('-> No flat bilayers found, skipping area per lipid analysis')
        return
    if universe.select_atoms('protein').n_atoms == 0:
        print('-> Analysis not implemented yet without protein. Skipping area per lipid analysis')
        # TODO: shere should be APL without protein, but fatslim_apl is not working without a selection, so we skip it for now
        return
    # Set the main output filepath
    output_analysis_filepath = f'{output_directory}/{OUTPUT_APL_FILENAME}'

    head_sel = get_bilayer_polar_atoms(bilayers)
    head_sel_mda = 'index ' + " ".join(map(str, (head_sel)))
    # Run the analysis on the whole membrane
    prop = {
        'lipid_selection': head_sel_mda,
        'ignore_no_box': True,
        'disable_logs': True,
        'disable_sandbox': True,
    }
    apl_tmp = '.apl.csv'
    # FATSLiM analyses every frame of the trajectory, so it gets the reduced one
    reduced_trajectory_filepath, _, frames_count = get_reduced_trajectory(trajectory_file, snapshots, frames_limit)
    print(f' Running BioBB FATSLiM APL on {frames_count} frames')
    with redirect_stdout(None):
        fatslim_apl(input_top_path=structure_file.path,
                    input_traj_path=reduced_trajectory_filepath,
                    output_csv_path=apl_tmp,
                    properties=prop)
    grids, grid_x, grid_y, m, s = process_apl(apl_tmp)
    os.remove(apl_tmp)
    # Replace NaNs with -1 in the grids so the loader don't break
    grids = [np.nan_to_num(grid, nan=-1) for grid in grids]
    # Save the data
    data = {'data': {
        'lower leaflet': grids[0].tolist(),
        'upper leaflet': grids[1].tolist(),
        'grid_x': grid_x[:, 0].tolist(),
        'grid_y': grid_y[0, :].tolist(),
        'median': m,
        'std': s,
        },
        'version': APL_ANALYSIS_VERSION,
    }
    save_json(data, output_analysis_filepath)


def process_apl(output_csv_path, res=100j):
    """Go from the FATSLiM area of every lipid in every frame to the grid of each leaflet averaged over the frames.

    Also return the grid coordinates (Å) and the median and standard deviation of all the areas (Å²).
    """
    df = pd.read_csv(output_csv_path)
    # biobb_mem 5.3.1 and older read the structure coordinates only and write no frame column
    if 'frame' not in df:
        raise RuntimeError('The area per lipid analysis needs biobb_mem 5.4.0 or later')
    grids = []
    # Create separate plots for each leaflet
    df['Area per lipid'] *= 100  # Convert nm² to Å²
    df[['X coords', 'Y coords']] *= 10  # Convert nm to Å
    m = df['Area per lipid'].median()
    s = df['Area per lipid'].std()

    # Define common grid for both plots and every frame
    x_all = df['X coords']
    y_all = df['Y coords']
    grid_x, grid_y = np.mgrid[min(x_all):max(x_all):res,
                             min(y_all):max(y_all):res]
    for leaflet in ['lower leaflet', 'upper leaflet']:
        frame_grids = []
        for _, df_frame in df[df['leaflet'] == leaflet].groupby('frame'):
            points = df_frame[['X coords', 'Y coords']].to_numpy()
            values = df_frame['Area per lipid'].to_numpy()
            frame_grids.append(griddata(points, values, (grid_x, grid_y), method='cubic'))
        # Average every grid point over the frames, NaN where no frame has a value
        with warnings.catch_warnings():
            warnings.simplefilter('ignore', RuntimeWarning)
            grids.append(np.nanmean(frame_grids, axis=0))
    return grids, grid_x, grid_y, m, s


def plot_apl(output_analysis_filepath):
    """Plot the area per lipid for both leaflets."""
    import matplotlib.pyplot as plt
    data = load_json(output_analysis_filepath)
    grids = data['data']
    lower_leaflet = np.array(grids['lower leaflet'])
    upper_leaflet = np.array(grids['upper leaflet'])
    grid_x = np.array(grids['grid_x'])
    grid_y = np.array(grids['grid_y'])

    fig, axs = plt.subplots(1, 2, figsize=(12, 6))
    c1 = axs[0].contourf(grid_x, grid_y, lower_leaflet.T, cmap='viridis')
    axs[0].set_title('Lower Leaflet')
    axs[0].set_xlabel('X (Å)')
    axs[0].set_ylabel('Y (Å)')
    fig.colorbar(c1, ax=axs[0])

    c2 = axs[1].contourf(grid_x, grid_y, upper_leaflet.T, cmap='viridis')
    axs[1].set_title('Upper Leaflet')
    axs[1].set_xlabel('X (Å)')
    axs[1].set_ylabel('Y (Å)')
    fig.colorbar(c2, ax=axs[1])

    plt.tight_layout()
    plt.show()
