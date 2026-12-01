from mddb_workflow.utils.auxiliar import save_json, load_json
from mddb_workflow.utils.constants import OUTPUT_APL_FILENAME, APL_ANALYSIS_VERSION
from mddb_workflow.tools.membrane_mapping import get_bilayers
from mddb_workflow.tools.get_reduced_trajectory import calculate_frame_step
from mddb_workflow.utils.type_hints import *
import numpy as np

# Protein atoms which take area from the lipids, one per residue (CA in all atom and BB in Martini) as lipids have one
# head atom each: with every protein atom, the protein would also take part of the area of the lipids around it
PROTEIN_SELECTION = 'protein and name CA BB'
# Protein atoms closer than this distance (Å) to any head atom of a leaflet take area in it
PROTEIN_CUTOFF = 10
# Grid points of the area per lipid maps along the box x and y
GRID_POINTS = 100


def area_per_lipid(
    membrane_map: dict,
    universe: 'Universe',
    output_directory: str,
    snapshots: int,
    frames_limit: int = 100,
):
    """Area per lipid analysis.

    The area of every lipid in every frame is the area of the cell of its head atom in the 2D Voronoi tessellation of
    its leaflet, like LiPyphilic's AreaPerLipid. Protein backbone atoms close to the head atoms of the leaflet are seeds
    of the tessellation too, so the area the protein occupies is not given to the lipids around it.
    The map of every leaflet has, at every grid point, the area of the lipid whose cell has the point averaged over the
    frames, and no value (-1) where protein cells have the point in half the frames or more. Grid points are at the same
    fractions of the box in every frame, so they follow the box when it changes size. The median and standard deviation
    are those of every lipid in every frame. Frames are those of the other membrane analyses (up to frames_limit).
    """
    bilayers = get_bilayers(membrane_map)
    if len(bilayers) == 0:
        print('-> No flat bilayers found, skipping area per lipid analysis')
        return
    if universe.dimensions is None:
        print('-> No box found, skipping area per lipid analysis')
        return
    # Leaflets are tessellated in the xy lattice of the box, so its c vector must be along z (e.g. hexagonal prisms)
    if not np.allclose(universe.dimensions[3:5], 90):
        print('-> The box is tilted out of the membrane plane, skipping area per lipid analysis')
        return
    # numba is only loaded when the analysis runs
    from mddb_workflow.analyses.area_per_lipid_kernel import tessellate_leaflet
    # Set the main output filepath
    output_analysis_filepath = f'{output_directory}/{OUTPUT_APL_FILENAME}'

    frame_step, frames_count = calculate_frame_step(snapshots, frames_limit)
    protein_atoms = universe.select_atoms(PROTEIN_SELECTION).indices
    # Head atoms of every leaflet in every bilayer, by leaflet name
    leaflets = {name: [np.array(bilayer['polar_atoms'][name], dtype=int) for bilayer in bilayers]
        for name in ('top', 'bot')}
    # Sums of the lipid areas and counts of lipid and protein cells at every grid point
    grid_shape = (GRID_POINTS, GRID_POINTS)
    area_sums = {name: np.zeros(grid_shape) for name in leaflets}
    lipid_counts = {name: np.zeros(grid_shape, dtype=int) for name in leaflets}
    protein_counts = {name: np.zeros(grid_shape, dtype=int) for name in leaflets}
    lipid_areas = []
    box_sizes = []
    print(f' Tessellating the leaflets in {frames_count} frames')
    for ts in universe.trajectory[0:snapshots:frame_step]:
        box = ts.triclinic_dimensions
        box_sizes.append((box[0, 0], box[1, 1]))
        protein_positions = ts.positions[protein_atoms]
        for name, bilayer_heads in leaflets.items():
            for heads in bilayer_heads:
                areas, grid, _ = tessellate_leaflet(ts.positions[heads], protein_positions, box,
                    PROTEIN_CUTOFF, GRID_POINTS)
                lipid_areas.append(areas)
                is_lipid = ~np.isnan(grid)
                area_sums[name][is_lipid] += grid[is_lipid]
                lipid_counts[name] += is_lipid
                protein_counts[name] += ~is_lipid
    grids = {}
    for name in leaflets:
        grid = np.full(grid_shape, -1.0)
        # Points in lipid cells more often than in protein cells
        is_lipid = lipid_counts[name] > protein_counts[name]
        grid[is_lipid] = area_sums[name][is_lipid] / lipid_counts[name][is_lipid]
        grids[name] = grid
    lipid_areas = np.concatenate(lipid_areas)
    box_x, box_y = np.mean(box_sizes, axis=0)
    fractions = (np.arange(GRID_POINTS) + 0.5) / GRID_POINTS
    # Save the data
    data = {'data': {
        'lower leaflet': grids['bot'].tolist(),
        'upper leaflet': grids['top'].tolist(),
        'grid_x': (fractions * box_x).tolist(),
        'grid_y': (fractions * box_y).tolist(),
        'median': float(np.median(lipid_areas)),
        'std': float(np.std(lipid_areas, ddof=1)),
        },
        'version': APL_ANALYSIS_VERSION,
    }
    save_json(data, output_analysis_filepath)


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
