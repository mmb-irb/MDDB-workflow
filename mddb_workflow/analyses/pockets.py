# Pockets analysis
#
# The pockets analysis is carried by the 'Fpocket' software. Fpocket is a fast open source protein
# pocket (cavity) detection algorithm based on Voronoi tessellation.
#
# The analysis is performed over 100 frames selected along the trajectory. First of all, an 'MDpocket'
# analysis is run over these frames thus generating an output grid file. This grid contains a measure
# of frequency of how many times the pocket was open during the trajectory. The most stable and wide
# pockets are selected from this grid and then analyzed again with MDpocket along the trajectory. This
# second run returns, for every frame, the alpha spheres (Voronoi vertices) found in the pocket and the
# atoms around it, from which we get the pocket volume in every frame.
#
# MDpocket can only follow one pocket per run and every run repeats the whole pocket search in every
# frame, so all selected pockets are followed together in a single run and then split among pockets
# with the same rules MDpocket uses. Frames of this run are split in chunks analyzed in parallel.
#
# Vincent Le Guilloux, Peter Schmidtke and Pierre Tuffery, “Fpocket: An open source platform for ligand
# pocket detection”, BMC Bioinformatics 2009, 10:168
#
# Peter Schmidtke & Xavier Barril “Understanding and predicting druggability. A high-throughput method
# for detection of drug binding sites.”, J Med Chem, 2010, 53(15):5858-67
#
# Peter Schmldtke, Axel Bidon-Chanal, Javier Luque, Xavier Barril, “MDpocket: open-source cavity detection
# and characterization on molecular dynamics trajectories.”, Bioinformatics. 2011 Dec 1;27(23):3276-85

from os.path import exists, getsize, split, join
from os import remove, chdir, getcwd
import re
from glob import glob
from concurrent.futures import ThreadPoolExecutor

from subprocess import run, PIPE

import numpy as np
from scipy.spatial import cKDTree

from mddb_workflow.tools.get_reduced_trajectory import get_reduced_trajectory
from mddb_workflow.utils.auxiliar import warn, ToolError, save_json, get_available_cpus, get_available_memory
from mddb_workflow.utils.file import File
from mddb_workflow.utils.gmx_spells import copy_xtc_frames, count_complete_xtc_frames
from mddb_workflow.utils.constants import GREY_HEADER, COLOR_END
from mddb_workflow.utils.constants import OUTPUT_POCKETS_FILENAME, OUTPUT_POCKET_STRUCTURES_PREFIX
from mddb_workflow.utils.constants import POCKETS_ANALYSIS_VERSION
from mddb_workflow.utils.type_hints import *

# Mdpocket can not read mmCIF so we give it a PDB
# Note that pocket atoms are read by their number so chains do not matter
MDPOCKET_STRUCTURE_FILENAME = '.mdpocket_structure.pdb'

# Set some known error logs to check if we are having them
KNOWN_MDPOCKET_ERRORS = set([
    'Error in creating clustering tree, return NULL pointer...breaking up'
])

# Pdb file with the grid points of all selected pockets together, followed by mdpocket in a single run
# Mdpocket outputs of this run start with the same prefix
UNION_POCKET_PREFIX = 'union'
UNION_POCKET_FILENAME = f'{UNION_POCKET_PREFIX}_pocket.pdb'

# Peak memory of a mdpocket run following pockets along a trajectory (fpocket 4.2)
# Measured 200 MB with 2,745 atoms and 320 MB with 25,399 atoms, i.e. about 190 MB plus 5 kB per atom
# A 20% margin is added
MDPOCKET_MEMORY_BASE = 230 * 1024 ** 2
MDPOCKET_MEMORY_PER_ATOM = 6 * 1024

# Maximum number of values in the arrays used to calculate pocket volumes (8 bytes each)
VOLUME_BATCH_VALUES = 2_000_000

# WARNING: The following rules and values are those of fpocket 4, which is pinned in the environment for this reason
# Rules mdpocket uses to follow a selected pocket (fpocket 4, headers/mdpbase.h)
# An alpha sphere (Voronoi vertex) belongs to the pocket in a frame if its center is this close to a pocket grid point
# M_MDP_CUBE_SIDE / 2
VERTEX_DISTANCE_CUTOFF = 1.0
# The pocket atoms are those this close to a pocket grid point in the first frame
# M_MDP_WP_ATOM_DIST
ATOM_DISTANCE_CUTOFF = 4.0

# Monte Carlo volume of a set of alpha spheres, as fpocket computes the pocket volume (src/voronoi.c, get_verts_volume_ptr)
# Alpha sphere radii are corrected by this value, as fpocket does when it calculates pocket descriptors
VOLUME_RADIUS_CORRECTION = -1.6
# Number of random points: 100 repetitions of 300 points (M_MC_ITER) in fpocket
VOLUME_RANDOM_POINTS = 100 * 300


def pockets(
    structure: 'Structure',
    trajectory_file: 'File',
    output_directory: str,
    pbc_selection: 'Selection',
    snapshots: int,
    frames_limit: int = 100,
    # Get only the 10 first pockets since the analysis is quite slow by now
    # DANI: Cuando hagamos threading y no haya limite de tamaño para cargar en mongo podremos hacer más pockets
    maximum_pockets_number: int = 10):
    """Perform the pockets analysis."""
    # The analysis runs from the MD directory so mdpocket gets short paths (see below)
    # Always come back to the current directory and remove the structure for mdpocket, even if the analysis fails
    recovery_path = getcwd()
    try:
        analyze_pockets_from_md_directory(structure, trajectory_file, output_directory, pbc_selection, snapshots,
            frames_limit, maximum_pockets_number)
    finally:
        chdir(recovery_path)
        auxiliar_structure_filepath = join(split(output_directory)[0], MDPOCKET_STRUCTURE_FILENAME)
        if exists(auxiliar_structure_filepath): remove(auxiliar_structure_filepath)


def analyze_pockets_from_md_directory(
    structure: 'Structure',
    trajectory_file: 'File',
    output_directory: str,
    pbc_selection: 'Selection',
    snapshots: int,
    frames_limit: int,
    maximum_pockets_number: int):
    """Perform the pockets analysis. The working directory is changed to the MD directory."""
    # DANI: De momento, no se hacen pockets para simulaciones con residuos en PBC (e.g. membrana)
    # DANI: Esto es debido a que los átomos donde NO queremos que encuentre pockets no se pueden descartar
    # DANI: Descartarlos significa quitarlos, pero si los quitamos entonces podemos encontrar pockets donde están estos átomos
    # DANI: Estamos a la espera que los de mdpocket incluyan un flag para estos casos
    # https://github.com/Discngine/fpocket/issues/77#issuecomment-974193129
    if pbc_selection:
        print(' Pockets analysis will be skipped since we have PBC atoms')
        return

    # Set a reduced trajectory with only 100 frames
    # Get the step between frames of the new reduced trajectory, since it will be append to the output
    pockets_trajectory, step, frames = get_reduced_trajectory(
        trajectory_file,
        snapshots,
        frames_limit,
    )
    # Save the pockets trajectory as a file
    pockets_trajectory_file = File(pockets_trajectory)

    # WARNING: There is a silent sharp limit of characters here
    # https://github.com/Discngine/fpocket/issues/130
    # To avoid the problem we must change the directory where we run pockets so all the paths are as short as possible

    # Save the MD path
    md_path, output_directory_name = split(output_directory)

    # Move to the MD path so all relative paths become shorter
    # Note that the caller recovers the original directory
    chdir(md_path)

    # Now set the structure and trajectory paths relative to the current new location
    # HARDCODE: We asume the trajectory and structure files are in the current location
    # This is now true, but if this changes in the future this will fail, although the error will be obvious
    auxiliar_trajectory_filepath = f'./{pockets_trajectory_file.filename}'
    auxiliar_structure_filepath = f'./{MDPOCKET_STRUCTURE_FILENAME}'
    structure.generate_pdb_file(auxiliar_structure_filepath, show_warnings=False, accept_limitations=True)

    # Run the mdpocket analysis to find new pockets
    mdpocket_output = output_directory_name + '/mdpout'
    # Set the filename of the fpocket output we are intereseted in
    grid_filename = mdpocket_output + '_freq.dx'
    # Skip this step if the output file already exists and is not empty
    # WARNING: The file is created as soon as mdpocket starts to run
    # WARNING: However the file remains empty until the end of mdpocket
    if not exists(grid_filename) or getsize(grid_filename) == 0:

        print('Searching new pockets')
        print(GREY_HEADER)
        process = run([
            "mdpocket",
            "--trajectory_file",
            # WARNING: There is a silent sharp limit of characters here
            # To avoid the problem we must use the relative path instead of the absolute path
            auxiliar_trajectory_filepath,
            "--trajectory_format",
            "xtc",
            "-f",
            # WARNING: There is a silent sharp limit of characters here
            # To avoid the problem we must use the relative path instead of the absolute path
            auxiliar_structure_filepath,
            "-o",
            mdpocket_output,
        ], stderr=PIPE)
        error_logs = process.stderr.decode()
        print(COLOR_END)

        # If file does not exist or is still empty at this point then somethin went wrong
        if not exists(grid_filename) or getsize(grid_filename) == 0:
            print(error_logs)
            raise ToolError('Something went wrong with mdpocket while searching pockets')

        # Check if we are having concerning error logs
        errored = False
        for error in KNOWN_MDPOCKET_ERRORS:
            matches = re.findall(error, error_logs)
            count = len(matches)
            if count > 0:
                warn(f'We are having "{error}" ({count})')
                errored = True

        # If so we can stop here since we will not be able to mine the grid filename
        if errored:
            if exists(grid_filename):
                remove(grid_filename)
            raise ToolError('We had errors with mdpocket while searching pockets')

    # Read and harvest the gird file
    with open(grid_filename, 'r') as file:

        # First, mine the grid dimensions and origin
        dimensions = None
        dimensions_pattern = "counts ([0-9]+) ([0-9]+) ([0-9]+)"
        origin = None
        origin_pattern = "origin ([.0-9-]+) ([.0-9-]+) ([.0-9-]+)"
        for line in file:
            search = re.search(dimensions_pattern, line)
            if search != None:
                dimensions = (int(search.group(1)), int(search.group(2)), int(search.group(3)))
            search = re.search(origin_pattern, line)
            if search != None:
                origin = (float(search.group(1)), float(search.group(2)), float(search.group(3)))
            if origin and dimensions:
                break
        if not dimensions:
            # This may happend when one of the dimensions is negative, which an mdpocket error
            # DANI: El origen de esto no está claro pero cuando me pasó vino acompañado de muchos errores:
            # DANI: '! No Pockets Found while refining' y '! No pocket to reindex.'
            # DANI: Además de algún 'Error in creating clustering tree, return NULL pointer...breaking up!'
            raise Exception('Failed to mine dimensions')
        if not origin:
            raise Exception('Failed to mine origin')

        # Next, mine the grid values
        grid_values = []
        grid_values_pattern = "^([.0-9]+) ([.0-9]+) ([.0-9]+) $"
        # The last line of the grid may have less than 3 values
        last_line_grid_values_pattern_1 = "^([.0-9]+) ([.0-9]+) $"
        last_line_grid_values_pattern_2 = "^([.0-9]+) $"
        for line in file:
            search = re.search(grid_values_pattern, line)
            if (search != None):
                grid_values.append(float(search.group(1)))
                grid_values.append(float(search.group(2)))
                grid_values.append(float(search.group(3)))
                continue
            # This should only happend at the end
            search = re.search(last_line_grid_values_pattern_1, line)
            if (search != None):
                grid_values.append(float(search.group(1)))
                grid_values.append(float(search.group(2)))
                continue
            search = re.search(last_line_grid_values_pattern_2, line)
            if (search != None):
                grid_values.append(float(search.group(1)))
                continue

    # Make sure we mined as many grid values as expected
    # Otherwise some line was not recognized and the grid indices would be shifted
    expected_values = dimensions[0] * dimensions[1] * dimensions[2]
    if len(grid_values) != expected_values:
        raise Exception(f'Failed to mine grid values: expected {expected_values} but found {len(grid_values)}')

    # Set a function to get the value of a given 'x, y, z' grid point
    # Grid points are disposed first in 'z' order, then 'y', and finally 'x'
    xl, yl, zl = dimensions

    def get_index(x: int, y: int, z: int) -> int:
        index = x*yl*zl + y*zl + z
        return index

    # Get the coordinates of the colliding points
    # Set the x, y and z index limit (i.e. the limit - 1)
    xil, yil, zil = (xl-1, yl-1, zl-1)

    def get_colliding_points(point: tuple) -> list:
        x, y, z = point[0], point[1], point[2]
        colliding_points = [
            (x-1, y-1, z-1),
            (x-1, y-1, z),
            (x-1, y-1, z+1),
            (x-1, y, z-1),
            (x-1, y, z),
            (x-1, y, z+1),
            (x-1, y+1, z-1),
            (x-1, y+1, z),
            (x-1, y+1, z+1),
            (x, y-1, z-1),
            (x, y-1, z),
            (x, y-1, z+1),
            (x, y, z-1),
            (x, y, z+1),
            (x, y+1, z-1),
            (x, y+1, z),
            (x, y+1, z+1),
            (x+1, y-1, z-1),
            (x+1, y-1, z),
            (x+1, y-1, z+1),
            (x+1, y, z-1),
            (x+1, y, z),
            (x+1, y, z+1),
            (x+1, y+1, z-1),
            (x+1, y+1, z),
            (x+1, y+1, z+1),
        ]
        if x <= 0:
            colliding_points = [point for point in colliding_points if point[0] != x-1]
        if x >= xil:
            colliding_points = [point for point in colliding_points if point[0] != x+1]
        if y <= 0:
            colliding_points = [point for point in colliding_points if point[1] != y-1]
        if y >= yil:
            colliding_points = [point for point in colliding_points if point[1] != y+1]
        if z <= 0:
            colliding_points = [point for point in colliding_points if point[2] != z-1]
        if z >= zil:
            colliding_points = [point for point in colliding_points if point[2] != z+1]
        return colliding_points

    # Set a cuttoff value to consider a point valid
    cuttoff = 0.5

    # Classify all non-zero values by 'pocket' groups according to if they are connected
    # Store the grid point indices of each pocket by its pocket number
    # Note that a grid point may belong to several pockets
    pockets = {}
    pockets_count = 0
    # Keep track of the points already used to expand any pocket so they do not start a new pocket
    # Note that pocket edge points which were tagged but not expanded may still start a new pocket
    expanded_points = set()

    def set_pocket(start_point: tuple, pocket_number: int):
        """Find all pocket points connected to a point which belongs to a pocket.

        This connection must be wide enough for a water molecule to fit in
        Grid points are 1 Ångstrom wide and a water molecule has a diameter of 2.75 Ångstroms aprox
        So, pocket points must be connected by a net of points at least 3 points wide in all dimensions (x,y,z)
        Tag all points with the same pocket number
        """
        # Tag the start point itself, since only colliding points are tagged below
        pocket_indices = {get_index(*start_point)}
        points = [start_point]
        # Keep also a set of the points for fast membership checks
        visited_points = {start_point}
        for point in points:
            # Get current point colliders
            colliding_points = get_colliding_points(point)
            # Filter only the pocket points
            pocket_points = []
            for point in colliding_points:
                index = get_index(*point)
                value = grid_values[index]
                # If it is a pocket then set it as part of the current pocket
                if value >= cuttoff:
                    # Tag it as the current pocket
                    pocket_indices.add(index)
                    pocket_points.append(point)
            # In case all its surrounding points are pockets add the points to the list so they can keep expanding the pocket
            # This is done because if all surrounding points are pockets it means we have a wide enought region of the pocket
            # It is a 3 x 3 x 3 region.
            # Otherwise stop here since the surrounding points may not we wide enough to expand the pocket
            if len(pocket_points) < 26:
                continue
            # Filter points which are not in the pockets list already
            new_points = [point for point in pocket_points if point not in visited_points]
            # Update the points list
            points += new_points
            visited_points.update(new_points)
        pockets[pocket_number] = pocket_indices
        expanded_points.update(visited_points)

    def is_pocket_base(start_point: tuple) -> bool:
        """Find out if a point is surrounded by all pocket points so it could be considered a pocket alone."""
        # Get current point colliders
        colliding_points = get_colliding_points(start_point)
        # Points in the grid border have less colliding points and they can not be a pocket base
        # Note that they could not expand the pocket either
        if len(colliding_points) < 26:
            return False
        # Search if these points match the cutoff
        # If only 1 point does not match then this is not a pocket base
        for point in colliding_points:
            index = get_index(*point)
            value = grid_values[index]
            if value < cuttoff:
                return False
        return True

    # Save also each point coordinates
    for x in range(xl):
        for y in range(yl):
            for z in range(zl):
                index = get_index(x, y, z)
                # If it is not a pocket then pass
                value = grid_values[index]
                if value < cuttoff:
                    continue
                # If it is a pocket but it has been already expanded by another pocket then pass
                point = (x, y, z)
                if point in expanded_points:
                    continue
                # If it is not wide enought to start a pocket then pass
                if not is_pocket_base(point):
                    continue
                # If none of the previous values was marked as a pocket then we set a new pocket number
                pockets_count += 1
                set_pocket(start_point=point, pocket_number=pockets_count)

    if len(pockets) == 0:
        print(' No pockets were found')
        return
    # Sort pockets by their number of points, biggest first
    biggest_pockets = sorted(pockets.values(), key=len, reverse=True)
    pockets_number = len(biggest_pockets)
    # If we have more than the maximum number of pockets then get the first pockets and discard the rest
    if pockets_number > maximum_pockets_number:
        biggest_pockets = biggest_pockets[0:maximum_pockets_number]
        pockets_number = maximum_pockets_number

    # Set the dict where all output data will be stored
    output_analysis = []

    # Set the output pocket structure files prefix
    output_pocket_structure_prefix = f'{output_directory_name}/{OUTPUT_POCKET_STRUCTURES_PREFIX}_'

    # Next, we follow the selected pockets along the trajectory. The steps are:
    # 1 - Write the grid points of each pocket in a pdb file, and all of them together in the union pocket pdb file
    # 2 - Analyze the union pocket with mdpocket, splitting frames in chunks which are analyzed in parallel
    # 3 - Split the alpha spheres and atoms of the union pocket among pockets and calculate pocket volumes
    # Note that mdpocket repeats the whole pocket search in every frame for every pocket it follows
    # Following pockets one by one repeats this search for every pocket, which is most of the time of this analysis
    pocket_names = []
    pocket_coordinates = []
    for p, pocket_indices in enumerate(biggest_pockets, 1):
        # WARNING: This name must match the final name of the pocket file once loaded in the database
        pocket_names.append('pocket_' + str(p).zfill(2))
        pocket_structure_filename = f'{output_pocket_structure_prefix}{str(p).zfill(2)}.pdb'
        pocket_coordinates.append(write_pocket_pdb(pocket_structure_filename, pocket_indices, origin, dimensions))
    union_pocket_filename = f'{output_directory_name}/{UNION_POCKET_FILENAME}'
    write_pocket_pdb(union_pocket_filename, set().union(*biggest_pockets), origin, dimensions)

    # Count the frames mdpocket can read, since the last frame may be incomplete (e.g. after an interrupted transfer)
    readable_frames, incomplete_last_frame = count_complete_xtc_frames(auxiliar_trajectory_filepath)
    if readable_frames != frames:
        warn(f'Pockets are followed along {readable_frames} frames instead of the expected {frames}')
    frames = readable_frames

    # Split frames in chunks which are analyzed in parallel, one per CPU as long as there is memory for all of them
    # Every frame is analyzed on its own, so chunks can be analyzed in parallel and then put together
    # The only exception are pocket atoms, which come from the first frame and thus from the first chunk
    processes = get_mdpocket_processes(len(structure.atoms), frames)
    chunks = get_frame_chunks(frames, processes)
    # Frame limits are in the output name so outputs from a previous run with different chunks are never mixed
    chunk_outputs = [f'{output_directory_name}/{UNION_POCKET_PREFIX}_{start}-{end}' for start, end in chunks]
    # Use the trajectory as it is if there is a single chunk, unless mdpocket would read an incomplete frame
    use_trajectory_as_is = len(chunks) == 1 and not incomplete_last_frame

    def analyze_chunk(c: int) -> list[tuple[np.ndarray, np.ndarray]]:
        """Analyze one chunk of frames and return the alpha spheres in every frame.

        Output files:
        - <prefix>_mdpocket.pdb: alpha spheres in the union pocket for every frame, each frame closed by 'ENDMDL'
        - <prefix>_mdpocket_atoms.pdb: atoms around the union pocket for every frame
        - <prefix>_descriptors.txt: descriptors of the union pocket for every frame, which we do not use
        """
        start, end = chunks[c]
        chunk_output = chunk_outputs[c]
        # Skip this chunk if it was already analyzed
        alpha_spheres = read_finished_mdpocket_run(chunk_output, end - start)
        if alpha_spheres is not None: return alpha_spheres
        # Write a trajectory with the frames in this chunk
        chunk_trajectory_filepath = auxiliar_trajectory_filepath
        if not use_trajectory_as_is:
            chunk_trajectory_filepath = f'{chunk_output}.xtc'
            copy_xtc_frames(auxiliar_trajectory_filepath, chunk_trajectory_filepath, list(range(start, end)),
                allow_incomplete_last_frame=True)
        error_logs = run([
            "mdpocket",
            "--trajectory_file",
            # WARNING: There is a silent sharp limit of characters here
            # To avoid the problem we must use the relative path instead of the absolute path
            chunk_trajectory_filepath,
            "--trajectory_format",
            "xtc",
            "-f",
            auxiliar_structure_filepath,
            "-o",
            chunk_output,
            "--selected_pocket",
            union_pocket_filename,
            # Mdpocket calculates the volume of every pocket in every frame with a Monte Carlo of 300 x 100 points
            # These volumes are not used (see below) so do a single iteration to save time
            # Note that it does not change the alpha spheres mdpocket finds
            "-v", "1",
        ], stdout=PIPE, stderr=PIPE).stderr.decode()
        if not use_trajectory_as_is: remove(chunk_trajectory_filepath)
        # If outputs are not complete at this point then something went wrong
        alpha_spheres = read_finished_mdpocket_run(chunk_output, end - start)
        if alpha_spheres is None:
            print(error_logs)
            raise ToolError(f'Something went wrong with mdpocket while analysing pockets in frames {start+1}-{end}')
        return alpha_spheres

    print(f' Analyzing {pockets_number} pockets along {frames} frames with {len(chunks)} mdpocket run(s) in parallel')
    with ThreadPoolExecutor(max_workers=len(chunks)) as executor:
        # Note that the list is also required to raise errors from the threads
        chunk_alpha_spheres = list(executor.map(analyze_chunk, range(len(chunks))))
    frame_alpha_spheres = [frame for alpha_spheres in chunk_alpha_spheres for frame in alpha_spheres]
    # Mine the atoms around the union pocket in the first frame
    atom_numbers, atom_coordinates = read_first_frame_atoms(chunk_outputs[0] + '_mdpocket_atoms.pdb')

    # Split alpha spheres and atoms among pockets, with the same rules mdpocket uses to follow a pocket
    # Random numbers for volumes are seeded by pocket so volumes are reproducible
    for p, pocket_name in enumerate(pocket_names, 1):
        atoms, volumes = split_union_pocket(pocket_coordinates[p-1], atom_numbers, atom_coordinates,
            frame_alpha_spheres, np.random.default_rng(p))

        # Format the mined data and append it to the output data
        # NEVER FORGET: Mdpocket descriptors of the union pocket are not those of each pocket
        # If other pocket descriptors are ever needed (e.g. drugability score) they must be calculated here
        output = {
            'name': pocket_name,
            'volumes': volumes,
            'atoms': atoms,
        }

        output_analysis.append(output)

    # By default, the starting frame is always 0
    start = 0

    # Export the analysis in json format
    # Note that we are in the MD directory
    save_json({'data': output_analysis, 'start': start, 'step': step, 'version': POCKETS_ANALYSIS_VERSION},
        f'{output_directory_name}/{OUTPUT_POCKETS_FILENAME}')

    # Remove the union pocket files, which are not needed anymore
    # Note that this includes outputs of interrupted runs with a different number of chunks
    for union_filepath in glob(f'{output_directory_name}/{UNION_POCKET_PREFIX}_*'):
        remove(union_filepath)


def get_mdpocket_processes(atoms: int, frames: int) -> int:
    """Set how many mdpocket runs we have in parallel: one per CPU, as long as there is memory for all of them."""
    processes = min(get_available_cpus(), frames)
    available_memory = get_available_memory()
    if available_memory is not None:
        run_memory = MDPOCKET_MEMORY_BASE + MDPOCKET_MEMORY_PER_ATOM * atoms
        processes = min(processes, available_memory // run_memory)
    return max(1, processes)


def get_frame_chunks(frames: int, chunks: int) -> list[tuple[int, int]]:
    """Split frames in consecutive chunks of similar size, as long as there are frames for all of them.

    Return the first frame of each chunk and the first frame after it.
    """
    chunks = max(1, min(chunks, frames))
    bounds = [round(c * frames / chunks) for c in range(chunks + 1)]
    return list(zip(bounds[:-1], bounds[1:]))


def write_pocket_pdb(filepath: str, grid_indices: set, origin: tuple, dimensions: tuple) -> np.ndarray:
    """Write the grid points of a pocket as atoms in a pdb file.

    Grid points are 1 Ångstrom apart and are disposed first in 'z' order, then 'y', and finally 'x'.
    Return the coordinates of the points as they are written, which is how mdpocket reads them.
    """
    _, yl, zl = dimensions
    lines = []
    coordinates = []
    for count, index in enumerate(sorted(grid_indices), 1):
        x, remainder = divmod(index, yl*zl)
        y, z = divmod(remainder, zl)
        atom_number = str(count).rjust(6, ' ')
        x_coordinate = str(round((origin[0] + x) * 1000) / 1000).rjust(8, ' ')
        y_coordinate = str(round((origin[1] + y) * 1000) / 1000).rjust(8, ' ')
        z_coordinate = str(round((origin[2] + z) * 1000) / 1000).rjust(8, ' ')
        lines.append("ATOM "+ atom_number +"  C   PTH     1    "+ x_coordinate + y_coordinate + z_coordinate +"  0.00  0.00\n")
        coordinates.append((float(x_coordinate), float(y_coordinate), float(z_coordinate)))
    with open(filepath, 'w') as file:
        file.writelines(lines)
    return np.array(coordinates, dtype=float).reshape(-1, 3)


def read_finished_mdpocket_run(output_prefix: str, frames: int) -> Optional[list[tuple[np.ndarray, np.ndarray]]]:
    """Read the alpha spheres of a finished 'selected pocket' mdpocket run (see read_alpha_spheres).

    Return None if the run is missing or did not finish, i.e. it did not write alpha spheres for all frames
    or atoms for the first frame (e.g. it was interrupted).
    """
    alpha_spheres_filename = output_prefix + '_mdpocket.pdb'
    atoms_filename = output_prefix + '_mdpocket_atoms.pdb'
    if not exists(alpha_spheres_filename) or not exists(atoms_filename):
        return None
    alpha_spheres = read_alpha_spheres(alpha_spheres_filename)
    if len(alpha_spheres) != frames:
        return None
    with open(atoms_filename, 'r') as file:
        if not any(line.startswith('ENDMDL') for line in file):
            return None
    return alpha_spheres


def read_alpha_spheres(filepath: str) -> list[tuple[np.ndarray, np.ndarray]]:
    """Read the alpha spheres a 'selected pocket' mdpocket run writes for every frame.

    Return a list with the centers and radii of the alpha spheres in every frame.
    Example of lines in the file (a frame ends with 'ENDMDL'):
    ATOM      0    C STP     4      35.386  22.432  34.989    0.00     3.83
    ATOM      1    C STP     4      35.386  22.432  34.989    0.00     3.83
    Mdpocket repeats an alpha sphere once per pocket point close to it, one after the other.
    These repetitions are removed since they do not change the pocket volume.
    Lines after the last 'ENDMDL' are ignored, since the file may end in the middle of a frame if mdpocket was interrupted.
    """
    alpha_spheres = []
    frame_lines = []
    with open(filepath, 'r') as file:
        for line in file:
            if line.startswith('ATOM'):
                frame_lines.append(line)
            elif line.startswith('ENDMDL'):
                # Columns are fixed: numbers which do not fit are written in hexadecimal
                values = np.array([(float(line[30:38]), float(line[38:46]), float(line[46:54]), float(line[65:71]))
                    for line in frame_lines], dtype=float).reshape(-1, 4)
                # Remove consecutive repetitions
                if len(values) > 1:
                    values = values[np.r_[True, np.any(values[1:] != values[:-1], axis=1)]]
                alpha_spheres.append((values[:, 0:3], values[:, 3]))
                frame_lines = []
    return alpha_spheres


def read_first_frame_atoms(filepath: str) -> tuple[list[int], np.ndarray]:
    """Read the numbers and coordinates of the atoms in the first frame of a 'selected pocket' mdpocket run.

    Example of lines in the file (a frame starts with 'MODEL' and ends with 'ENDMDL'):
    MODEL        0
    ATOM    207    O GLY A  13      31.120  30.520  35.550  0.94  0.00           O 0
    Atom numbers are those in the input structure, which are always lower than 100000 since we cycle them.
    """
    numbers = []
    coordinates = []
    with open(filepath, 'r') as file:
        for line in file:
            if line.startswith('ENDMDL'):
                break
            if line.startswith('ATOM'):
                numbers.append(int(line[6:11]))
                coordinates.append((float(line[30:38]), float(line[38:46]), float(line[46:54])))
    return numbers, np.array(coordinates, dtype=float).reshape(-1, 3)


def split_union_pocket(
    pocket_coordinates: np.ndarray,
    atom_numbers: list[int],
    atom_coordinates: np.ndarray,
    frame_alpha_spheres: list[tuple[np.ndarray, np.ndarray]],
    random_generator: np.random.Generator,
) -> tuple[list[int], list[float]]:
    """Get the atoms of a pocket and its volume in every frame from those of the union pocket.

    Pocket atoms are those close to a pocket grid point in the first frame (ATOM_DISTANCE_CUTOFF).
    Alpha spheres of the pocket in a frame are those whose center is close to a pocket grid point (VERTEX_DISTANCE_CUTOFF).
    These are the rules mdpocket uses to follow a pocket.
    Atoms keep their order, which is the order in the structure.
    A pocket with no alpha spheres in a frame has volume 0, as mdpocket says.
    """
    # Set a tree with the pocket grid points to find what is close to them
    pocket_tree = cKDTree(pocket_coordinates)
    atoms = []
    if len(atom_coordinates) > 0:
        distances, _ = pocket_tree.query(atom_coordinates, distance_upper_bound=ATOM_DISTANCE_CUTOFF + 0.1)
        atoms = [number for number, distance in zip(atom_numbers, distances) if distance <= ATOM_DISTANCE_CUTOFF]
    volumes = []
    for centers, radii in frame_alpha_spheres:
        if len(centers) == 0:
            volumes.append(0.0)
            continue
        distances, _ = pocket_tree.query(centers, distance_upper_bound=VERTEX_DISTANCE_CUTOFF + 0.1)
        in_pocket = distances <= VERTEX_DISTANCE_CUTOFF
        volume = get_alpha_spheres_volume(centers[in_pocket], radii[in_pocket], random_generator)
        # Round as mdpocket writes volumes
        volumes.append(round(volume, 2))
    return atoms, volumes


def get_volume_box(centers: np.ndarray, radii: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Get the box where fpocket throws random points to calculate the volume of a set of alpha spheres.

    Fpocket (get_verts_volume_ptr) goes through spheres in order and, for every axis, a sphere which lowers
    the minimum does not raise the maximum, even if it reaches further. Both limits use the corrected radius
    with the same sign: minimum = center - radius + correction and maximum = center + radius + correction.
    Return the minimum and maximum of the box in every axis.
    """
    lows = centers - radii[:, None] + VOLUME_RADIUS_CORRECTION
    highs = centers + radii[:, None] + VOLUME_RADIUS_CORRECTION
    # The minimum before every sphere and whether every sphere lowers it
    running_minimums = np.minimum.accumulate(lows, axis=0)
    lowering = lows[1:] < running_minimums[:-1]
    # The maximum is raised by the first sphere and by every sphere which does not lower the minimum
    box_max = np.max(np.where(lowering, highs[0], highs[1:]), axis=0, initial=-np.inf)
    return running_minimums[-1], np.maximum(highs[0], box_max)


def get_alpha_spheres_volume(centers: np.ndarray, radii: np.ndarray, random_generator: np.random.Generator) -> float:
    """Calculate the volume of a set of alpha spheres with the Monte Carlo method fpocket uses for pocket volumes.

    This is the same method as fpocket get_verts_volume_ptr (src/voronoi.c): random points are thrown in a box
    (see get_volume_box) and the volume is the box volume times the fraction of points falling inside any sphere
    with the corrected radius.
    """
    if len(centers) == 0:
        return 0.0
    box_min, box_max = get_volume_box(centers, radii)
    box_volume = float(np.prod(box_max - box_min))
    points = random_generator.uniform(box_min, box_max, size=(VOLUME_RANDOM_POINTS, 3))
    squared_radii = (radii + VOLUME_RADIUS_CORRECTION) ** 2
    squared_center_norms = (centers ** 2).sum(axis=1)
    # Count points inside any sphere
    # Squared distances are calculated as |p|² + |c|² - 2 p·c, in batches of points to bound memory
    inside = 0
    batch = max(1, VOLUME_BATCH_VALUES // len(centers))
    for start in range(0, VOLUME_RANDOM_POINTS, batch):
        batch_points = points[start:start+batch]
        squared_distances = (batch_points ** 2).sum(axis=1)[:, None] + squared_center_norms[None, :] - 2 * batch_points @ centers.T
        inside += int((squared_distances < squared_radii[None, :]).any(axis=1).sum())
    return inside / VOLUME_RANDOM_POINTS * box_volume
