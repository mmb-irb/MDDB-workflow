import os
from os.path import exists, getsize
from subprocess import run, PIPE

import mdtraj as mdt
from scipy.spatial import cKDTree
import numpy as np

from mddb_workflow.utils.auxiliar import ToolError, InputError, reprint
from mddb_workflow.utils.file import File
from mddb_workflow.utils.gmx_spells import merge_xtc_files
from mddb_workflow.utils.constants import GREY_HEADER, COLOR_END, XTC_PRECISION
from mddb_workflow.utils.type_hints import *

CURSOR_UP_ONE = '\x1b[1A'
ERASE_LINE = '\x1b[2K'
ERASE_PREVIOUS_LINE = CURSOR_UP_ONE + ERASE_LINE + CURSOR_UP_ONE

# Set mdtraj supported formats
mdtraj_supported_structure_formats = {
    'pdb', 'pdb.gz', 'cif', 'h5', 'lh5', 'prmtop', 'parm7', 'prm7', 'psf', 'mol2', 'hoomdxml', 'gro', 'arc', 'hdf5', 'gsd'
}
mdtraj_supported_trajectory_formats = {'dcd', 'xtc', 'trr', 'nc', 'h5', 'binpos', 'mdcrd', 'xyz', 'pdb'}


def merge_and_convert_trajectories(
    input_trajectory_filenames: list[str],
    output_trajectory_filename: str
    ):
    """Merge and convert trajectories with the mdtraj 'mdconvert' command-line script.

    There is no python version for this tool apparently
    Multiple files may be selected with bash syntax
    """
    # Run MDtraj
    print(GREY_HEADER, end='\r')
    process = run([
        "mdconvert",
        "-o",
        output_trajectory_filename,
        *input_trajectory_filenames,
    ], stderr=PIPE)
    error_logs = process.stderr.decode()
    print(COLOR_END, end='\r')

    # If output has not been generated then warn the user
    if not exists(output_trajectory_filename) or getsize(output_trajectory_filename) == 0:
        print(error_logs)
        raise ToolError('Something went wrong with MDTraj')


# NEVER FORGET: mdconvert does not handle mdcrd format
mdconvert_supported_formats = {'dcd', 'xtc', 'trr', 'nc', 'h5', 'binpos'}
merge_and_convert_trajectories.format_sets = [
    {
        'inputs': {
            'input_trajectory_filenames': mdconvert_supported_formats
        },
        'outputs': {
            'output_trajectory_filename': mdconvert_supported_formats
        }
    },
]


def merge_and_convert_trajectories_alternative(
    input_structure_filename: str,
    input_trajectory_filenames: list[str],
    output_trajectory_filename: str
    ):
    """Merge and convert trajectories without the mdconvert command.

    WARNING: This process is slow since we must iterate and merge each frame
    WARNING: This process is restricted to trr/xtc output files given the merger
    """
    # Assert we have input values
    if not input_structure_filename:
        raise InputError('Missing input structure filenames')
    if not input_trajectory_filenames:
        raise InputError('Missing input trajectory filenames')
    if not output_trajectory_filename:
        raise InputError('Missing output trajectory filename')

    # Load the topology, so a structure mdtraj can not read fails here
    mdt.load_topology(input_structure_filename)

    # If the output trajectory filename matches any input file then we must rename the input filename to not overwrite it
    if output_trajectory_filename in input_trajectory_filenames:
        backup_filename = 'backup.' + output_trajectory_filename
        os.rename(output_trajectory_filename, backup_filename)
        repeated_input_filename_index = input_trajectory_filenames.index(output_trajectory_filename)
        input_trajectory_filenames[repeated_input_filename_index] = backup_filename

    # If the output trajectory file already exists at this point then we must stop here
    # The raw trjcat implementation will not join things to the end of it
    if exists(output_trajectory_filename):
        raise InputError('The output file already exists and overwrite is not supported for this functionality')
    # Print an empty line for the first 'ERASE_PREVIOUS_LINE' to not delete a previous log
    print()
    # Iterate over the different input trajectory filenames
    frame_filename = '.frame.xtc'
    for input_trajectory_filename in input_trajectory_filenames:
        # Load the trajectory frame by frame
        trajectory = mdt.iterload(input_trajectory_filename, top=input_structure_filename, chunk=1)
        for f, frame in enumerate(trajectory):
            # Update the current frame log
            print(ERASE_PREVIOUS_LINE)
            print('Frame ' + str(f))
            frame.save(frame_filename)
            # Join current frame to the output trajectory
            merge_xtc_files(output_trajectory_filename, frame_filename)
    # Remove the residual file
    # WARNING: It may not exist if the trajectory has 1 frame
    if exists(frame_filename):
        os.remove(frame_filename)


merge_and_convert_trajectories_alternative.format_sets = [
    {
        'inputs': {
            'input_structure_filename': mdtraj_supported_structure_formats,
            'input_trajectory_filenames': mdtraj_supported_trajectory_formats
        },
        'outputs': {
            'output_trajectory_filename': {'xtc', 'trr'}
        }
    },
]


def merge_and_convert_trajectories_unefficient(
    input_structure_filename: str,
    input_trajectory_filenames: list[str],
    output_trajectory_filename: str,
):
    """Merge and convert trajectories without the mdconvert command.

    WARNING: Note that this process is not memory efficient so beware the size of trajectories to be converted
    DEPRECATED: This function was meant to convert trajectories to mdcrd, which is not supported by mdconvert
    DEPRECATED: However the export to mdcrd in mdtraj does not allow to remove the periodic box, which may be a problem
    DEPRECATED: Use VMD instead
    """
    print('WARNING: You are using a not memory efficient tool. If the trajectory is too big your system may not hold it.')
    # Load all trajectories together
    sample_trajectory = input_trajectory_filenames[0]
    if input_structure_filename:
        trajectory = mdt.load(sample_trajectory, top=input_structure_filename)
    else:
        trajectory = mdt.load(sample_trajectory)
    for extra_trajectory in input_trajectory_filenames[1:]:
        if input_structure_filename:
            extra = mdt.load(sample_trajectory, top=input_structure_filename)
        else:
            extra = mdt.load(sample_trajectory)
        trajectory = mdt.join([trajectory, extra], check_topology=False)

    # Write the whole trajectory
    trajectory.save(output_trajectory_filename)


merge_and_convert_trajectories_unefficient.format_sets = [
    {
        'inputs': {
            'input_structure_filename': mdtraj_supported_structure_formats,
            'input_trajectory_filenames': mdtraj_supported_trajectory_formats
        },
        'outputs': {
            'output_trajectory_filename': mdtraj_supported_trajectory_formats
        }
    },
]


def get_trajectory_subset(
    input_structure_filename: str,
    input_trajectory_filename: str,
    output_trajectory_filename: str,
    start: int = 0,
    end: Optional[int] = None,
    step: int = 1,
    frames: list[int] = [],
    skip: list[int] = [],
):
    """Get specific frames from a trajectory.

    WARNING: This function is time inefficient
    """
    # Load the trajectory frame by frame and get only the desired frames
    if input_structure_filename:
        trajectory = mdt.iterload(input_trajectory_filename, top=input_structure_filename, chunk=1)
    else:
        trajectory = mdt.iterload(input_trajectory_filename, chunk=1)
    # Set the reduced trajectory to be returned
    reduced_trajectory = None
    # Specific frames scenario
    # DANI: No se ha provado
    if frames and len(frames) > 0:
        # Get the first and the last frames
        sorted_frames = sorted(frames)
        first_frame = sorted_frames[0]
        last_frame = sorted_frames[-1]
        # Get the list of frames as a set to speed up the searches
        selected_frames = set(frames)
        # Get the first chunk/frame
        for frame, chunk in enumerate(trajectory):
            if frame == first_frame:
                reduced_trajectory = chunk
                break
        # If we have nothing at this point then it means our start is out of the frames range
        if not reduced_trajectory:
            raise InputError('None of the selected frames are in range of the trajectory frames number')
        # Get further chunks/frames
        for frame, chunk in enumerate(trajectory, first_frame + 1):
            if frame in selected_frames:
                reduced_trajectory = mdt.join([reduced_trajectory, chunk], check_topology=False)
            # If this is the last frame then stop here to avoid reading the rest of the trajectory
            if frame >= last_frame:
                break
    # Start / End / Step + Skip scenario
    else:
        # Get the first chunk
        frame_count = 0  # This count works only in case the start frame is out of range, for the logs
        for i, chunk in enumerate(trajectory):
            frame_count = i
            if i == start:
                reduced_trajectory = chunk
                break
        # If we have nothing at this point then it means our start is out of the frames range
        if not reduced_trajectory:
            frame_count += 1
            raise InputError(f'The trajectory has {frame_count} frames so we can not start at frame {start}')
        # Get further chunks
        for i, chunk in enumerate(trajectory, 1):  # Start the count at 1
            frame = start + i
            if frame in skip:
                continue
            if frame == end:
                break
            if i % step == 0:
                reduced_trajectory = mdt.join([reduced_trajectory, chunk], check_topology=False)

    # WARNING: This print here is not just a log. DO NOT REMOVE IT
    # WARNING: It fixes an error (ValueError: unitcell angle < 0) which happens sometimes
    # WARNING: It fixes an error (ValueError: Only rectilinear boxes can be saved to mdcrd files) which happens sometimes
    # DANI: Esto es azaroso: a veces funciona y a veces no
    # print(reduced_trajectory)

    # This is necessary sometimes to avoid the following error:
    #     ValueError: Only rectilinear boxes can be saved to mdcrd files
    # DANI: Esto suele funcionar, aunque a veces mata el proceso
    # e.g. ValueError: unitcell_lengths must be shape (5, 3). You supplied  (1, 3)
    # Este ejemplo fue observado con las trayectorias raw de 'NAFlex_1d11'
    # mdtb subset -is structure.stripped.pdb -it structure.stripped.mdcrd -ot test.mdcrd -start 2 -end 17 -step 3
    # DANI: Va bien que esto esté desactivado, así cuando falle podré compartir la trayectoria que da problemas a los de mdtraj:
    # https://github.com/mdtraj/mdtraj/issues/1730
    # reduced_trajectory.unitcell_lengths = [0,0,0]
    # reduced_trajectory.unitcell_angles = [90,90,90]

    # Write reduced trajectory to output file
    reduced_trajectory.save(output_trajectory_filename)


get_trajectory_subset.format_sets = [
    {
        'inputs': {
            'input_structure_filename': mdtraj_supported_structure_formats,
            'input_trajectory_filename': mdtraj_supported_trajectory_formats
        },
        'outputs': {
            'output_trajectory_filename': mdtraj_supported_trajectory_formats
        }
    },
    {
        'inputs': {
            'input_structure_filename': None,
            'input_trajectory_filename': mdtraj_supported_structure_formats
        },
        'outputs': {
            'output_trajectory_filename': mdtraj_supported_structure_formats
        }
    }
]


def get_first_frame(
    input_structure_filename: str,
    input_trajectory_filename: str,
    output_frame_filename: str,
):
    """Get first frame from a trajectory."""
    get_trajectory_subset(input_structure_filename, input_trajectory_filename, output_frame_filename, 0)


# Set function supported formats
single_frame_getter_format_sets = [
    {
        'inputs': {
            'input_structure_filename': None,
            'input_trajectory_filename': mdtraj_supported_trajectory_formats
        },
        'outputs': {
            'output_frame_filename': mdtraj_supported_trajectory_formats
        }
    },
    {
        'inputs': {
            'input_structure_filename': mdtraj_supported_structure_formats,
            'input_trajectory_filename': mdtraj_supported_trajectory_formats
        },
        'outputs': {
            'output_frame_filename': {*mdtraj_supported_structure_formats, *mdtraj_supported_trajectory_formats}
        }
    },
]
get_first_frame.format_sets = single_frame_getter_format_sets


def split_merged_trajectories(
    input_structure_filename: str,
    input_trajectory_filename: str,
    sudden_jump_cutoff: float = 0.2,
    output_trajectory_prefix: str = 'split'):
    """Split a trajectory which is actually a merge of independent trajectories back to the original pieces.

    Run an RMSD analysis to guess where the pieces are
    The cutoff sets the minimum RMSD change to consider it is a different trajectory
    """
    # Get the input trajectory format
    input_trajectory_file = File(input_trajectory_filename)
    input_trajectory_format = input_trajectory_file.format
    # The cutoff must be a negative number since independent trajectories RMSD sudden jumps will be negative
    cutoff = -abs(sudden_jump_cutoff)
    # Load the trajectory
    trajectory = mdt.load(input_trajectory_filename, top=input_structure_filename)
    # Run a RMSD analysis
    rmsd_data = mdt.rmsd(trajectory, trajectory, 0)
    # Find sudden jumps in RMSD values
    sudden_jumps = []
    previous_value = 0
    for i, value in enumerate(rmsd_data):
        diff = value - previous_value
        # In case this is a new trajectory the jump will be negative
        if diff < cutoff:
            print('New trajectory at frame ' + str(i))
            sudden_jumps.append(i)
        previous_value = value
    # In there was no jumps then stop here
    if len(sudden_jumps) == 0:
        print('Apparently there is a single trajectory')
        return
    # Generate a trajectory subset for each cut
    cut_points = [0, *sudden_jumps, len(rmsd_data)]
    for i in range(len(cut_points) -1):
        start = cut_points[i]
        end = cut_points[i+1]
        trajectory_split = trajectory[start:end]
        split_filename = output_trajectory_prefix + '_' + str(i+1) + '.' + input_trajectory_format
        print('Writting from frame ' + str(start) + ' to frame ' + str(end) + ' to "' + split_filename + '"')
        trajectory_split.save(split_filename)


def sort_trajectory_atoms(
    input_structure_file: 'File',
    input_trajectory_file: 'File',
    output_trajectory_file: 'File',
    new_atom_indices: list[int]
):
    """Sort atoms in a trajectory file by sorting its coordinates.

    A new atom indices list is expected in order to do the sorting
    """
    # Load the topology, which is used further
    topology = mdt.load_topology(input_structure_file.path)

    # Check the new atom indices to match the number of atoms in the topology
    if len(new_atom_indices) != topology.n_atoms:
        raise ValueError('The number of atom indices (' + str(len(new_atom_indices)) + ') does not match the number of atoms in topology(' + str(topology.n_atoms) + ')')

    # If the input and the output trajectory filenames are equal then we must rename the input filename to not overwrite it
    if input_trajectory_file.path == output_trajectory_file.path:
        backup_file = input_trajectory_file.get_prefixed_file('backup.')
        os.rename(input_trajectory_file.path, backup_file.path)
        input_trajectory_file = backup_file

    # If the output trajectory file already exists at this point then we must stop here
    # The raw trjcat implementation will not join things to the end of it
    if output_trajectory_file.exists:
        raise InputError('The output file already exists and overwrite is not supported for this functionality')

    # Read and write the xtc files directly instead of using MDtraj trajectories
    # MDtraj trajectories rebuild box vectors with the first vector along the x axis
    # This would lose the rotation of boxes in fitted trajectories (see image_and_fit)
    if input_trajectory_file.format != 'xtc' or output_trajectory_file.format != 'xtc':
        raise ValueError('Sorting trajectory atoms is only supported for xtc trajectories')
    new_atom_indices = np.array(new_atom_indices)

    # Print an empty line for the first 'ERASE_PREVIOUS_LINE' to not delete a previous log
    print()

    with mdt.formats.XTCTrajectoryFile(input_trajectory_file.path) as reader, \
        mdt.formats.XTCTrajectoryFile(output_trajectory_file.path, 'w') as writer:
        frame_count = 0
        while True:
            xyz, time, step, box = reader.read(n_frames=1000)
            if len(xyz) == 0: break
            frame_count += len(xyz)
            # Update the current frame log
            print(ERASE_PREVIOUS_LINE)
            print('Frame ' + str(frame_count))
            # Sort coordinates according to new atom indices
            writer.write(xyz[:, new_atom_indices], time=time, step=step, box=box)


def get_frame(structure_file: 'File', trajectory_file: 'File', frame: int) -> 'mdt.Trajectory':
    """Get a frame in MDtraj.

    Most specifically, get a trajectory with a single frame
    """
    # Read the trajectory until we get the desired frame
    trajectory = mdt.iterload(trajectory_file.path, top=structure_file.path, chunk=1)
    # Iterate frames until we get the one we want
    for f, mdt_frame in enumerate(trajectory):
        if f != frame: continue
        return mdt_frame


# Get the simulation box size from any trajectory format
# WARNING: There is a function for XTC format only which is way faster
def get_simulation_box(
    input_trajectory_filename: str,
    input_structure_filename: str,
    verbose: bool = True,
) -> tuple[Optional[tuple[float, float, float]], bool]:
    """Read the simulation box across all trajectory frames.
    Return also if it is constant or dynamic.
    If the simulation box is dynamic then the maximum size for every dimension is returned.
    """
    print()
    rows = []
    trajectory = mdt.iterload(input_trajectory_filename, top=input_structure_filename, chunk=1)
    # Iterate trajectory frames while mining every box size
    for frame_idx, frame in enumerate(trajectory, 1):
        reprint(f' Reading simulation box size: frame {frame_idx}')
        if frame.unitcell_lengths is not None:
            rows.append(frame.unitcell_lengths[0] * 10.0)

    # Handle when there is no box at all
    if not rows:
        return None, None

    # Check if the box is constant or dynamic
    boxes_arr = np.array(rows)
    if boxes_arr.shape[0] > 1:
        variation = np.std(boxes_arr, axis=0) / np.mean(boxes_arr, axis=0)
        is_constant = bool(np.all(variation < 0.001))
    else:
        is_constant = True

    # Set the final box and make it a tuple
    if is_constant:
        b = boxes_arr[0]
        box = (float(b[0]), float(b[1]), float(b[2]))
    else:
        m = boxes_arr.max(axis=0)
        box = (float(m[0]), float(m[1]), float(m[2]))

    if box is None:
        return None, None

    # Make a summary of the final box
    if verbose:
        if is_constant:
            print(f' Simulation box is constant ({box[0]:.2f} × {box[1]:.2f} × {box[2]:.2f} Å)')
        else:
            print(f' Simulation box varies. Max per dimension: '
                f'x={box[0]:.2f} Å, y={box[1]:.2f} Å, z={box[2]:.2f} Å')

    return box, is_constant


def iterate_xtc_frames(xtc_filename: str, times: Optional[list[float]] = None):
    """Iterate the frames in a xtc file as (positions, box vectors), both in nm.
    Boxes are read as they are in the file, since MDtraj rebuilds box vectors with the first vector along the x axis.
    This would be wrong for fitted trajectories, where boxes are rotated (see image_and_fit).
    Trajectories with no box give a box full of zeros, which means there are no periodic boundaries.
    If a list of times is passed then the time (ps) of every frame is added to it.
    """
    with mdt.formats.XTCTrajectoryFile(xtc_filename) as reader:
        while True:
            xyz, time, _, box = reader.read(n_frames=1)
            if len(xyz) == 0: return
            if times is not None: times.append(time[0])
            yield xyz[0], box[0] if box is not None else np.zeros((3, 3), dtype=np.float32)


def has_box(xtc_filename: str) -> bool:
    """Check if a xtc trajectory has a simulation box, by looking at its first frame."""
    _, box_vectors = next(iterate_xtc_frames(xtc_filename))
    return bool(box_vectors.any())


# Maximum value (nm) of box vector components which must be zero in a not rotated box
# Note that the xtc precision is 0.001 nm
ROTATED_BOX_TOLERANCE = 0.001


def is_box_rotated(box_vectors: np.ndarray) -> bool:
    """Check if a box is rotated, i.e. the first vector is not along the x axis or the second vector is not in the xy plane.
    Most tools (e.g. Gromacs, MDtraj, VMD) expect boxes not rotated.
    Note that boxes are rotated when the trajectory is fitted (see fit_trajectory in image_and_fit).
    """
    return bool(np.abs(box_vectors[[0, 0, 1], [1, 2, 2]]).max() > ROTATED_BOX_TOLERANCE)


def get_box_orientation(box_vectors: np.ndarray) -> np.ndarray:
    """Get the orientation of a box, as the rotation which turns it into a box not rotated (see is_box_rotated).
    The first vector goes to the x axis and the second vector to the xy plane.
    """
    first_vector, second_vector = box_vectors[0], box_vectors[1]
    x_axis = first_vector / np.linalg.norm(first_vector)
    y_axis = second_vector - (second_vector @ x_axis) * x_axis
    y_axis /= np.linalg.norm(y_axis)
    return np.stack([x_axis, y_axis, np.cross(x_axis, y_axis)], axis=1)


def unrotate_box(positions: np.ndarray, box_vectors: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Rotate the coordinates and the box of a frame so the box is not rotated anymore (see is_box_rotated).
    This way tools which expect boxes not rotated (e.g. MDtraj) can be used with fitted trajectories.
    """
    basis = get_box_orientation(box_vectors)
    return positions @ basis, box_vectors @ basis


# Minimum rotation (degrees) of the box along a fitted trajectory to tell it was rotated along with the coordinates
# A fit turns the box as much as the system turned in the simulation, which is way more than this
# A box which was not rotated keeps the same orientation in every frame (e.g. 0.00000 degrees), even if its size changes
BOX_MIN_ROTATION = 0.01


def get_box_rotation(boxes: list[np.ndarray]) -> float:
    """Get the largest rotation (degrees) of the box from the first frame to the other frames.
    Changes in the box size (e.g. under constant pressure) are not rotations.
    """
    reference = get_box_orientation(boxes[0])
    return max(get_rotation_angle(reference.T @ get_box_orientation(box)) for box in boxes[1:])


# Thresholds to guess if a trajectory is fitted
# Maximum translation (nm) of the center of the selected atoms
FITTED_MAX_TRANSLATION = 0.5
# Maximum rotation (degrees) along the trajectory of the group of atoms a trajectory was fitted to
# The fit removes the rotation of this group, so it rotates almost nothing (e.g. 0.001 degrees)
# The same group in a trajectory which is not fitted rotates much more, unless the trajectory is too short to rotate
# A trajectory may be fitted to a group a bit different from the ones we try (e.g. DNA without its ends), so we leave some margin
FITTED_MAX_ROTATION = 1
# The group of atoms a trajectory was fitted (or centered) to has its center fixed in every frame by the fit itself
# This is useful to find trajectories fitted to a part of the system only (e.g. a few residues), since the rest moves around
# Maximum movement (nm) of the center of this group: the xtc precision (0.001 nm) with some margin
# Note that the center of any other group moves much more, even if the trajectory barely moves
FITTED_GROUP_MAX_TRANSLATION = 10 * XTC_PRECISION
# Minimum number of atoms of a group to tell if it is fitted in rotation
FITTED_GROUP_MIN_ATOMS = 3
# Number of closest windows of residues which are checked for every window when finding the group with a fixed center
FITTED_GROUP_NEIGHBOURS = 64


# Number of frames along the trajectory which are read to guess if it is fitted
FITTED_CHECK_FRAMES = 10


def read_xtc_sample_frames(trajectory_file: 'File') -> list[tuple[np.ndarray, Optional[np.ndarray]]]:
    """Read the coordinates and the box of a few frames evenly spread along a xtc trajectory, from the first to the last.
    The box is None if the trajectory has no box.
    """
    if trajectory_file.format != 'xtc':
        raise ValueError(f'Reading sample frames is only supported for xtc trajectories: {trajectory_file.path}')
    frames = []
    with mdt.formats.XTCTrajectoryFile(trajectory_file.path) as reader:
        frames_count = len(reader)
        for frame in np.unique(np.linspace(0, frames_count - 1, FITTED_CHECK_FRAMES).astype(int)):
            reader.seek(frame)
            xyz, _, _, box = reader.read(n_frames=1)
            frames.append((xyz[0].astype(np.float64), None if box is None else box[0].astype(np.float64)))
    return frames


def find_fitted_groups(
    frames: list[tuple[np.ndarray, Optional[np.ndarray]]],
    atom_choices: list[tuple[list[list[int]], np.ndarray]],
) -> list[tuple[list[int], np.ndarray]]:
    """Find groups of atoms whose center does not move along the frames, i.e. the groups the trajectory was fitted (or centered) to.
    Groups are made of consecutive residues, from a single residue to all of them.
    Fitting tools pick the atoms and weight them differently, so several atom choices are tried.
    Every atom choice has the atoms picked from every residue (e.g. all atoms, backbone atoms)
    and the weight of every atom in the structure (e.g. masses, or ones for the geometric center).
    For every atom choice, the group whose center moves the least is returned if it does not move.
    Groups are sorted from the one which moves the least.
    Every group is returned with the weights of its atoms, so the same weights are used to check its rotation.

    The center of a group does not move if the weighted displacements of its atoms add up to zero in every frame.
    Displacements are added along residues, so a group from residue s to residue e does not move
    if the sum up to residue s is the same as the sum up to residue e, in every frame.
    Thus we search pairs of residues with almost the same sums instead of trying every group.
    """
    reference = frames[0][0]
    # Displacements of every atom from the first frame, in all frames together
    displacements = np.concatenate([coordinates - reference for coordinates, _ in frames[1:]], axis=1)
    groups = []
    for residue_atom_indices, weights in atom_choices:
        # Residues with no weight (e.g. no atoms) do not change the sums, so they would give many identical sums
        residue_atom_indices = [indices for indices in residue_atom_indices if weights[indices].sum() > 0]
        if len(residue_atom_indices) == 0: continue
        residue_weights = np.array([weights[indices].sum() for indices in residue_atom_indices])
        residue_sums = np.array([weights[indices] @ displacements[indices] for indices in residue_atom_indices])
        cumulative_weights = np.concatenate([[0], np.cumsum(residue_weights)])
        cumulative_sums = np.concatenate([np.zeros((1, displacements.shape[1])), np.cumsum(residue_sums, axis=0)])
        # Find the closest sums to every sum
        neighbours_count = min(FITTED_GROUP_NEIGHBOURS, len(cumulative_sums))
        _, neighbours = cKDTree(cumulative_sums).query(cumulative_sums, k=neighbours_count)
        starts = np.repeat(np.arange(len(cumulative_sums)), neighbours_count)
        ends = neighbours.reshape(-1)
        # Every group is found twice, once from every side
        ends_after = ends > starts
        starts, ends = starts[ends_after], ends[ends_after]
        if len(starts) == 0: continue
        group_sums = (cumulative_sums[ends] - cumulative_sums[starts]).reshape(len(starts), -1, 3)
        group_weights = cumulative_weights[ends] - cumulative_weights[starts]
        movements = np.linalg.norm(group_sums, axis=2).max(axis=1) / group_weights
        best = np.argmin(movements)
        if movements[best] > FITTED_GROUP_MAX_TRANSLATION: continue
        group = [index for indices in residue_atom_indices[starts[best]:ends[best]] for index in indices]
        groups.append((movements[best], group, weights[group]))
    return [(group, group_weights) for _, group, group_weights in sorted(groups, key=lambda group: group[0])]


def guess_translation_fitted(
    frames: list[tuple[np.ndarray, Optional[np.ndarray]]],
    atom_indices: list[int],
    fitted_groups: list[tuple[list[int], np.ndarray]],
) -> bool:
    """Guess if a trajectory is fitted (or centered) in translation, i.e. the center of the selected atoms barely moves.
    The first frame is compared with the rest of frames.
    It is also fitted if it was fitted to a group of atoms (see find_fitted_groups).
    """
    if len(frames) < 3: return False
    if len(fitted_groups) > 0: return True
    reference = frames[0][0][atom_indices]
    for coordinates, _ in frames[1:]:
        translation = np.linalg.norm(coordinates[atom_indices].mean(axis=0) - reference.mean(axis=0))
        if translation > FITTED_MAX_TRANSLATION: return False
    return True


def find_unrotated_group(
    frames: list[tuple[np.ndarray, Optional[np.ndarray]]],
    groups: list[tuple[str, list[int], np.ndarray]],
) -> Optional[tuple[str, float]]:
    """Find the group of atoms which rotates the least along the frames, if it barely rotates.
    If so, the trajectory is fitted in rotation to this group, or to a similar one.
    Every group has a name, its atom indices and the weights of its atoms (e.g. masses), as a fitting tool would weight them.
    The rotation of every frame from the first frame is found with the weights, and the largest one is the rotation of the group.
    Return the name of the group and its rotation, in degrees, or None if all groups rotate.
    """
    if len(frames) < 3: return None
    reference = frames[0][0]
    best_name, best_rotation = None, np.inf
    for name, atom_indices, weights in groups:
        if len(atom_indices) < FITTED_GROUP_MIN_ATOMS or weights.sum() <= 0: continue
        rotation = max(get_rotation_angle(find_rotation(reference[atom_indices], coordinates[atom_indices], weights)[0])
            for coordinates, _ in frames[1:])
        if rotation < best_rotation: best_name, best_rotation = name, rotation
    if best_rotation > FITTED_MAX_ROTATION: return None
    return best_name, best_rotation


def get_rotation_angle(rotation: np.ndarray) -> float:
    """Get the angle of a rotation matrix, in degrees."""
    return float(np.degrees(np.arccos(np.clip((np.trace(rotation) - 1) / 2, -1, 1))))


def get_normalized_weights(weights: Optional[np.ndarray], atom_count: int) -> np.ndarray:
    """Get the weights so they add up to one. Atoms weigh the same if there are no weights."""
    if weights is None: return np.full(atom_count, 1 / atom_count)
    total = weights.sum()
    if total <= 0: raise ValueError('The atoms have no weight (e.g. they are all dummy atoms)')
    return weights / total


def find_rotation(
    original_coordinates: np.ndarray,
    fitted_coordinates: np.ndarray,
    weights: Optional[np.ndarray] = None,
) -> tuple[np.ndarray, float]:
    """Find the rotation matrix R which turns original coordinates into fitted coordinates (Kabsch).
    Coordinates are row vectors, so centered fitted coordinates ~ centered original coordinates @ R.
    Translation is ignored since both sets of coordinates are centered.
    Atoms may be weighted (e.g. by their masses), both in the centers and in the fit. They weigh the same otherwise.
    Return the rotation matrix and the (weighted) RMSD between fitted and rotated original coordinates.
    """
    weights = get_normalized_weights(weights, len(original_coordinates))
    original = original_coordinates - weights @ original_coordinates
    fitted = fitted_coordinates - weights @ fitted_coordinates
    u, _, vt = np.linalg.svd((original * weights[:, None]).T @ fitted)
    # Make sure we get a proper rotation and not a reflection
    sign = np.sign(np.linalg.det(u @ vt))
    rotation = u @ np.diag([1, 1, sign]) @ vt
    residual = np.sqrt(weights @ ((original @ rotation - fitted) ** 2).sum(axis=1))
    return rotation, residual
