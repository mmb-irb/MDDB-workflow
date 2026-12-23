# Image a trajectory (i.e. keep molecules whole and in the box) and fit it (i.e. remove its translation and rotation)

from collections import deque

import mdtraj as mdt
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components, depth_first_order
from scipy.spatial import cKDTree
from tqdm import tqdm

from mddb_workflow.utils.structures import Structure
from mddb_workflow.utils.auxiliar import MISSING_TOPOLOGY, MISSING_BONDS, InputError, warn
from mddb_workflow.utils.constants import AUTOMATIC_FLAG, XTC_PRECISION, CG_ATOM_ELEMENT, DUMMY_ATOM_ELEMENT
from mddb_workflow.utils.mdt_spells import iterate_xtc_frames
from mddb_workflow.utils.mdt_spells import read_xtc_sample_frames, get_box_rotation, BOX_MIN_ROTATION, has_box
from mddb_workflow.utils.mdt_spells import guess_translation_fitted, find_unrotated_group, find_fitted_groups
from mddb_workflow.analyses.mindist import find_frame_cross_contacts
from mddb_workflow.utils.type_hints import *

# Distance (nm) below which non-PBC atoms are considered part of the same object when finding the automatic translation
AUTO_TRANSLATION_CUTOFF = 0.5

# The water forms a layer (e.g. between membranes) if it is concentrated along a box vector and spread along the others
# Concentration is the mean resultant length of the periodic coordinates: 0 when uniform and 1 when all at the same height
WATER_LAYER_CONCENTRATION = 0.5
WATER_LAYER_SPREAD = 0.2

# Number of frames read at once in the no-jump step
NO_JUMP_CHUNK_SIZE = 100

# Number of frames along the trajectory where split or scattered molecules are searched when the image is automatic
SPLIT_CHECK_FRAMES = 10

# Largest size of the system along any box vector, in box lengths, before the automatic image considers it scattered
# Molecules which stay whole may stick out of the box, so the system may be somewhat larger than the box
# Molecules which are never put back in the box drift away and soon spread the system over several boxes
SCATTERED_SYSTEM_SIZE = 2


def image_and_fit(
    input_structure_file: 'File',
    input_trajectory_file: 'File',
    input_topology_file: Union['File', Exception],
    output_structure_file: 'File',
    output_trajectory_file: 'File',
    image: bool,
    fit: bool,
    translation: list[float] | str,
    structure: 'Structure',
    pbc_selection: 'Selection',
    topology_bonds: Optional[list[list[int]]],
    find_bonds: Callable[['File', int], list[list[int]]],
    ) -> list[float] | str:
    """Image and fit a trajectory.
    Return the translation used in the imaging, which is found here when it is automatic.

    Args:
        input_structure_file:
            The input structure file. Tested supported formats are .pdb and .tpr.
        input_trajectory_file:
            The input trajectory file. Only .xtc is supported.
        input_topology_file:
            The input topology file. Tested supported format is .tpr.
            This is optional if there are no PBC residues.
        output_structure_file:
            The output structure file.
        output_trajectory_file:
            The output trajectory file.
        image:
            Set if it must me imaged
        fit:
            Set if it must be fitted.
            Note that the automatic flag must be solved before calling this function.
        translation:
            Set how it must be translated during imaging, in nm.
            Use 'auto' to find a translation which keeps non-PBC atoms away from the box boundaries.
            If all atoms are PBC then lipids are used instead, so membranes are not split along their normal.
            If all atoms are PBC and the water forms a layer, it is also kept at the boundary in every frame.
        structure:
            The structure of the system. Note that this is an early provisional structure.
        pbc_selection:
            Set a selection to exclude PBC residues from both the centering and the fitting focuses.
            Selection of atoms which are to stay in PBC conditions after imaging.
            Note that this is an early provisional atom selection.
        topology_bonds:
            Bonds mined from the topology, or None if there are no bonds in the topology.
            They are used to find the molecules in the no-jump step.
        find_bonds:
            Function to find the bonds of the system, given a trajectory and its number of frames.
            Bonds may be guessed from atom distances, so they are found once the trajectory has no jumps.

    """
    print(f' Image: {image} | Fit: {fit}')

    if not image and not fit:
        return translation

    # Without a simulation box there are no periodic images, so imaging makes no sense
    # Fitting is still possible, but there is no box to rotate
    trajectory_has_box = has_box(input_trajectory_file.path)
    if image and not trajectory_has_box:
        raise InputError('The trajectory has no simulation box, so it can not be imaged.\n'
            ' Please do not ask for the imaging (i.e. remove the "image" input or the "-img" argument).')

    # Using a TPR topology may provide some advantage in the imaging process
    # Bonds are taken from the topology instead of being guessed from atom distances
    is_tpr_available = input_topology_file != MISSING_TOPOLOGY and input_topology_file.format == 'tpr'
    if not is_tpr_available:
        warn('Since we are missing a TPR file the automatic imaging protocol is more prone to fail.')

    # We will use as center and fit reference all atoms which are not under PBC
    center_selection = structure.invert_selection(pbc_selection)
    if fit and not center_selection:
        raise InputError('There are no atoms to fit the trajectory on, since all atoms are under periodic boundary conditions.\n'
            ' Please do not ask for the fit (i.e. remove the "fit" input or the "-fit" argument).')

    latest_trajectory = input_trajectory_file

    # Imaging --------------------------------------------------------------------------------------

    if image:
        print(' Running imaging steps')

        # Find the translation automatically if requested
        # If all atoms are PBC then use lipids, so membranes are not split by the box boundaries (e.g. lipid-only systems)
        # Note that lipids are still PBC atoms in the rest of the imaging, so they may be periodic (e.g. membranes)
        # Periodic non-PBC atoms (e.g. a nanoparticle touching its own image) still fail, since they can not be kept whole
        # If all atoms are PBC and the water forms a layer, it is also kept at the boundary in every frame
        # This way the rest (e.g. membranes) stays whole in the middle of the box, even if it drifts or touches its image
        boundary_selection, boundary_axis = None, None
        if translation == AUTOMATIC_FLAG:
            if center_selection:
                translation = find_automatic_translation(latest_trajectory, center_selection)
            else:
                lipid_selection = structure.select_lipids()
                if lipid_selection: print(' There are only PBC atoms, so lipids are used to find the automatic translation')
                translation = find_automatic_translation(latest_trajectory, lipid_selection, ignore_periodic=True)
                boundary_selection = structure.select_water()
                boundary_axis = find_layer_axis(latest_trajectory, boundary_selection)
                if boundary_axis is not None:
                    print(f'  The water forms a layer along the box vector {boundary_axis + 1}, so it is kept at the boundary')

        # !!! We assume that at this point (after a possible translation) the first frame is "correct"
        # This means that the different molecules are placed as desired
        # e.g. two protein monomers are together, and not interacting across boundaries
        # To keep things like this we will run a no-jump step
        # The translation is applied in the no-jump step as well
        # In the first frame residues are made whole and, if translated, non-PBC residues are put in the box
        # This way non-PBC objects are together, since the automatic translation places the box boundaries between them
        # PBC residues are not put in the box here since molecules of many residues would be split
        # LORE: We were translating with '-trans -pbc res' and running an initial '-pbc res' step with the TPR
        # LORE: However '-pbc res' split PBC molecules of many residues, and the no-jump kept them split
        # DANI: The nojump step may cause artifacts, specially in already pre-imaged simulations
        # LORE: We were using the Gromacs no-jump, but it decides every atom jump independently
        # LORE: Atoms of the same molecule could end in different periodic images when they moved around half box
        print(' Running no-jump')
        atom_groups, bond_tree = find_no_jump_groups(topology_bonds, structure)
        must_translate = translation != [0, 0, 0]
        if must_translate: print(f'  Translation: {translation[0]} {translation[1]} {translation[2]} nm')
        atom_residues = np.array([atom.residue_index for atom in structure.atoms])

        def prepare_first_frame(positions, box_vectors):
            return place_first_frame(positions, box_vectors, atom_residues, center_selection.atom_indices, must_translate)

        # Input and output trajectories may be the same file so we write an intermediate file
        no_jump_trajectory_file = output_trajectory_file.get_prefixed_file('nojump.')
        no_jump(latest_trajectory, no_jump_trajectory_file, atom_groups,
            translation=np.array(translation, dtype=np.float64), prepare_first_frame=prepare_first_frame, bond_tree=bond_tree)
        no_jump_trajectory_file.rename_to(output_trajectory_file)
        latest_trajectory = output_trajectory_file

        # Now that there are no jumps the bonds may be guessed from atom distances
        # Then every bonded fragment is made whole, the non-PBC atoms are centered and PBC fragments are put in the box
        # LORE: We were using '-pbc res -center', but it split PBC molecules of many residues (e.g. RNA, PEG lipids)
        # LORE: Gromacs '-pbc mol' is not used either since its molecules may be much bigger (e.g. a whole membrane)
        print(' Putting PBC fragments in the box')
        with mdt.formats.XTCTrajectoryFile(latest_trajectory.path) as reader:
            frames_count = len(reader)
        atom_bonds = find_bonds(latest_trajectory, frames_count)
        boxed_trajectory_file = output_trajectory_file.get_prefixed_file('boxed.')
        put_fragments_in_box(latest_trajectory, boxed_trajectory_file, atom_bonds, structure, center_selection,
            boundary_selection, boundary_axis)
        boxed_trajectory_file.rename_to(output_trajectory_file)
        latest_trajectory = output_trajectory_file

    # Fitting --------------------------------------------------------------------------------------

    # Remove translation and rotation in the trajectory using the non-PBC atoms as reference
    # WARNING: Sometimes, simulations with membranes do not require this step and they may get worse when fitted
    # LORE: We were using the Gromacs fit ('trjconv -fit rot+trans'), but it does not rotate the boxes
    # LORE: Then we had to find the rotation of every frame again to rotate the boxes afterwards
    if fit:
        print(' Running fitting step')
        # Input and output trajectories may be the same file so we write an intermediate file
        fitted_trajectory_file = output_trajectory_file.get_prefixed_file('fitted.')
        fit_trajectory(latest_trajectory, fitted_trajectory_file, center_selection.atom_indices, get_fit_weights(structure))
        fitted_trajectory_file.rename_to(output_trajectory_file)
        latest_trajectory = output_trajectory_file

    # Write the output structure with the input structure data and the first frame coordinates
    output_structure = Structure.from_file(input_structure_file.path)
    first_frame_positions, _ = next(iterate_xtc_frames(latest_trajectory.path))
    # Coordinates in the trajectory are in nm, but in the structure they are in Å
    output_structure.set_new_coordinates(first_frame_positions.astype(np.float64) * 10)
    output_structure.generate_file(output_structure_file.path)
    return translation


# Auxiliar functions to aid in the automatic imaging process
# Mostly made by Claude

def find_no_jump_groups(
    atom_bonds: Optional[list[list[int]]],
    structure: 'Structure',
) -> tuple[np.ndarray, Optional[tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]]]:
    """Set the group of every atom for the no-jump step, as atoms in the same group move together.
    Molecules are used when there are bonds in the topology, and residues otherwise.
    Return also the paths along bonds used to make molecules whole (see find_bond_tree), or None if residues are used.
    Bonds are not guessed here since guessing them requires the trajectory to be imaged already.
    """
    if atom_bonds and any(bonds == MISSING_BONDS for bonds in atom_bonds):
        print('  Some atoms are missing bonds in the topology')
        atom_bonds = None
    if not atom_bonds:
        print('  No-jump groups: residues')
        atom_residue_indices = np.empty(structure.atom_count, dtype=int)
        for residue in structure.residues:
            atom_residue_indices[residue.atom_indices] = residue.index
        return atom_residue_indices, None
    if len(atom_bonds) != structure.atom_count:
        raise InputError(f'Topology bonds have {len(atom_bonds)} atoms, but the structure has {structure.atom_count} atoms')
    print('  No-jump groups: molecules from topology bonds')
    bond_tree = find_bond_tree(atom_bonds, structure)
    return bond_tree[0], bond_tree


def periodic_mean(fractional: np.ndarray, groups: np.ndarray, group_count: int) -> np.ndarray:
    """Get the mean of fractional displacements in every group, where displacements are periodic.
    Every displacement is converted to an angle, so displacements which differ in whole boxes are the same.
    The output is in fractional coordinates in the range [-0.5, 0.5].
    """
    angles = 2 * np.pi * fractional
    means = np.empty((group_count, 3))
    for axis in range(3):
        sines = np.bincount(groups, weights=np.sin(angles[:, axis]), minlength=group_count)
        cosines = np.bincount(groups, weights=np.cos(angles[:, axis]), minlength=group_count)
        means[:, axis] = np.arctan2(sines, cosines) / (2 * np.pi)
    return means


def closest_images(fractional: np.ndarray, box_vectors: np.ndarray) -> np.ndarray:
    """Get the whole boxes to remove from every fractional displacement to make it as short as possible.
    Rounding fractional coordinates is not enough in triclinic boxes, so neighbour images are also checked.
    This is only done for long displacements, since short ones are already the shortest after rounding.
    """
    images = np.round(fractional)
    remainders = fractional - images
    neighbours = np.array([(i, j, k) for i in (-1, 0, 1) for j in (-1, 0, 1) for k in (-1, 0, 1)], dtype=np.float64)
    neighbour_vectors = neighbours @ box_vectors
    shortest_vector = np.linalg.norm(neighbour_vectors, axis=1)[np.any(neighbours != 0, axis=1)].min()
    # A displacement shorter than half the shortest box vector is always the shortest among its images
    long_ones = np.linalg.norm(remainders @ box_vectors, axis=1) >= shortest_vector / 2
    if long_ones.any():
        candidates = remainders[long_ones, None, :] @ box_vectors - neighbour_vectors[None, :, :]
        best_neighbours = np.argmin(np.linalg.norm(candidates, axis=2), axis=1)
        images[long_ones] += neighbours[best_neighbours]
    return images


def keep_on_xtc_grid(input_positions: np.ndarray, output_positions: np.ndarray) -> np.ndarray:
    """Round the shift of every atom to the xtc precision, so atoms read from a xtc file stay on its grid when written.
    Shifts by whole box vectors are rarely whole precision steps, and when one is half a step (e.g. a box length of 5.9095 nm)
    atoms of the same molecule would be rounded in opposite directions when written, changing their bonds by one step.
    """
    return input_positions + np.round((output_positions - input_positions) / XTC_PRECISION) * XTC_PRECISION


def no_jump(
    input_trajectory_file: 'File',
    output_trajectory_file: 'File',
    atom_groups: np.ndarray,
    translation: np.ndarray = np.zeros(3),
    prepare_first_frame: Optional[Callable[[np.ndarray, np.ndarray], np.ndarray]] = None,
    bond_tree: Optional[tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]] = None,
):
    """Remove jumps across the box boundaries along the trajectory, keeping the first frame as it is.
    All frames may be translated, and the first frame may be changed before (e.g. to make residues whole).
    The movement of every group is found from the previous frame, and it is chosen as the closest to the movement of the whole system.
    If there is a bond tree (see find_bond_tree) then groups are its fragments: they are made whole along their bonds in every frame,
    the first one included, and then every fragment is moved as a whole according to its center.
    Atoms far from the center may move more than half box between frames (e.g. when fitted to a few residues the rest swings around),
    so they can not be placed according to their own movement: part of the molecule would be left in another image from then on.
    Without a bond tree each atom is placed in the periodic image closest to where it would be if it moved like its group.
    This way atoms of a group stay together even if they move around half box, and molecules broken in the input are fixed.
    Any box shape is supported since everything is done in box vector units.
    """
    for trajectory_file in [input_trajectory_file, output_trajectory_file]:
        if trajectory_file.format != 'xtc':
            raise ValueError(f'No-jump is only supported for xtc trajectories: {trajectory_file.path}')
    group_count = atom_groups.max() + 1
    group_sizes = np.bincount(atom_groups)
    all_atoms = np.zeros(len(atom_groups), dtype=int)
    previous_positions = None
    with mdt.formats.XTCTrajectoryFile(input_trajectory_file.path) as reader:
        frames_count = len(reader)
    with mdt.formats.XTCTrajectoryFile(input_trajectory_file.path) as reader, \
        mdt.formats.XTCTrajectoryFile(output_trajectory_file.path, 'w') as writer, \
        tqdm(total=frames_count, desc='  Frame', unit='frame') as pbar:
        while True:
            xyz, time, step, boxes = reader.read(n_frames=NO_JUMP_CHUNK_SIZE)
            if len(xyz) == 0: break
            output_xyz = np.empty_like(xyz)
            for i, (positions, box_vectors) in enumerate(zip(xyz, boxes)):
                pbar.update(1)
                input_positions = positions.astype(np.float64)
                positions = input_positions + translation
                if previous_positions is None:
                    if prepare_first_frame: positions = prepare_first_frame(positions, box_vectors.astype(np.float64))
                    if bond_tree and box_vectors.any():
                        positions = make_fragments_whole(positions, box_vectors.astype(np.float64), bond_tree)
                    positions = keep_on_xtc_grid(input_positions, positions)
                    previous_positions = positions
                    output_xyz[i] = positions
                    continue
                if not box_vectors.any():
                    raise InputError(f'Frame {step[i]} has no box, so jumps can not be removed')
                box_vectors = box_vectors.astype(np.float64)
                if bond_tree: positions = make_fragments_whole(positions, box_vectors, bond_tree)
                displacements = (positions - previous_positions) @ np.linalg.inv(box_vectors)
                # Fragments are whole in both frames, so the movement of their centers is just the mean and all their atoms move together
                if bond_tree:
                    centers = np.stack([np.bincount(atom_groups, weights=displacements[:, axis]) / group_sizes for axis in range(3)], axis=1)
                    displacements = centers[atom_groups]
                # Movement of the whole system, which may be large if the input was centered in every frame
                system_displacement = periodic_mean(displacements, all_atoms, 1)
                system_displacement = (system_displacement - closest_images(system_displacement, box_vectors))[0]
                if bond_tree:
                    jumps = closest_images(centers - system_displacement, box_vectors)[atom_groups]
                    positions = keep_on_xtc_grid(input_positions, positions - jumps @ box_vectors)
                    previous_positions = positions
                    output_xyz[i] = positions
                    continue
                # Movement of every group, as close as possible to the movement of the whole system
                group_displacements = periodic_mean(displacements - system_displacement, atom_groups, group_count)
                group_displacements = system_displacement + group_displacements - closest_images(group_displacements, box_vectors)
                # Remove the whole boxes which separate every atom from where its group says it should be
                jumps = closest_images(displacements - group_displacements[atom_groups], box_vectors)
                positions = keep_on_xtc_grid(input_positions, positions - jumps @ box_vectors)
                previous_positions = positions
                output_xyz[i] = positions
            writer.write(output_xyz, time=time, step=step, box=boxes)


def place_first_frame(
    positions: np.ndarray,
    box_vectors: np.ndarray,
    atom_residues: np.ndarray,
    selected_atom_indices: list[int],
    put_in_box: bool,
) -> np.ndarray:
    """Make every residue whole, by placing every atom in the image closest to the first atom of its residue.
    If requested, also put the selected atoms in the box, moving every residue as a whole.
    """
    inverse_box = np.linalg.inv(box_vectors)
    residues, residue_first_atoms = np.unique(atom_residues, return_index=True)
    first_atoms = residue_first_atoms[np.searchsorted(residues, atom_residues)]
    fractional = (positions - positions[first_atoms]) @ inverse_box
    positions = positions - closest_images(fractional, box_vectors) @ box_vectors
    if not put_in_box or len(selected_atom_indices) == 0: return positions
    selected_residues = np.unique(atom_residues[selected_atom_indices], return_inverse=True)[1]
    fractional = positions[selected_atom_indices] @ inverse_box
    sizes = np.bincount(selected_residues)
    centers = np.stack([np.bincount(selected_residues, weights=fractional[:, axis]) / sizes for axis in range(3)], axis=1)
    positions[selected_atom_indices] -= np.floor(centers)[selected_residues] @ box_vectors
    return positions


def find_bond_tree(atom_bonds: list[list[int]], structure: 'Structure') -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Find the bonded fragments and a path along bonds from the first atom of every fragment to the rest of atoms.
    Atoms with missing bonds (e.g. coarse grain) are joined to the first atom of their residue instead.
    Atoms are sorted so every atom is followed by all atoms whose path goes through it.
    Return the fragment of every atom, the previous atom in the path of every atom (-1 for the first atom of every fragment),
    the sorted atoms and, for every atom, the position in the sorted atoms where its following block ends.
    """
    atom_count = structure.atom_count
    if len(atom_bonds) != atom_count:
        raise ValueError(f'There are bonds for {len(atom_bonds)} atoms, but the structure has {structure.atom_count} atoms')
    pairs = []
    for atom_index, bonds in enumerate(atom_bonds):
        if bonds == MISSING_BONDS:
            pairs.append((structure.atoms[atom_index].residue.atom_indices[0], atom_index))
            continue
        pairs += [(atom_index, bonded) for bonded in bonds if atom_index < bonded]
    pairs = np.array(pairs, dtype=int).reshape(-1, 2)
    graph = coo_matrix((np.ones(len(pairs), dtype=bool), (pairs[:, 0], pairs[:, 1])), shape=(atom_count, atom_count))
    _, atom_fragments = connected_components(graph, directed=False)
    # An extra atom is bonded to the first atom of every fragment, so a single search covers all fragments
    roots = np.unique(atom_fragments, return_index=True)[1]
    extra_atom = atom_count
    sources = np.concatenate([pairs[:, 0], np.full(len(roots), extra_atom)])
    targets = np.concatenate([pairs[:, 1], roots])
    graph = coo_matrix((np.ones(len(sources), dtype=bool), (sources, targets)), shape=(atom_count + 1, atom_count + 1))
    # A depth first search visits all atoms behind an atom right after it
    order, parents = depth_first_order(graph, extra_atom, directed=False, return_predecessors=True)
    order = order[1:]
    parents = parents[:atom_count]
    parents[parents == extra_atom] = -1
    # Count the atoms behind every atom, starting from the end of the paths
    block_sizes = np.ones(atom_count, dtype=int)
    for atom_index in order[::-1]:
        parent = parents[atom_index]
        if parent != -1: block_sizes[parent] += block_sizes[atom_index]
    sorted_positions = np.empty(atom_count, dtype=int)
    sorted_positions[order] = np.arange(atom_count)
    block_ends = sorted_positions + block_sizes
    return atom_fragments, parents, order, block_ends


def make_fragments_whole(
    positions: np.ndarray,
    box_vectors: np.ndarray,
    bond_tree: tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray],
) -> np.ndarray:
    """Make every bonded fragment whole, by placing every atom in the image closest to the previous atom in its path along bonds.
    The first atom of every fragment is not moved. See find_bond_tree to get the bond tree.
    """
    _, parents, order, block_ends = bond_tree
    # Atoms with a previous atom in their path, and where their blocks start in the sorted atoms
    block_starts = np.flatnonzero(parents[order] != -1)
    path_atoms = order[block_starts]
    # Find the whole boxes which separate every atom from the previous atom in its path
    # Every atom must be moved by the sum of boxes along its path, so the boxes of every atom are added to its whole block
    # The sum along the sorted atoms gives the boxes to move every atom
    fractional = (positions[path_atoms] - positions[parents[path_atoms]]) @ np.linalg.inv(box_vectors)
    images = closest_images(fractional, box_vectors)
    split = np.flatnonzero(images.any(axis=1))
    positions = positions.copy()
    if len(split) == 0: return positions
    changes = np.zeros((len(order) + 1, 3))
    np.add.at(changes, block_starts[split], images[split])
    np.add.at(changes, block_ends[path_atoms[split]], -images[split])
    positions[order] -= np.cumsum(changes[:-1], axis=0) @ box_vectors
    return positions


def put_fragments_in_box(
    input_trajectory_file: 'File',
    output_trajectory_file: 'File',
    atom_bonds: list[list[int]],
    structure: 'Structure',
    center_selection: 'Selection',
    boundary_selection: Optional['Selection'] = None,
    boundary_axis: Optional[int] = None,
):
    """In every frame, make every bonded fragment whole, center the selection and put fragments out of the selection in the box.
    Fragments are put in the box as a whole, according to their center.
    Fragments with any atom in the selection are never put in the box, since they are expected to have no jumps already.
    If a boundary axis is given, the periodic mean of the boundary selection is moved to the boundary along it before.
    """
    for trajectory_file in [input_trajectory_file, output_trajectory_file]:
        if trajectory_file.format != 'xtc':
            raise ValueError(f'Putting fragments in the box is only supported for xtc trajectories: {trajectory_file.path}')
    bond_tree = find_bond_tree(atom_bonds, structure)
    atom_fragments = bond_tree[0]
    center_atom_indices = center_selection.atom_indices
    centered_fragments = np.unique(atom_fragments[center_atom_indices])
    boxed_atom_indices = np.flatnonzero(~np.isin(atom_fragments, centered_fragments))
    boxed_atom_fragments = np.unique(atom_fragments[boxed_atom_indices], return_inverse=True)[1]
    boxed_fragment_sizes = np.bincount(boxed_atom_fragments)
    print(f'  {len(centered_fragments)} fragments are centered and {len(boxed_fragment_sizes)} fragments are put in the box')
    with mdt.formats.XTCTrajectoryFile(input_trajectory_file.path) as reader:
        frames_count = len(reader)
    with mdt.formats.XTCTrajectoryFile(input_trajectory_file.path) as reader, \
        mdt.formats.XTCTrajectoryFile(output_trajectory_file.path, 'w') as writer, \
        tqdm(total=frames_count, desc='  Frame', unit='frame') as pbar:
        while True:
            xyz, time, step, boxes = reader.read(n_frames=NO_JUMP_CHUNK_SIZE)
            if len(xyz) == 0: break
            output_xyz = np.empty_like(xyz)
            for i, (positions, box_vectors) in enumerate(zip(xyz, boxes)):
                pbar.update(1)
                if not box_vectors.any():
                    raise InputError(f'Frame {step[i]} has no box, so fragments can not be put in the box')
                input_positions, box_vectors = positions.astype(np.float64), box_vectors.astype(np.float64)
                inverse_box = np.linalg.inv(box_vectors)
                positions = make_fragments_whole(input_positions, box_vectors, bond_tree)
                if len(center_atom_indices) > 0:
                    positions += box_vectors.sum(axis=0) / 2 - positions[center_atom_indices].mean(axis=0)
                if boundary_axis is not None:
                    fractional = positions[boundary_selection.atom_indices] @ inverse_box
                    boundary_center = periodic_mean(fractional, np.zeros(len(fractional), dtype=int), 1)[0, boundary_axis]
                    positions -= boundary_center * box_vectors[boundary_axis]
                if len(boxed_atom_indices) > 0:
                    fractional = positions[boxed_atom_indices] @ inverse_box
                    centers = np.stack([np.bincount(boxed_atom_fragments, weights=fractional[:, axis]) / boxed_fragment_sizes
                        for axis in range(3)], axis=1)
                    positions[boxed_atom_indices] -= np.floor(centers)[boxed_atom_fragments] @ box_vectors
                output_xyz[i] = keep_on_xtc_grid(input_positions, positions)
            writer.write(output_xyz, time=time, step=step, box=boxes)


# Atom names which fitting tools usually pick from every residue
# Backbone atoms as the workflow fits them, backbone atoms with oxygens (e.g. VMD backbone) and alpha carbons or phosphorus
FIT_BACKBONE_ATOM_NAMES = {'N', 'CA', 'C', 'P', "O5'", "O3'", "C5'", "C4'", "C3'"}
FIT_BACKBONE_OXYGEN_ATOM_NAMES = FIT_BACKBONE_ATOM_NAMES | {'O', 'OP1', 'OP2', 'O1P', 'O2P'}
FIT_ALPHA_ATOM_NAMES = {'CA', 'P'}


def is_coarse_grain(structure: 'Structure') -> bool:
    """Check if there are coarse grain atoms, whose beads have no element mass."""
    return any(atom.element == CG_ATOM_ELEMENT for atom in structure.atoms)


def get_atom_masses(structure: 'Structure') -> np.ndarray:
    """Get the mass of every atom from its element.
    Dummy atoms (e.g. virtual sites) have no mass.
    """
    return np.array([0 if atom.element == DUMMY_ATOM_ELEMENT else mdt.element.get_by_symbol(atom.element).mass
        for atom in structure.atoms])


def get_fit_weights(structure: 'Structure') -> np.ndarray:
    """Get the weight of every atom in the fit: its mass, as Gromacs does by default.
    Coarse grain beads have no element mass, so all atoms weigh the same in coarse grain structures.
    """
    if is_coarse_grain(structure): return np.ones(structure.atom_count)
    return get_atom_masses(structure)


# Number of atom positions (all atoms in all frames) read and written at once in the fit
# This is about 50 MB in double precision, whatever the size of the system
FIT_CHUNK_POSITIONS = 2_000_000


def fit_trajectory(
    input_trajectory_file: 'File',
    output_trajectory_file: 'File',
    atom_indices: list[int],
    weights: np.ndarray,
):
    """Remove the translation and rotation of a trajectory by fitting every frame to the first frame.
    Only the selected atoms are fitted and they are weighted (e.g. by their masses).
    Every frame is moved so the weighted center of the selected atoms is where it is in the first frame.
    Then it is rotated around this center so the selected atoms are as close as possible to the first frame (Kabsch).
    Boxes are rotated along with the coordinates, so periodic images are still right.
    Note that most tools (e.g. Gromacs, MDtraj) expect the first box vector along the x axis, so they do not support rotated boxes.
    """
    for trajectory_file in [input_trajectory_file, output_trajectory_file]:
        if trajectory_file.format != 'xtc':
            raise ValueError(f'Fitting is only supported for xtc trajectories: {trajectory_file.path}')
    atom_indices = np.array(atom_indices, dtype=int)
    selected_weights = weights[atom_indices].astype(np.float64)
    if selected_weights.sum() <= 0:
        raise ValueError('The atoms to fit the trajectory on have no weight (e.g. they are all dummy atoms)')
    selected_weights /= selected_weights.sum()
    chunk_frames = max(1, FIT_CHUNK_POSITIONS // len(weights))
    with mdt.formats.XTCTrajectoryFile(input_trajectory_file.path) as reader:
        frames_count = len(reader)
    reference, reference_center = None, None
    with mdt.formats.XTCTrajectoryFile(input_trajectory_file.path) as reader, \
        mdt.formats.XTCTrajectoryFile(output_trajectory_file.path, 'w') as writer, \
        tqdm(total=frames_count, desc='  Frame', unit='frame') as pbar:
        while True:
            xyz, time, step, boxes = reader.read(n_frames=chunk_frames)
            if len(xyz) == 0: break
            positions = xyz.astype(np.float64)
            selected = positions[:, atom_indices]
            centers = np.einsum('a,fai->fi', selected_weights, selected)
            centered = selected - centers[:, None]
            # The first frame is the reference
            if reference is None:
                reference, reference_center = centered[0], centers[0]
            # Find the rotation R of every frame so centered coordinates @ R are as close as possible to the reference
            covariances = np.einsum('fai,a,aj->fij', centered, selected_weights, reference)
            u, _, vt = np.linalg.svd(covariances)
            # Make sure we get a proper rotation and not a reflection
            u[:, :, 2] *= np.sign(np.linalg.det(u @ vt))[:, None]
            rotations = u @ vt
            fitted = (positions - centers[:, None]) @ rotations + reference_center
            # Box vectors are rows, just like coordinates
            fitted_boxes = None if boxes is None else (boxes.astype(np.float64) @ rotations).astype(np.float32)
            writer.write(fitted.astype(np.float32), time=time, step=step, box=fitted_boxes)
            pbar.update(len(xyz))


def get_fit_atom_picks(structure: 'Structure') -> list[tuple[str, np.ndarray]]:
    """Get the ways fitting tools usually pick atoms, as a name and a mask of the picked atoms.
    Atoms are all atoms, heavy atoms, backbone atoms (with or without oxygens) or alpha carbons (or phosphorus).
    """
    atoms = structure.atoms
    return [
        ('all atoms', np.ones(len(atoms), dtype=bool)),
        ('heavy atoms', np.array([atom.element != 'H' for atom in atoms])),
        ('backbone', np.array([atom.name in FIT_BACKBONE_ATOM_NAMES for atom in atoms])),
        ('backbone with oxygens', np.array([atom.name in FIT_BACKBONE_OXYGEN_ATOM_NAMES for atom in atoms])),
        ('alpha carbons or phosphorus', np.array([atom.name in FIT_ALPHA_ATOM_NAMES for atom in atoms])),
    ]


def get_fit_weightings(structure: 'Structure') -> list[tuple[str, np.ndarray]]:
    """Get the ways fitting tools usually weight atoms, as a name and the weight of every atom.
    Weights are ones (i.e. no weights) or the masses.
    Masses are not used in coarse grain structures, since beads have no element mass.
    """
    weightings = [('no weights', np.ones(structure.atom_count))]
    if not is_coarse_grain(structure): weightings.append(('masses', get_atom_masses(structure)))
    return weightings


def get_fit_atom_choices(
    residue_atom_indices: list[list[int]],
    atom_picks: list[tuple[str, np.ndarray]],
    weightings: list[tuple[str, np.ndarray]],
) -> list[tuple[list[list[int]], np.ndarray]]:
    """Get every way to pick atoms from residues and weight them, to find the group a trajectory was fitted to.
    Every choice has the atoms picked from every residue and the weight of every atom in the structure.
    """
    choices = []
    for _, mask in atom_picks:
        picked_atom_indices = [[index for index in indices if mask[index]] for indices in residue_atom_indices]
        choices += [(picked_atom_indices, weights) for _, weights in weightings]
    return choices


def get_usual_fit_groups(
    structure: 'Structure',
    selection: 'Selection',
    atom_picks: list[tuple[str, np.ndarray]],
    weightings: list[tuple[str, np.ndarray]],
) -> list[tuple[str, list[int], np.ndarray]]:
    """Get the groups of atoms trajectories are usually fitted to, with every way to pick and weight their atoms.
    Groups are the selected atoms (i.e. not under PBC), alone or with the ions (e.g. counter ions),
    and the selected atoms in the protein, in the nucleic acids and in every chain.
    Other atoms under PBC (e.g. water, membranes) are never included,
    since they do not rotate along with the rest of the system and they would look fitted even if they are not.
    Return the name of every group, its atom indices and the weights of its atoms.
    """
    selected = np.zeros(structure.atom_count, dtype=bool)
    selected[selection.atom_indices] = True
    ions = np.zeros(structure.atom_count, dtype=bool)
    ions[structure.select_ions().atom_indices] = True
    atom_sets = [('atoms not under PBC', selected), ('atoms not under PBC and ions', selected | ions)]
    for name, molecule_selection in [('protein', structure.select_protein()), ('nucleic acids', structure.select_nucleic())]:
        in_molecules = np.zeros(structure.atom_count, dtype=bool)
        in_molecules[molecule_selection.atom_indices] = True
        atom_sets.append((name, selected & in_molecules))
    for chain in structure.chains:
        in_chain = np.zeros(structure.atom_count, dtype=bool)
        in_chain[chain.atom_indices] = True
        atom_sets.append((f'chain {chain.name}', selected & in_chain))
    groups, found_atom_sets = [], set()
    for set_name, in_set in atom_sets:
        for pick_name, picked in atom_picks:
            atom_indices = np.flatnonzero(in_set & picked)
            # The same atoms may be in several sets (e.g. the protein is the only chain)
            key = atom_indices.tobytes()
            if key in found_atom_sets: continue
            found_atom_sets.add(key)
            for weighting_name, weights in weightings:
                groups.append((f'{set_name} ({pick_name}, {weighting_name})', atom_indices, weights[atom_indices]))
    return groups


def check_fitted_trajectory(
    trajectory_file: 'File',
    structure: 'Structure',
    selection: 'Selection',
) -> tuple[bool, bool]:
    """Check if the trajectory seems to be fitted already, both in translation and rotation.
    Check also if it is fitted in rotation and periodic boundary conditions are thus broken.
    Return both values: fitted and broken PBC.
    Periodic boundary conditions are kept only if boxes were rotated along with the coordinates.
    Note that some tools (e.g. Gromacs) do not rotate boxes when fitting.
    Note that a translation (e.g. centering) does not break periodic boundary conditions.
    Only a few frames are checked so this is just a guess.

    A trajectory is fitted in rotation if some group of atoms barely rotates (see find_unrotated_group).
    Groups are those trajectories are usually fitted to (e.g. the protein), with the usual ways to pick and weight atoms.
    The trajectory may also be fitted to a part of the system only (e.g. a few residues).
    This group is found because the fit fixes its center (see find_fitted_groups), so it is checked as well.
    """
    frames = read_xtc_sample_frames(trajectory_file)
    # Masses are needed to weight atoms, but the provisional structure may lack elements (e.g. a PDB without them)
    # Guess them in a copy, so the provisional structure is not modified
    if any(not atom.element for atom in structure.atoms):
        structure = structure.copy()
        structure.fix_atom_elements(show_warnings=False)
    atom_picks, weightings = get_fit_atom_picks(structure), get_fit_weightings(structure)
    selected_atom_indices = set(selection.atom_indices)
    residue_atom_indices = [[index for index in residue.atom_indices if index in selected_atom_indices] for residue in structure.residues]
    residue_atom_indices = [atom_indices for atom_indices in residue_atom_indices if atom_indices]
    # Find if the trajectory was fitted (or centered) to a group of atoms, which may be a part of the system only
    fitted_groups = find_fitted_groups(frames, get_fit_atom_choices(residue_atom_indices, atom_picks, weightings))
    candidate_groups = get_usual_fit_groups(structure, selection, atom_picks, weightings)
    if fitted_groups:
        group, group_weights = fitted_groups[0]
        first_residue, last_residue = structure.atoms[group[0]].residue, structure.atoms[group[-1]].residue
        group_name = f'{len(group)} atoms from residue {first_residue.label} to {last_residue.label}'
        print(f' The center of {group_name} does not move')
        candidate_groups.insert(0, (group_name, group, group_weights))
    translation_fitted = guess_translation_fitted(frames, selection.atom_indices, fitted_groups)
    unrotated_group = find_unrotated_group(frames, candidate_groups)
    rotation_fitted = unrotated_group is not None
    if rotation_fitted:
        group_name, rotation = unrotated_group
        print(f' The trajectory seems to be fitted in rotation to {group_name}, which rotates {rotation:.3f} degrees')
    if translation_fitted and rotation_fitted:
        print(' The trajectory seems to be fitted in translation and rotation')
    elif translation_fitted:
        print(' The trajectory seems to be fitted in translation, but NOT in rotation')
    elif rotation_fitted:
        print(' The trajectory seems to be fitted in rotation, but NOT in translation')
    fitted = translation_fitted and rotation_fitted
    if not rotation_fitted: return fitted, False
    boxes = [box for _, box in frames]
    if not all(box is not None and box.any() for box in boxes):
        warn('The trajectory seems to be fitted already, but it has no box.\n'
            ' Periodic boundary conditions are probably broken, so the imaging will probably fail.')
        return fitted, False
    # The box keeps periodic boundary conditions only if it turned along with the coordinates
    # A box with the same orientation in every frame did not turn, even if it looks rotated (e.g. its vectors are transposed)
    box_rotation = get_box_rotation(boxes)
    if box_rotation >= BOX_MIN_ROTATION: return fitted, False
    warn(f'The trajectory seems to be fitted already, but its box is not rotated accordingly (it turns {box_rotation:.5f} degrees).\n'
        ' Periodic boundary conditions are probably broken, so the simulation box will be ignored and the imaging will probably fail.')
    return fitted, True


def is_imaging_needed(
    trajectory_file: 'File',
    atom_bonds: Optional[list[list[int]]],
    structure: 'Structure',
    selection: 'Selection',
) -> bool:
    """Check if the trajectory must be imaged, looking at a few frames along the trajectory.
    It must be imaged if molecules in the selection are split by the box boundaries in some frame.
    Two bonded atoms are split when they are closer through the box boundaries than directly.
    Bonds are those mined from the topology. If they are missing then every atom is paired with the first atom of its residue.
    It must be imaged also if the whole system (all atoms) spreads over several boxes in some frame.
    This happens when molecules are not put back in the box and drift away.
    Only a few frames along the trajectory are checked, so short problems may be missed.
    """
    if trajectory_file.format != 'xtc':
        raise ValueError(f'Checking if the imaging is needed is only supported for xtc trajectories: {trajectory_file.path}')
    selected_atom_indices = set(selection.atom_indices)
    if atom_bonds and any(bonds == MISSING_BONDS for bonds in atom_bonds):
        atom_bonds = None
    if atom_bonds:
        if len(atom_bonds) != structure.atom_count:
            raise InputError(f'Topology bonds have {len(atom_bonds)} atoms, but the structure has {structure.atom_count} atoms')
        pairs = [(atom_index, bonded) for atom_index, bonds in enumerate(atom_bonds) for bonded in bonds
            if atom_index < bonded and atom_index in selected_atom_indices and bonded in selected_atom_indices]
    else:
        pairs = [(residue.atom_indices[0], atom_index) for residue in structure.residues for atom_index in residue.atom_indices[1:]
            if residue.atom_indices[0] in selected_atom_indices and atom_index in selected_atom_indices]
    pairs = np.array(pairs, dtype=int).reshape(-1, 2)
    with mdt.formats.XTCTrajectoryFile(trajectory_file.path) as reader:
        frames_count = len(reader)
        for frame in np.unique(np.linspace(0, frames_count - 1, SPLIT_CHECK_FRAMES).astype(int)):
            reader.seek(frame)
            xyz, _, _, boxes = reader.read(n_frames=1)
            if boxes is None or not boxes[0].any(): return False
            positions, box_vectors = xyz[0].astype(np.float64), boxes[0].astype(np.float64)
            inverse_box = np.linalg.inv(box_vectors)
            # Size of the whole system along every box vector, in box lengths
            fractional_positions = positions @ inverse_box
            system_sizes = fractional_positions.max(axis=0) - fractional_positions.min(axis=0)
            if system_sizes.max() > SCATTERED_SYSTEM_SIZE:
                print(f' The system spreads over {system_sizes.max():.1f} boxes in frame {frame}')
                return True
            if len(pairs) == 0: continue
            fractional = (positions[pairs[:, 1]] - positions[pairs[:, 0]]) @ inverse_box
            split_count = int(closest_images(fractional, box_vectors).any(axis=1).sum())
            if split_count:
                print(f' {split_count} bonds are split by the box boundaries in frame {frame}')
                return True
    return False


def find_automatic_translation(trajectory_file: 'File', selection: 'Selection', ignore_periodic: bool = False) -> list[float]:
    """Find a translation which places the box boundaries where no object of the selection is split.

    Only the first frame of the trajectory is used.
    Atoms in the selection which are close to each other, directly or across the box boundaries, are grouped in objects.
    Then every object is made whole and the boundary along every box vector is placed in the middle of the largest gap between objects.
    Objects in contact with their own periodic image or filling the whole box can not be kept whole, so it fails.
    If periodic objects are to be ignored (e.g. membranes of PBC lipids) then every box vector is handled on its own instead.
    Objects are split by any boundary along the box vectors they are periodic along, so they are ignored along them only.
    e.g. a flat membrane is ignored along the box vectors in its plane, but not along its normal.
    If there is no gap along a box vector then its boundary is not moved.
    """
    if not selection: return [0, 0, 0]
    print(' Finding the automatic translation')
    positions, box_vectors = next(iterate_xtc_frames(trajectory_file.path))
    positions = positions[selection.atom_indices].astype(np.float64)
    box_vectors = box_vectors.astype(np.float64)
    inverse_box = np.linalg.inv(box_vectors)
    # Group atoms in fragments using direct contacts only
    atom_count = len(positions)
    pairs = cKDTree(positions).query_pairs(AUTO_TRANSLATION_CUTOFF, output_type='ndarray')
    graph = coo_matrix((np.ones(len(pairs), dtype=bool), (pairs[:, 0], pairs[:, 1])), shape=(atom_count, atom_count))
    fragment_count, atom_fragments = connected_components(graph, directed=False)
    # Find contacts across the box boundaries and the periodic shift (in box vectors) which brings the second atom next to the first one
    cross_pairs, _, _ = find_frame_cross_contacts(positions, box_vectors, AUTO_TRANSLATION_CUTOFF)
    # If there are no contacts across the box boundaries then nothing is split and there is no need to translate
    if len(cross_pairs) == 0:
        print('  No atoms are split by the box boundaries, no translation is needed')
        return [0, 0, 0]
    deltas = positions[cross_pairs[:, 1]] - positions[cross_pairs[:, 0]]
    shifts = np.rint(deltas @ inverse_box).astype(int)
    links = np.unique(np.column_stack([atom_fragments[cross_pairs[:, 0]], atom_fragments[cross_pairs[:, 1]], shifts]), axis=0)
    neighbours = [[] for _ in range(fragment_count)]
    for fragment, other_fragment, *shift in links:
        neighbours[fragment].append((other_fragment, np.array(shift)))
        neighbours[other_fragment].append((fragment, -np.array(shift)))
    # Join fragments in objects, giving every fragment the periodic shift which makes the object whole
    # A fragment reached again with a different shift means the object is in contact with its own periodic image
    # Then the object is periodic (e.g. a membrane) along the box vectors where both shifts differ
    # Along the other box vectors shifts are always the same, so the object can still be made whole along them
    self_contact_error = InputError('Non-PBC atoms are in contact with their own periodic image in the first frame.\n'
        '  The automatic translation does not work in these cases.')
    fragment_shifts = [None] * fragment_count
    fragment_objects = np.empty(fragment_count, dtype=int)
    periodic_objects = []
    object_count = 0
    for seed in range(fragment_count):
        if fragment_shifts[seed] is not None: continue
        fragment_shifts[seed] = np.zeros(3, dtype=int)
        fragment_objects[seed] = object_count
        periodic_axes = np.zeros(3, dtype=bool)
        queue = deque([seed])
        while queue:
            fragment = queue.popleft()
            for other_fragment, shift in neighbours[fragment]:
                expected_shift = fragment_shifts[fragment] + shift
                if fragment_shifts[other_fragment] is None:
                    fragment_shifts[other_fragment] = expected_shift
                    fragment_objects[other_fragment] = object_count
                    queue.append(other_fragment)
                else:
                    periodic_axes |= fragment_shifts[other_fragment] != expected_shift
        periodic_objects.append(periodic_axes)
        object_count += 1
    periodic_objects = np.array(periodic_objects)
    if not ignore_periodic and periodic_objects.any(): raise self_contact_error
    # Get the fractional coordinates of every atom once its object is whole
    # Coordinates along the box vectors where the object is periodic are not used
    fractional = positions @ inverse_box - np.array(fragment_shifts)[atom_fragments]
    atom_objects = fragment_objects[atom_fragments]
    translation = np.zeros(3)
    for axis in range(3):
        # Objects which are periodic along this box vector are split by any boundary, so they are ignored
        periodic = periodic_objects[:, axis]
        if periodic.all():
            print(f'  Objects are periodic along the box vector {axis + 1} (e.g. membranes), so there is no translation along it')
            continue
        if periodic.any():
            print(f'  Some objects are periodic along the box vector {axis + 1} (e.g. membranes), so they are ignored along it')
        values = fractional[:, axis]
        lows = np.full(object_count, np.inf)
        highs = np.full(object_count, -np.inf)
        np.minimum.at(lows, atom_objects, values)
        np.maximum.at(highs, atom_objects, values)
        lows, highs = lows[~periodic], highs[~periodic]
        if not ignore_periodic and np.any(highs - lows >= 1): raise self_contact_error
        # Bring every object interval into [0, 1) and split the ones going beyond 1
        # Objects which are longer than the box along this box vector fill it all
        offsets = np.floor(lows)
        lows, highs = lows - offsets, highs - offsets
        crossing = highs > 1
        lows = np.concatenate([lows, np.zeros(crossing.sum())])
        highs = np.concatenate([np.minimum(highs, 1), highs[crossing] - 1])
        # Merge the intervals and find the largest gap between them, going around the box
        order = np.argsort(lows)
        merged = [[lows[order[0]], highs[order[0]]]]
        for low, high in zip(lows[order[1:]], highs[order[1:]]):
            if low <= merged[-1][1]: merged[-1][1] = max(merged[-1][1], high)
            else: merged.append([low, high])
        gaps = [(merged[i][1], merged[i + 1][0]) for i in range(len(merged) - 1)]
        gaps.append((merged[-1][1], merged[0][0] + 1))
        gap_low, gap_high = max(gaps, key=lambda gap: gap[1] - gap[0])
        if gap_high <= gap_low:
            if not ignore_periodic:
                raise InputError(f'Non-PBC atoms fill the whole box along the box vector {axis + 1} in the first frame.\n'
                    '  The automatic translation does not work in these cases.')
            warn(f'Atoms to find the automatic translation fill the whole box along the box vector {axis + 1} in the first frame.\n'
                ' Some of them will be split by the box boundary anyway, so there is no translation along it.')
            continue
        # Move the middle of the gap to the boundary, choosing the shortest way
        middle = ((gap_low + gap_high) / 2) % 1
        translation[axis] = -middle if middle < 0.5 else 1 - middle
    translation = translation @ box_vectors
    print(f'  Automatic translation: {translation[0]:.3f} {translation[1]:.3f} {translation[2]:.3f} nm')
    return [round(float(value), 3) for value in translation]


def find_layer_axis(trajectory_file: 'File', selection: 'Selection') -> Optional[int]:
    """Find the box vector along which the selection (e.g. water between membranes) forms a layer in the first frame, or None.
    It must be concentrated along this box vector and spread along the others, so drops and columns are not layers.
    """
    if not selection: return None
    positions, box_vectors = next(iterate_xtc_frames(trajectory_file.path))
    fractional = positions[selection.atom_indices].astype(np.float64) @ np.linalg.inv(box_vectors.astype(np.float64))
    angles = 2 * np.pi * fractional
    concentrations = np.hypot(np.cos(angles).mean(axis=0), np.sin(angles).mean(axis=0))
    axis = int(np.argmax(concentrations))
    if concentrations[axis] < WATER_LAYER_CONCENTRATION: return None
    if np.any(np.delete(concentrations, axis) >= WATER_LAYER_SPREAD): return None
    return axis
