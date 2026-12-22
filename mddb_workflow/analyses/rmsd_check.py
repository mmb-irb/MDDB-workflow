import mdtraj as mdt
import pytraj as pt
import numpy as np
import math
import sys
from os.path import abspath, relpath, dirname, basename

# Visual output tools
from tqdm import tqdm
import plotext as plt
from scipy import special

from mddb_workflow.utils.auxiliar import delete_previous_log, reprint, TestFailure, InputsUpdated, warn, fail
from mddb_workflow.utils.auxiliar import round_to_hundredths
from mddb_workflow.utils.constants import TRAJECTORY_INTEGRITY_FLAG, BIMODALITY_BIC_CUTOFF, BIMODALITY_SEPARATION_CUTOFF
from mddb_workflow.utils.constants import META_BIMODALITY_SEPARATION_CUTOFF, XTC_PRECISION
from mddb_workflow.utils.constants import COLOR_END
from mddb_workflow.utils.pyt_spells import get_pytraj_trajectory
from mddb_workflow.utils.mdt_spells import iterate_xtc_frames, unrotate_box
from mddb_workflow.utils.selections import Selection
from mddb_workflow.analyses.mindist import remove_view_script, MIN_FOCUS_SIZE
from mddb_workflow.tools.generate_topology import format_selection
from mddb_workflow.utils.type_hints import *

# Number of bonds which change the most in the biggest jump to be highlighted in the VMD script
HIGHLIGHTED_BONDS = 5

# Number of jumps of each group to be shown in the VMD script when jumps are split in two groups
SHOWN_JUMPS_PER_GROUP = 10

# Number of frames shown before and after the biggest jump in the VMD script
SHOWN_FRAMES_AROUND_JUMP = 10

# With fewer jumps than this the test is not done
MIN_JUMPS = 3
# With fewer jumps than this the bimodality check is not done, since two groups of jumps can not be told apart
MIN_BIMODALITY_JUMPS = 10

# Number of jumps along the trajectory used to find how much every pair of atoms usually changes its distance
SCALE_SAMPLED_JUMPS = 100

# Fitting two groups of jumps starts with these fractions of the biggest jumps in the bigger group
# Several starts are tried since the fit may get stuck depending on where it starts
TWO_GROUPS_START_FRACTIONS = [0.01, 0.05, 0.2, 0.5]
# The fit stops when the log likelihood improves less than this
TWO_GROUPS_TOLERANCE = 1e-3
TWO_GROUPS_MAX_ITERATIONS = 1000

# Number of failed fragments to be shown in the logs, since there may be thousands
SHOWN_FAILED_FRAGMENTS = 3

# The meta-fragment is not a real molecule, so it must be explained when it fails
META_FRAGMENT_NAME = 'Inter-fragment distances'
META_FRAGMENT_EXPLANATION = ('Note that "Inter-fragment distances" is not a real molecule, but the first atom of every molecule not under PBC.'
    ' Its distances are between the first atom of every molecule and the next one, without periodic images, so they should not change suddenly.'
    ' If they do, then whole molecules jumped at once (e.g. across the box boundaries).')

# Check if the output is going to a terminal or not
is_terminal = sys.stdout.isatty()


# LORE
# This test was originaly intended to use a RMSD jump cutoff based on number of atoms and timestep
# However, after a deep study, it was observed that simulations with similar features may show very different RMSD jumps
# For this reason now we comptue RMSD jumps along the whole trajectory and check that the biggest jump is not an outlier
# The outlier is defined according to how many times the standard deviation far from the mean is a value

def check_trajectory_integrity(
    input_structure_filename: str,
    input_trajectory_filename: str,
    view_script_filename: str,
    structure: 'Structure',
    pbc_selection: 'Selection',
    mercy: list[str],
    trust: list[str],
    register: 'Register',
    # time_length : float,
    check_selection: str,
    # DANI: He visto saltos 'correctos' pasar de 6
    # DANI: He visto saltos 'incorrectos' no bajar de 10
    standard_deviations_cutoff: float,
    # Set the image as true in the inputs file if it was automatic and the trajectory was not imaged
    update_image: Callable,
    snapshots: int,
    # Used only to suggest how to skip non-equilibrated frames
    md_index: int,
    skipped_frames: int,
    skipped_last_frames: int = 0) -> bool:
    """Look for sudden raises of RMSD values from one frame to another.

    To do so, we check the RMSD of every frame using its previous frame as reference
    This was allowed thanks to people from MDtraj https://github.com/mdtraj/mdtraj/issues/1966
    """
    # Skip the test if we trust
    if TRAJECTORY_INTEGRITY_FLAG in trust:
        return True

    # Skip the test if it is already passed according to the register
    if register.tests.get(TRAJECTORY_INTEGRITY_FLAG, None):
        return True

    # If the trajectory has very few frames then there is no test to do
    if snapshots - 1 < MIN_JUMPS:
        register.update_test(TRAJECTORY_INTEGRITY_FLAG, 'na')
        return True

    # Remove old warnings
    register.remove_warnings(TRAJECTORY_INTEGRITY_FLAG)
    remove_view_script(view_script_filename)
    remove_view_script(get_view_frames_filename(view_script_filename))

    # Parse the selection in VMD selection syntax
    parsed_selection = structure.select(check_selection, syntax='vmd')

    # If there is nothing to check then warn the user and stop here
    if not parsed_selection:
        raise Exception('WARNING: There are not atoms to be analyzed for the RMSD analysis')

    # # Discard PBC residues from the selection to be checked
    # parsed_selection -= pbc_selection

    # # If there is nothing to check then warn the user and stop here
    # if not parsed_selection:
    #     warn('There are no atoms to be analyzed for the RMSD checking after PBC substraction')
    #     register.update_test(TRAJECTORY_INTEGRITY_FLAG, 'na')
    #     return True

    # Get fragments out of the parsed selection
    # Fragments will be analyzed independently
    # A sudden jump of a small fragment may cause a small RMSD perturbation when
    #  it is part of a large fragment which is not jumping
    # Jumps or artifacts of partial fragments along boundaries are rare imaging problems, althoug possible
    # For this reason splitting the test in fragments is a good meassure
    # Although big fragments could be splitted in even smaller parts in the future
    # In the other hand a very small fragment may overcome the cutoff with small RMSD jumps, so beware
    bonded_fragments = {}
    unbonded_fragments = {}

    # If the structure is missing bonds then there are no "fragments" to select
    # In this case we just split the structure in chains
    missing_bonds_selection = structure.select_missing_any_bonds()
    if missing_bonds_selection:
        # Parse the selection to chain indices
        missing_bonds_chain_indices = structure.get_selection_chain_indices(missing_bonds_selection)
        # Make sure the selection wraps whole chains, for later
        missing_bonds_selection = structure.select_chain_indices(missing_bonds_chain_indices)
        # Now split the definitive selection in chains
        for chain_index in missing_bonds_chain_indices:
            chain = structure.chains[chain_index]
            chain_fragment = chain.get_selection()
            chain_fragment_name = structure.name_selection(chain_fragment)
            unbonded_fragments[chain_fragment_name] = chain_fragment

    # We also split PBC regions in chains
    # Otherwise they would have a lot of fragments (e.g. every water or lipid molecule)
    bonded_pbc_selection = pbc_selection - missing_bonds_selection
    if bonded_pbc_selection:
        # Parse the selection to chain indices
        pbc_chain_indices = structure.get_selection_chain_indices(bonded_pbc_selection)
        # Make sure the chain split selection selects whole chains, for later
        bonded_pbc_selection = structure.select_chain_indices(pbc_chain_indices)
        # Now split the definitive selection in chains
        for chain_index in pbc_chain_indices:
            chain = structure.chains[chain_index]
            chain_fragment = chain.get_selection()
            # Single-atom fragments are excluded
            # Note that single-atoms are not checked by atom distance pairwsie but normal RMSD
            # However if the atoms are under PBC they may jump freely, so we do not check them
            if len(chain_fragment) == 1: continue
            chain_fragment_name = structure.name_selection(chain_fragment)
            bonded_fragments[chain_fragment_name] = chain_fragment

    # Now split the rest of the structure in fragments
    chain_split_selection = missing_bonds_selection + bonded_pbc_selection
    fragment_split_selection = structure.invert_selection(chain_split_selection)
    if fragment_split_selection:
        for fragment in structure.find_fragments(fragment_split_selection):
            # Many fragments may cover the same part of a chain (e.g. lipids) so we add their first atom to the name
            # Otherwise they would share the name and overwrite each other
            first_atom = structure.atoms[fragment.atom_indices[0]]
            fragment_name = f'{structure.name_selection(fragment)} starting at {first_atom.label}'
            bonded_fragments[fragment_name] = fragment

    # Merge all fragments together
    all_fragments = bonded_fragments | unbonded_fragments

    # Meta-fragment: one representative atom (first) per real non-PBC fragment
    # Catches whole-fragment jumps that intra-fragment bond distances cannot see
    # Its distances do not use periodic images, so a fragment jumping a whole box vector is caught too
    non_pbc_fragments = [fragment for fragment in all_fragments.values() if not fragment.intersection(pbc_selection)]
    if len(non_pbc_fragments) >= 2:
        header_atoms_indices = [fragment.atom_indices[0] for fragment in non_pbc_fragments]
        meta_fragment = structure.select_atom_indices(header_atoms_indices)
        unbonded_fragments[META_FRAGMENT_NAME] = meta_fragment
        all_fragments[META_FRAGMENT_NAME] = meta_fragment

    print(f'Checking trajectory integrity ({len(all_fragments)} fragments)')
    check_bimodal = snapshots - 1 >= MIN_BIMODALITY_JUMPS
    if not check_bimodal: print(f' There are less than {MIN_BIMODALITY_JUMPS} jumps, so the bimodality is not checked')

    # Read the trajectory frame by frame with boxes as they are in the file
    # MDtraj would rebuild them not rotated, which is wrong for fitted trajectories
    frames = iterate_xtc_frames(input_trajectory_filename)

    # Save the previous frame every time
    previous_positions, previous_box = next(frames)

    # Build atom pairs per fragment to track via distance RMSD
    # Bonded fragments use the safe bonds
    fragment_bond_pairs = {}
    # We make a list from bonded_fragments.items since some fragments may be moved to unbonded while iterating
    for fragment_name, fragment in list(bonded_fragments.items()):
        # If it has one atom only then skip it
        if len(fragment) == 1:
            fragment_bond_pairs[fragment_name] = None
            continue
        atom_set = set(fragment.atom_indices)
        # Now get bonded atom pairs inside the fragment
        pairs = []
        # Iterate fragment atom indices
        for atom_index in fragment.atom_indices:
            bonded_atom_indices = structure.bonds[atom_index]
            # Iterate bonded atom indices
            for bonded_atom_index in bonded_atom_indices:
                # In order to avoid having duplicates (a-b and b-a) we only record the lower-higher bond
                if bonded_atom_index < atom_index: continue
                # Skip atoms which do not belong to the fragment
                if bonded_atom_index not in atom_set: continue
                # Add this pair to the list
                pairs.append((atom_index, bonded_atom_index))
        # If there are no pairs then it means all atoms inside this fragment are not connected
        # This may happen, for instance, with a chain made of counter ions, which are under PBC
        # If this happens then move the fragment to the unbonded fragments dict
        if not pairs:
            unbonded_fragments[fragment_name] = fragment
            del bonded_fragments[fragment_name]
            continue
        # Assign these pairs to this specific fragment
        fragment_bond_pairs[fragment_name] = np.array(pairs)

    # Unbonded fragments (with missing bonds) use sequential pairs as a fake backbone
    for fragment_name, fragment in unbonded_fragments.items():
        # If it has one atom only then skip it
        if len(fragment) == 1:
            fragment_bond_pairs[fragment_name] = None
            continue
        indices = fragment.atom_indices
        fragment_bond_pairs[fragment_name] = np.array([(indices[i], indices[i + 1]) for i in range(len(indices) - 1)])

    # Join the pairs of all fragments so distances are computed with a single call per frame
    # Then every fragment takes its own slice of distances
    paired_fragment_names = [name for name, pairs in fragment_bond_pairs.items() if pairs is not None]
    single_atom_fragment_names = [name for name, pairs in fragment_bond_pairs.items() if pairs is None]
    pairs_per_fragment = [len(fragment_bond_pairs[name]) for name in paired_fragment_names]
    fragment_starts = np.cumsum([0] + pairs_per_fragment[:-1])
    all_pairs = np.concatenate([fragment_bond_pairs[name] for name in paired_fragment_names])
    # Bond distances use the closest periodic image, so a molecule split by the box boundaries keeps its bond distances
    # Inter-fragment distances do not, so a molecule jumping across the box boundaries is caught
    periodic_pairs = np.concatenate([np.full(len(fragment_bond_pairs[name]), name != META_FRAGMENT_NAME)
        for name in paired_fragment_names])

    # Every pair changes its distance by a different amount (e.g. rigid and flexible bonds)
    # If changes are summed as they are then jumps of the whole fragment have no simple shape
    # So for the bimodality check every change is divided by how much its pair usually changes
    squared_pair_scales = get_pair_scales(input_trajectory_filename, all_pairs, periodic_pairs, snapshots) ** 2

    # Compute distances for the first frame so the loop always has a previous reference
    previous_distances = compute_pair_distances(previous_positions, previous_box, all_pairs, periodic_pairs)

    # Save all RMSD jumps
    # Jumps of fragments with pairs are saved as one array per frame, with one value per fragment
    paired_rmsd_jumps = []
    paired_scaled_jumps = []
    single_atom_rmsd_jumps = {fragment_name: [] for fragment_name in single_atom_fragment_names}

    # Initialize progress bar first
    pbar = tqdm(frames, total=snapshots, desc=' Frame', unit='frame', initial=1)

    # Iterate trajectory frames
    for positions, box_vectors in pbar:

        # Compute bond distance RMSD between consecutive frames for all fragments with pairs at once
        current_distances = compute_pair_distances(positions, box_vectors, all_pairs, periodic_pairs)
        squared_differences = (current_distances - previous_distances) ** 2
        squared_sums = np.add.reduceat(squared_differences, fragment_starts)
        paired_rmsd_jumps.append(np.sqrt(squared_sums / pairs_per_fragment))
        scaled_squared_sums = np.add.reduceat(squared_differences / squared_pair_scales, fragment_starts)
        paired_scaled_jumps.append(np.sqrt(scaled_squared_sums / pairs_per_fragment))
        previous_distances = current_distances

        # If the fragment has a single atom then its RMSD is just how much it moved
        # Boxes are not used here, so jumps across the boundaries are also caught
        for fragment_name in single_atom_fragment_names:
            atom_index = all_fragments[fragment_name].atom_indices[0]
            rmsd_value = np.linalg.norm(positions[atom_index] - previous_positions[atom_index])
            single_atom_rmsd_jumps[fragment_name].append(rmsd_value)

        # Update the previous frame as the current one
        previous_positions = positions

    # Gather the RMSD jumps of every fragment
    paired_rmsd_jumps = np.array(paired_rmsd_jumps)
    fragment_rmsd_jumps = {name: paired_rmsd_jumps[:, i] for i, name in enumerate(paired_fragment_names)}
    fragment_rmsd_jumps.update(single_atom_rmsd_jumps)
    paired_scaled_jumps = np.array(paired_scaled_jumps)
    fragment_scaled_jumps = {name: paired_scaled_jumps[:, i] for i, name in enumerate(paired_fragment_names)}
    # Single atoms have no pairs so their jumps are used as they are
    fragment_scaled_jumps.update({name: np.array(jumps) for name, jumps in single_atom_rmsd_jumps.items()})

    # Check all fragments and store their test result here before issuing the final report
    fragment_reports = []

    # Count failed fragments, since only the first ones are shown in the logs
    failed_fragments = 0

    # Iterate over the different fragments
    for fragment_name, fragment in all_fragments.items():
        show_logs = failed_fragments < SHOWN_FAILED_FRAGMENTS

        # get the results
        rmsd_jumps = fragment_rmsd_jumps[fragment_name]

        # Skip fragments for which no metric could be computed (single atoms with no pairs)
        # A multi-atom fragment with no intra-fragment bonds means all its bonds point outside
        # the fragment — likely a cofactor or ligand fully bonded to another fragment in the topology
        if len(rmsd_jumps) == 0:
            raise RuntimeError(f'Fragment "{fragment_name}" could not be analyzed')

        # Capture outliers
        # If we capture more than 5 we stop searching
        outliers_count = 0
        max_z_score = 0
        max_z_score_frame = 0

        # Get the maximum RMSD value and check it is a reasonable deviation from the average values
        # Otherwise, if it is an outlier, the test fails
        mean_rmsd_jump = np.mean(rmsd_jumps)
        stdv_rmsd_jump = np.std(rmsd_jumps)

        # First frames may not be perfectly equilibrated and thus have stronger RMSD jumps
        # For this reason we allow the first frames to bypass the check
        # As soon as one frame is below the cutoff the bypass is finished for the following frames
        # Count the number of bypassed frames for this fragment
        bypassed_frames = 0

        for i, rmsd_jump in enumerate(rmsd_jumps, 1):
            z_score = abs((rmsd_jump - mean_rmsd_jump) / stdv_rmsd_jump)
            # Keep track of the maximum z score
            if z_score > max_z_score:
                max_z_score = z_score
                max_z_score_frame = i
            # If z score bypassed the limit then report it
            # Jumps closer to the average than the xtc precision are rounding noise, whatever their z score
            # e.g. bonds of rigid waters only change by rounding, so a frame with a bit more or less noise stands out
            if z_score > standard_deviations_cutoff and abs(rmsd_jump - mean_rmsd_jump) > XTC_PRECISION:
                # If there are as many bypassed frames as the index then it means no frame has passed the cutoff yet
                if i - 1 == bypassed_frames:
                    bypassed_frames += 1
                    continue
                # If we are no long bypassing frist frames then outliers mean the test has failed
                # But don't kill the check just yet
                if show_logs and outliers_count < 4:
                    print(f' FAIL: Sudden RMSD jump in fragment "{fragment_name}" between frames {i} and {i+1} (1-based numeration) with a z-score of {round_to_hundredths(z_score)}')
                if show_logs and outliers_count == 4:
                    print(' etc...')
                outliers_count += 1

        # A jump which breaks the fragment for good leaves big jumps in all the following frames
        # These jumps make the standard deviation bigger and then the first jump does not stand out in the z score
        # However, the RMSD jumps are then split in two groups: before and after the break
        # The same happens when a region jumps and comes back repeatedly along the trajectory
        # So we also check if two groups of jumps fit the jumps much better than one
        # Jumps are not in the same order than in time, so a region which jumps and comes back repeatedly is also caught
        scaled_jumps = fragment_scaled_jumps[fragment_name]
        bimodality_score, bigger_probabilities, group_means, separation = None, None, None, None
        if check_bimodal:
            bimodality_score, bigger_probabilities, group_means = check_bimodality(scaled_jumps)
            separation = math.sqrt(group_means[1] / group_means[0])
        bimodal_frames = 0
        is_meta_fragment = fragment_name == META_FRAGMENT_NAME
        separation_cutoff = META_BIMODALITY_SEPARATION_CUTOFF if is_meta_fragment else BIMODALITY_SEPARATION_CUTOFF
        if check_bimodal and bimodality_score > BIMODALITY_BIC_CUTOFF and separation > separation_cutoff:
            # Find the frames in the group of bigger jumps
            bigger_group_frames = np.where(bigger_probabilities > 0.5)[0] + 1
            # If bigger jumps are all in the first frames then these frames are not equilibrated
            if bigger_group_frames[-1] == len(bigger_group_frames):
                bypassed_frames = max(bypassed_frames, len(bigger_group_frames))
            else:
                bimodal_frames = len(bigger_group_frames)
                first_frame = bigger_group_frames[0]
                if show_logs:
                    print(f' FAIL: RMSD jumps in fragment "{fragment_name}" are split in two groups'
                        f' (bimodality score = {round_to_hundredths(bimodality_score)}, separation = {round_to_hundredths(separation)}).'
                        f' {bimodal_frames} jumps are in the group of bigger jumps, the first one between frames {first_frame} and {first_frame + 1}')

        if outliers_count > 0 or bimodal_frames > 0: failed_fragments += 1

        # Save the report for this fragment
        fragment_reports.append({
            'name': fragment_name,
            'score': max_z_score,
            'frame': max_z_score_frame,
            'outliers': outliers_count,
            'bypass': bypassed_frames,
            'bimodality': bimodality_score,
            'separation': separation,
            'separation_cutoff': separation_cutoff,
            'bimodal_frames': bimodal_frames,
            'jumps': rmsd_jumps,
            'scaled_jumps': scaled_jumps,
            'bigger_probabilities': bigger_probabilities,
            'group_means': group_means,
        })

    hidden_fragments = failed_fragments - SHOWN_FAILED_FRAGMENTS
    if hidden_fragments > 0: print(f' (and {hidden_fragments} fragments more)')

    # If there was any outliers or any bypassed frames then the test has failed
    # LORE: Back in the day having bypassed frames was not a test failure, but now it is
    any_outliers = any(report['outliers'] > 0 or report['bimodal_frames'] > 0 for report in fragment_reports)
    any_bypassed_frames = any(report['bypass'] > 0 for report in fragment_reports)

    # If the test has failed then display a full report
    # Only failed fragments are shown since there may be thousands of fragments
    if any_outliers or any_bypassed_frames:
        print('-- RMSD Check final report --')
        passed_count = 0
        shown_count = 0
        for report in fragment_reports:
            name = report['name']
            max_z_score = round_to_hundredths(report['score'])
            max_z_score_frame = report['frame']
            outliers = report['outliers']
            bypassed_frames = report['bypass']
            bimodal_frames = report['bimodal_frames']
            passed = outliers == 0 and bypassed_frames == 0 and bimodal_frames == 0
            # If the fragment has no problems
            if passed:
                passed_count += 1
                continue
            # If the fragment failed to pass the test
            if shown_count == SHOWN_FAILED_FRAGMENTS: continue
            shown_count += 1
            bimodality_text = '' if report['bimodality'] is None else (
                f', a bimodality score of {round_to_hundredths(report["bimodality"])}'
                f' and a separation of {round_to_hundredths(report["separation"])}')
            fail(f'Fragment "{name}" FAILED with a maximum z-score of {max_z_score}'
                 f' reported between frames {max_z_score_frame} and {max_z_score_frame + 1}'
                 f'{bimodality_text}{COLOR_END}')
            if outliers > 0: print(f' Outliers: {outliers}')
            if bimodal_frames > 0: print(f' Frames in the group of bigger jumps: {bimodal_frames}')
            if bypassed_frames > 0: print(f' Bypassed frames: {bypassed_frames}')
        hidden_fragments = len(fragment_reports) - passed_count - shown_count
        if hidden_fragments > 0: print(f'(and {hidden_fragments} failed fragments more)')
        print(f'{passed_count} other fragments PASSED')
        print('*The z-score of a value means how many times the standard deviation away it is from the average')
        print('*The bimodality score means how much better two groups of jumps fit the jumps than one (BIC difference)')
        print('*The separation means how many times bigger the jumps of the bigger group are on average')
        print('*The bimodality only fails when both the bimodality score and the separation are above their cutoffs')
        print('*Jumps of every bond are measured relative to how much that bond usually changes, so rigid and flexible bonds count the same')

        # Find the worst fragment
        # Show the most bimodal fragment if any, since its jumps may not stand out in the z score
        bimodal_reports = [report for report in fragment_reports if report['bimodal_frames'] > 0]
        if bimodal_reports:
            worst_report = max(bimodal_reports, key=lambda report: report['bimodality'])
        elif any_outliers:
            worst_report = max(fragment_reports, key=lambda report: report['score'])
        else:
            worst_report = max(fragment_reports, key=lambda report: report['bypass'])

        # Write a VMD script for the user to see the jumps of the worst fragment
        # This is not part of the warning since it is only useful for the workflow user
        worst_fragment = all_fragments[worst_report['name']]
        worst_pairs = fragment_bond_pairs[worst_report['name']]
        is_meta_fragment = worst_report['name'] == META_FRAGMENT_NAME
        notes = []
        # If jumps are split in two groups then show some typical jumps of each group
        # Jumps of the same group may be anywhere along the trajectory, so they are not shown in time order
        # Every jump is shown with two frames: the frame before the jump and the frame after it
        if worst_report['bimodal_frames'] > 0:
            smaller_jump_frames, bigger_jump_frames = pick_typical_jumps(worst_report)
            shown_frames = [frame for jump_frame in smaller_jump_frames + bigger_jump_frames for frame in (jump_frame - 1, jump_frame)]
            # Highlight the bonds which change the most in the most typical jump of the bigger group
            jump_frame = bigger_jump_frames[0]
            focus_frame = 2 * len(smaller_jump_frames)
            smaller_count = 2 * len(smaller_jump_frames)
            notes.append(f'Frames 0 to {smaller_count - 1} are {len(smaller_jump_frames)} typical jumps of the group of smaller jumps')
            notes.append(f'Frames {smaller_count} to {len(shown_frames) - 1} are {len(bigger_jump_frames)} typical jumps of the group of bigger jumps')
            notes.append('Every jump is shown as two frames: before and after the jump. Jumps are not in time order')
            notes.append(f'Trajectory frames: {" ".join(str(frame) for frame in shown_frames)}')
            jumps_description = (f'{worst_report["bimodal_frames"]} jumps are in the group of bigger jumps'
                f' (e.g. between frames {jump_frame - 1} and {jump_frame}).')
        # Otherwise show the biggest jump
        else:
            # Frame after the biggest jump, starting at 0
            jump_frame = int(np.argmax(worst_report['jumps'])) + 1
            # Show some frames before the jump and the same number of frames after it, as long as they exist
            last_frame = len(worst_report['jumps'])
            shown_frames = list(range(max(jump_frame - SHOWN_FRAMES_AROUND_JUMP, 0),
                min(jump_frame + SHOWN_FRAMES_AROUND_JUMP - 1, last_frame) + 1))
            focus_frame = shown_frames.index(jump_frame - 1)
            notes.append(f'Frames {shown_frames[0]} to {shown_frames[-1]} are loaded as frames 0 to {len(shown_frames) - 1}')
            notes.append(f'The jump is between frames {focus_frame} and {focus_frame + 1}')
            jumps_description = f'Its biggest jump is between frames {jump_frame - 1} and {jump_frame}.'
        notes.append('The fragment is shown in yellow licorice and the atoms of the bonds which change the most in CPK')
        if is_meta_fragment: notes.append(META_FRAGMENT_EXPLANATION)
        jumping_atoms = find_jumping_atoms(input_trajectory_filename, worst_fragment, worst_pairs, jump_frame, periodic=not is_meta_fragment)
        write_view_script(view_script_filename, input_structure_filename, input_trajectory_filename,
            shown_frames, focus_frame, worst_fragment, jumping_atoms, notes)
        view_hint = f'To see the clearest jumps run:\n  cd {dirname(abspath(view_script_filename))} && vmd -e {basename(view_script_filename)}'

        # Describe the worst fragment and its jumps in the warning
        failed_count = len(fragment_reports) - passed_count
        description = (f'{failed_count} of {len(fragment_reports)} fragments failed. The worst one is "{worst_report["name"]}"'
            f', with a maximum z-score of {round_to_hundredths(worst_report["score"])} (cutoff {standard_deviations_cutoff})'
            f', a bimodality score of {round_to_hundredths(worst_report["bimodality"])} (cutoff {BIMODALITY_BIC_CUTOFF})'
            f' and a separation of {round_to_hundredths(worst_report["separation"])} (cutoff {worst_report["separation_cutoff"]})')
        if worst_report['bypass'] > 0:
            description += f', and {worst_report["bypass"]} bypassed frames at the beginning'
        description += f'.\n{jumps_description}'
        if is_meta_fragment: description += f'\n{META_FRAGMENT_EXPLANATION}'
        # Frames and atoms to be shown in the client
        data = {
            'frames': shown_frames,
            'selection': format_selection(structure, worst_fragment),
        }

    # If the trajectory was not imaged because it did not seem necessary then run the workflow again with the image
    # Frames not equilibrated at the beginning are not fixed by the image, so they do not count here
    if any_outliers > 0 and update_image():
        raise InputsUpdated(f'RMSD check has failed but the trajectory was not imaged\n{description}\n{view_hint}\n'
            'The image of this MD has been set to true in the inputs file')

    # If there were any outlier then the check has failed
    if any_outliers > 0:
        # Add a warning an return True since the test failed in case we have mercy
        message = 'RMSD check has failed: there may be sudden jumps along the trajectory'
        if TRAJECTORY_INTEGRITY_FLAG in mercy:
            register.add_warning(TRAJECTORY_INTEGRITY_FLAG, message, description, data)
            print(f' {view_hint}')
            register.update_test(TRAJECTORY_INTEGRITY_FLAG, False)
            return False
        # Otherwise kill the process right away, after displaying a graph
        title = f'RMSD jumps along the trajectory in fragment "{worst_report["name"]}"'
        report_data = worst_report['jumps']
        display_rmsd_jumps_graph(report_data, title)
        raise TestFailure(f'{message}\n{description}\n{view_hint}')

    # Warn the user if we had bypassed frames
    if any_bypassed_frames > 0:
        # Set the error message, which is to be shown in the web client when mercy is asked
        max_bypassed_frames = max(report['bypass'] for report in fragment_reports)
        message = f'First {max_bypassed_frames} frames may be not equilibrated.'
        # Add a warning an return True since the test failed in case we have mercy
        if TRAJECTORY_INTEGRITY_FLAG in mercy:
            register.add_warning(TRAJECTORY_INTEGRITY_FLAG, message, description, data)
            print(f' {view_hint}')
            register.update_test(TRAJECTORY_INTEGRITY_FLAG, False)
            return False
        # Otherwise kill the process, after displaying a graph
        graph_frames_limit = max_bypassed_frames + 100
        report_data = worst_report['jumps'][0:graph_frames_limit]
        title = f'RMSD jumps along the trajectory in fragment "{worst_report["name"]}" (first {graph_frames_limit} frames)'
        display_rmsd_jumps_graph(report_data, title)
        # Note that frames already skipped must be added to the suggested number of frames to skip
        # Frames skipped from the end must be suggested as well, since the suggested value replaces the current one
        skip_arguments = f'-skip {md_index} {skipped_frames + max_bypassed_frames}'
        if skipped_last_frames: skip_arguments += f' -skip {md_index} -{skipped_last_frames}'
        message += f' Use the "--mercy {TRAJECTORY_INTEGRITY_FLAG}" flag to skip this error' \
            f' or exclude these frames from the trajectory with "{skip_arguments}"' \
            ' (or the "skip_frames" input).'
        raise TestFailure(f'{message}\n{description}\n{view_hint}')

    print(' Test has passed successfully')
    register.update_test(TRAJECTORY_INTEGRITY_FLAG, True)
    return True


def compute_periodic_distances(
    positions: np.ndarray,
    box_vectors: np.ndarray,
    pairs: np.ndarray,
) -> np.ndarray:
    """Get the distance between the atoms of every pair, using the closest periodic image.
    Boxes may be rotated (e.g. in fitted trajectories), which MDtraj does not support.
    For this reason the whole frame is rotated back before calculating distances.
    A box full of zeros means there are no periodic boundaries.
    """
    has_box = box_vectors.any()
    if has_box: positions, box_vectors = unrotate_box(positions, box_vectors)
    frame = mdt.Trajectory(positions[np.newaxis], None)
    if has_box: frame.unitcell_vectors = box_vectors[np.newaxis]
    return mdt.compute_distances(frame, pairs, periodic=True)[0]


def compute_pair_distances(
    positions: np.ndarray,
    box_vectors: np.ndarray,
    pairs: np.ndarray,
    periodic_pairs: np.ndarray,
) -> np.ndarray:
    """Get the distance between the atoms of every pair.
    Pairs marked in periodic_pairs use the closest periodic image and the rest use positions as they are.
    """
    distances = np.linalg.norm(positions[pairs[:, 1]] - positions[pairs[:, 0]], axis=1)
    if periodic_pairs.any():
        distances[periodic_pairs] = compute_periodic_distances(positions, box_vectors, pairs[periodic_pairs])
    return distances


def get_pair_scales(
    trajectory_filename: str,
    pairs: np.ndarray,
    periodic_pairs: np.ndarray,
    snapshots: int,
) -> np.ndarray:
    """Find how much the distance of every pair usually changes from one frame to the next.
    It is the median change in some jumps spread along the trajectory, so a few strange jumps do not affect it.
    """
    jump_frames = np.unique(np.linspace(1, snapshots - 1, SCALE_SAMPLED_JUMPS).astype(int))
    changes = []
    with mdt.formats.XTCTrajectoryFile(trajectory_filename) as reader:
        for jump_frame in jump_frames:
            reader.seek(jump_frame - 1)
            xyz, _, _, boxes = reader.read(n_frames=2)
            # Trajectories with no box have no periodic boundaries, as a box full of zeros
            if boxes is None: boxes = np.zeros((2, 3, 3), dtype=np.float32)
            previous_distances = compute_pair_distances(xyz[0], boxes[0], pairs, periodic_pairs)
            distances = compute_pair_distances(xyz[1], boxes[1], pairs, periodic_pairs)
            changes.append(np.abs(distances - previous_distances))
    scales = np.median(changes, axis=0)
    still_pairs = pairs[scales == 0]
    if len(still_pairs) > 0:
        raise ValueError(f'The distance between some pairs of atoms (e.g. atoms {still_pairs[0][0]} and {still_pairs[0][1]})'
            ' does not change in most frames. Are there repeated frames in the trajectory?')
    return scales


def fit_gamma_shape(log_ratio: float) -> float:
    """Find the shape of the gamma distribution which fits best some values.
    The log ratio is the log of the mean of the values minus the mean of the logs of the values.
    It starts from an approximation which is then refined a few times.
    """
    shape = (3 - log_ratio + math.sqrt((log_ratio - 3) ** 2 + 24 * log_ratio)) / (12 * log_ratio)
    for _ in range(10):
        shape -= (math.log(shape) - special.digamma(shape) - log_ratio) / (1 / shape - special.polygamma(1, shape))
    return shape


def gamma_log_densities(values: np.ndarray, log_values: np.ndarray, shape: float, scale: float) -> np.ndarray:
    """Get the log of the gamma distribution density for every value."""
    return (shape - 1) * log_values - values / scale - shape * math.log(scale) - special.gammaln(shape)


def check_bimodality(jumps: np.ndarray) -> tuple[float, np.ndarray, tuple[float, float]]:
    """Check if jumps are split in two groups: normal jumps and bigger jumps.
    When nothing is wrong squared jumps follow a gamma distribution: many small values and a tail of bigger values.
    So we fit one gamma and two gammas and check how much better two gammas fit, as a BIC difference.
    Both gammas have the same shape, so they differ only in the size of their jumps.
    Return the bimodality score, the probability of every jump to be in the group of bigger jumps
    and the average squared jump of each group, smaller group first.
    """
    values = jumps ** 2
    # A jump may be exactly 0 because of the trajectory precision, but a gamma has no values at 0
    values = np.maximum(values, values[values > 0].min())
    log_values = np.log(values)
    mean_log = log_values.mean()
    # Fit one gamma
    shape = fit_gamma_shape(math.log(values.mean()) - mean_log)
    one_gamma_log_likelihood = gamma_log_densities(values, log_values, shape, values.mean() / shape).sum()
    # Fit two gammas
    # Every start puts a different number of the biggest jumps in the bigger group and the best fit is kept
    best_log_likelihood = -np.inf
    for start_fraction in TWO_GROUPS_START_FRACTIONS:
        bigger_probabilities = (values >= np.quantile(values, 1 - start_fraction)).astype(float)
        log_likelihood = -np.inf
        for _ in range(TWO_GROUPS_MAX_ITERATIONS):
            # Update the gammas according to which jumps are in every group
            bigger_weight = bigger_probabilities.mean()
            smaller_mean = np.average(values, weights=1 - bigger_probabilities)
            bigger_mean = np.average(values, weights=bigger_probabilities)
            shape = fit_gamma_shape(bigger_weight * math.log(bigger_mean)
                + (1 - bigger_weight) * math.log(smaller_mean) - mean_log)
            # Update which jumps are in every group according to the gammas
            smaller_log_densities = math.log(1 - bigger_weight) + gamma_log_densities(values, log_values, shape, smaller_mean / shape)
            bigger_log_densities = math.log(bigger_weight) + gamma_log_densities(values, log_values, shape, bigger_mean / shape)
            total_log_densities = np.logaddexp(smaller_log_densities, bigger_log_densities)
            bigger_probabilities = np.exp(bigger_log_densities - total_log_densities)
            previous_log_likelihood = log_likelihood
            log_likelihood = total_log_densities.sum()
            if log_likelihood - previous_log_likelihood < TWO_GROUPS_TOLERANCE: break
        if log_likelihood > best_log_likelihood:
            best_log_likelihood = log_likelihood
            best_fit = (bigger_probabilities, smaller_mean, bigger_mean)
    bigger_probabilities, smaller_mean, bigger_mean = best_fit
    # The group which starts with the biggest jumps may end up being the smaller one
    if bigger_mean < smaller_mean:
        bigger_probabilities = 1 - bigger_probabilities
        smaller_mean, bigger_mean = bigger_mean, smaller_mean
    # One gamma has 2 parameters (shape and scale) and two gammas have 4 (shape, two scales and the weight)
    log_n = math.log(len(values))
    one_gamma_bic = 2 * log_n - 2 * one_gamma_log_likelihood
    two_gammas_bic = 4 * log_n - 2 * best_log_likelihood
    return one_gamma_bic - two_gammas_bic, bigger_probabilities, (smaller_mean, bigger_mean)


def pick_typical_jumps(report: dict) -> tuple[list[int], list[int]]:
    """Pick the most typical jumps of every group, i.e. the ones closest to the average of their group.
    Return the frame after every jump, starting at 0, with the most typical jump first.
    """
    values = report['scaled_jumps'] ** 2
    is_bigger = report['bigger_probabilities'] > 0.5
    picked_frames = []
    for in_group, group_mean in zip([~is_bigger, is_bigger], report['group_means']):
        group_indices = np.where(in_group)[0]
        typical_indices = group_indices[np.argsort(np.abs(values[group_indices] - group_mean))]
        picked_frames.append([int(index) + 1 for index in typical_indices[:SHOWN_JUMPS_PER_GROUP]])
    return tuple(picked_frames)


def find_jumping_atoms(
    trajectory_filename: str,
    fragment: 'Selection',
    pairs: Optional[np.ndarray],
    jump_frame: int,
    periodic: bool,
) -> 'Selection':
    """Find the atoms of the bonds which change the most in a jump, from the previous frame to the jump frame.
    Fragments with a single atom have no bonds, so the atom itself is returned.
    Distances use the closest periodic image only if periodic is set, as in the test (inter-fragment distances do not).
    """
    if pairs is None: return fragment
    with mdt.formats.XTCTrajectoryFile(trajectory_filename) as reader:
        reader.seek(jump_frame - 1)
        xyz, _, _, boxes = reader.read(n_frames=2)
    # Trajectories with no box have no periodic boundaries, as a box full of zeros
    if boxes is None: boxes = np.zeros((2, 3, 3), dtype=np.float32)
    periodic_pairs = np.full(len(pairs), periodic)
    previous_distances = compute_pair_distances(xyz[0], boxes[0], pairs, periodic_pairs)
    distances = compute_pair_distances(xyz[1], boxes[1], pairs, periodic_pairs)
    changes = np.abs(distances - previous_distances)
    biggest_changes = np.argsort(-changes)[:HIGHLIGHTED_BONDS]
    # Keep only bonds which change at least half as much as the bond which changes the most
    # Otherwise a single broken bond would be shown along with bonds which barely change
    biggest_changes = biggest_changes[changes[biggest_changes] >= changes[biggest_changes[0]] / 2]
    return Selection([int(index) for index in np.unique(pairs[biggest_changes])])


def get_view_frames_filename(script_filename: str) -> str:
    """Get the filename of the trajectory with the frames to be shown in the VMD script."""
    return script_filename.replace('.tcl', '.xtc')


def write_view_script(
    script_filename: str,
    structure_filename: str,
    trajectory_filename: str,
    shown_frames: list[int],
    focus_frame: int,
    fragment: 'Selection',
    jumping_atoms: 'Selection',
    notes: list[str],
):
    """Write a VMD script to see some jumps.

    The shown frames are written to a small trajectory next to the script, in the same order.
    This way VMD does not have to read the whole trajectory to load frames which are far from each other.
    The view is centered in the fragment at the focus frame, which is an index of the shown frames.
    The fragment is shown in yellow licorice and the atoms of the bonds which change the most in CPK.
    """
    frames_filename = get_view_frames_filename(script_filename)
    with mdt.formats.XTCTrajectoryFile(trajectory_filename) as reader, \
        mdt.formats.XTCTrajectoryFile(frames_filename, 'w') as writer:
        for frame in shown_frames:
            reader.seek(frame)
            xyz, _, _, boxes = reader.read(n_frames=1)
            writer.write(xyz, box=boxes)
    commands = [
        f'mol new {{{relpath(structure_filename, dirname(abspath(script_filename)))}}} waitfor all',
        # The frame from the structure file is removed so only the shown frames remain
        'animate delete all',
        f'mol addfile {{{relpath(frames_filename, dirname(abspath(script_filename)))}}} type xtc waitfor all',
        'set main [molinfo top]',
        # Fragment
        'mol representation Licorice',
        'mol color ColorID 4',
        f'mol selection {{{fragment.to_vmd()}}}',
        'mol material Opaque',
        'mol addrep $main',
        # Atoms of the bonds which change the most
        'mol representation CPK',
        'mol color Name',
        f'mol selection {{{jumping_atoms.to_vmd()}}}',
        'mol addrep $main',
        # Center the view in the fragment and zoom in
        f'animate goto {focus_frame}',
        f'set fragment [atomselect $main {{{fragment.to_vmd()}}}]',
        'proc get_size {atoms} {',
        '    lassign [measure minmax $atoms] lowest highest',
        '    return [tcl::mathfunc::max {*}[vecsub $highest $lowest]]',
        '}',
        'display resetview',
        'molinfo $main set center_matrix [list [transoffset [vecscale -1 [measure center $fragment]]]]',
        f'set zoom [expr {{[get_size [atomselect $main all]] / max([get_size $fragment], {MIN_FOCUS_SIZE})}}]',
        'if {$zoom > 1} { scale by $zoom }',
    ]
    commands += [f'puts {{{note}}}' for note in notes]
    with open(script_filename, 'w') as script_file:
        script_file.write('\n'.join(commands) + '\n')


def display_rmsd_jumps_graph(data: list, title: str):
    """Display a graph to show the distribution of sudden jumps along the trajectory in the terminal itself."""
    if not is_terminal: return
    # Display a graph to show the distribution of sudden jumps along the trajectory
    plt.scatter(data)
    plt.title(title)
    plt.xlabel('Frame')
    plt.ylabel('RMSD jump')
    n_ticks = 5
    n_jumps = len(data)
    tickstep = math.ceil(n_jumps / n_ticks)
    xticks = [t+1 for t in range(0, n_jumps, tickstep)]
    xlabels = [str(t) for t in xticks]
    plt.xticks(xticks, xlabels)
    plt.show()


def check_trajectory_integrity_per_residue(
    input_structure_filename: str,
    input_trajectory_filename: str,
    structure: 'Structure',
    pbc_selection: 'Selection',
    mercy: list[str],
    trust: list[str],
    register: 'Register',
    # time_length : float,
    check_selection: str,
    # DANI: He visto saltos 'correctos' pasar de 11
    # DANI: He visto saltos 'incorrectos' no bajar de 14
    standard_deviations_cutoff: float):
    """Compute every residue RMSD to check if there are sudden jumps along the trajectory.

    HARDCODE: This function is not fully implemented but enabled manually for specific cases
    """
    # HARDCODE: The default value does not work for a single residue
    standard_deviations_cutoff = 12

    # Skip the test if we trust
    if TRAJECTORY_INTEGRITY_FLAG in trust:
        return True

    # Skip the test if it is already passed according to the register
    if register.tests.get(TRAJECTORY_INTEGRITY_FLAG, None):
        return True

    # Remove old warnings
    register.remove_warnings(TRAJECTORY_INTEGRITY_FLAG)

    # Parse the selection in VMD selection syntax
    parsed_selection = structure.select(check_selection, syntax='vmd')

    # If there is nothing to check then warn the user and stop here
    if not parsed_selection:
        raise Exception('WARNING: There are not atoms to be analyzed for the RMSD analysis')

    # Discard PBC residues from the selection to be checked
    parsed_selection -= pbc_selection

    # If there is nothing to check then warn the user and stop here
    if not parsed_selection:
        warn('There are no atoms to be analyzed for the RMSD checking after PBC substraction')
        register.update_test(TRAJECTORY_INTEGRITY_FLAG, 'na')
        return True

    # We must filter out residues which only have 1 atom (e.g. ions)
    # This is because sometimes pytraj does not return results for them and then the number of results and residues does not match
    # More info: https://github.com/Amber-MD/pytraj/issues/1580
    ion_atom_indices = []
    for residue in structure.residues:
        if len(residue.atom_indices) == 1:
            ion_atom_indices += residue.atom_indices
    ions_selection = structure.select_atom_indices(ion_atom_indices)
    parsed_selection -= ions_selection

    # Parse the selection to a pytraj mask
    pytraj_selection = parsed_selection.to_pytraj()

    # Calculate the residue indices of the overall structure remaining in the filtered trajectory
    residue_indices = structure.get_selection_residue_indices(parsed_selection)
    n_residues = len(residue_indices)

    print('Checking trajectory integrity per residue')

    # Parse the trajectory into pytraj and apply the mask
    # NEVER FORGET: The pytraj iterload does not accept a mask, but we apply the mask later in the analysis
    pt_trajectory = get_pytraj_trajectory(input_structure_filename, input_trajectory_filename, atom_selection=parsed_selection)

    # Make sure the expected output number of residues to match with the pytraj results
    # These numbers may not match when ions are included so we better check
    # NEVER FORGET: The pytraj TrajectoryIterator is not an iterator
    first_frame = pt_trajectory[0:1]
    # DANI: When the 'resname' argument is missing it prints "Error: Range::SetRange(None): Range is -1 for None"
    # DANI: However there is no problem and the analysis runs flawlessly
    # DANI: For this reason we call this function with no resname and then we remove the log
    data_sample = pt.rmsd_perres(first_frame, ref=first_frame, perres_mask=pytraj_selection)
    # We remove the previous error log
    delete_previous_log()
    # We remove the first result, which is meant to be the whole rmsd and whose key is 'RMSD_00001'
    del data_sample[0]
    if n_residues != len(data_sample):
        raise ValueError(f'Number of target residues ({n_residues}) does not match number of residues in data ({len(data_sample)})')

    # Saving all RMSD jumps may take a lot of memory
    # Instead we will store the sum of values and the maximum
    # This way we can caluclate the average value at the end and check if the maximum is too far from it
    rmsd_per_residue_per_frame = []

    # Add an extra breakline before the first log
    print()

    # Iterate trajectory frames
    previous_frame_trajectory = first_frame
    frame_number = 1
    for frame in pt_trajectory:
        # Update the current frame log
        reprint(f' Frame {frame_number}')
        # Set a pytraj trajectory out of a pytraj frame
        frame_trajectory = pt.Trajectory(top=pt_trajectory.top)
        frame_trajectory.append(frame)
        # Run the analysis in pytraj
        # The result data is a custom pytraj class: pytraj.datasets.datasetlist.DatasetList
        # This class has keys but its attributes can not be accessed through the key
        # They must be accessed thorugh the index
        # DANI: When the 'resname' argument is missing it prints "Error: Range::SetRange(None): Range is -1 for None"
        # DANI: However there is no problem and the analysis runs flawlessly
        # DANI: Adding resrage as a list/range was tried and did not work, only string works
        # DANI: Adding a string resrange however strongly impacts the speed when this function is called repeatedly
        # DANI: For this reason we call this function with no resname and then we remove the log
        rmsd_per_residue = pt.rmsd_perres(frame_trajectory, ref=previous_frame_trajectory, mask=pytraj_selection)
        # We remove the previous error log
        delete_previous_log()
        # We remove the first result, which is meant to be the whole rmsd and whose key is 'RMSD_00001'
        del rmsd_per_residue[0]
        # Check we have no NaNs
        if np.isnan(rmsd_per_residue[0][0]):
            raise ValueError(f'We are having NaNs at frame {frame_number}')
        # Add last values to the list
        rmsd_per_residue_per_frame.append(rmsd_per_residue)
        # rmsd_per_residue_per_frame[:, frame]
        # Now update data for every residue
        # for index, residue_rmsd in enumerate(rmsd_per_residue):
        #     current_rmsd = residue_rmsd[0]
        #     # Get the current residue rmsd data
        #     total_rmsd = rmsd_per_residue_per_frame[index]
        #     total_rmsd['accumulated'] += current_rmsd
        #     total_rmsd['maximum'] = max(total_rmsd['maximum'], current_rmsd)
        # Update previous coordinates
        previous_frame_trajectory = frame_trajectory
        # Update the frame_number
        frame_number += 1

    # If the trajectory has only 1 or 2 frames then there is no test to do
    n_jumps = len(rmsd_per_residue_per_frame)
    if n_jumps <= 1:
        register.update_test(TRAJECTORY_INTEGRITY_FLAG, True)
        return True

    # Keep the overall maximum z score, and its residue and frame for the logs
    overall_max_z_score = 0
    overall_max_z_score_frame = None
    overall_max_z_score_residue = None

    # Keep the overall maximum bypassed frames number
    overall_bypassed_frames = 0

    # Keep the overall count of residues with outliers
    overall_outliered_residues = 0

    # Add an extra breakline before the next log
    print()

    # Now check there are not sudden jumps for each residue separattely
    for residue_number in range(n_residues):
        reprint(f' Residue {residue_number+1}')
        # Get the rmsd jumps for each frame for this specific residue
        rmsd_jumps = [frame[residue_number] for frame in rmsd_per_residue_per_frame]

        # Get the maximum RMSD value and check it is a reasonable deviation from the average values
        # Otherwise, if it is an outlier, the test fails
        mean_rmsd_jump = np.mean(rmsd_jumps)
        stdv_rmsd_jump = np.std(rmsd_jumps)

        # First frames may not be perfectly equilibrated and thus have stronger RMSD jumps
        # For this reason we allow the first frames to bypass the check
        # As soon as one frame is below the cutoff the bypass is finished for the following frames
        # Count the number of bypassed frames and warn the user in case there are any
        bypassed_frames = 0

        # Capture outliers
        # If we capture more than 5 we stop searching
        outliers_count = 0
        max_z_score = 0
        max_z_score_frame = 0
        for i, rmsd_jump in enumerate(rmsd_jumps, 1):
            z_score = abs((rmsd_jump - mean_rmsd_jump) / stdv_rmsd_jump)
            # Keep track of the maixmum z score
            if z_score > max_z_score:
                max_z_score = z_score
                max_z_score_frame = i
            # If z score bypassed the limit then report it
            if z_score > standard_deviations_cutoff:
                # If there are as many bypassed frames as the index then it means no frame has passed the cutoff yet
                if i - 1 == bypassed_frames:
                    bypassed_frames += 1
                    continue
                # Otherwise we consider this as an outlier and thus the test has failed
                # However we keep checking just to find and report the highest outlier
                outliers_count += 1

        # Update the overall bypassed frames if we overcomed it
        if overall_bypassed_frames < bypassed_frames:
            overall_bypassed_frames = bypassed_frames

        # Update the overall max z score if we overcome it
        if max_z_score > overall_max_z_score:
            overall_max_z_score = max_z_score
            overall_max_z_score_frame = max_z_score_frame
            overall_max_z_score_residue = residue_number

        # If there were any outlier then add one to the overall count
        if outliers_count > 0:
            overall_outliered_residues += 1

    # Always print the overall maximum z score and its frames and residue
    overall_max_z_score_residue_label = pt_trajectory.top.residue(overall_max_z_score_residue)
    print(f' Maximum z score {overall_max_z_score} reported for residue {overall_max_z_score_residue_label} between frames {overall_max_z_score_frame} and {overall_max_z_score_frame + 1}')

    # If there were any outlier then the check has failed
    if overall_outliered_residues > 0:
        # Add a warning an return True since the test failed in case we have mercy
        message = 'RMSD check has failed: there may be sudden jumps along the trajectory'
        if TRAJECTORY_INTEGRITY_FLAG in mercy:
            register.add_warning(TRAJECTORY_INTEGRITY_FLAG, message)
            register.update_test(TRAJECTORY_INTEGRITY_FLAG, False)
            return False
        # Otherwise kill the process right away
        raise TestFailure(message)

    # Warn the user if we had bypassed frames
    if overall_bypassed_frames > 0:
        register.add_warning(TRAJECTORY_INTEGRITY_FLAG, f'First {overall_bypassed_frames} frames may be not equilibrated')

    print(' Test has passed successfully')
    register.update_test(TRAJECTORY_INTEGRITY_FLAG, True)
    return True
