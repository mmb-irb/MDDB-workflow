"""Secondary structure (DSSP) analysis.

The secondary structure of every protein residue is assigned along the trajectory by 'gmx dssp', the Gromacs
implementation of DSSP 4 (Gorelov et al. 2024, https://doi.org/10.1021/acs.jcim.3c01344).
Codes are those of gmx dssp: H (alpha helix), B (isolated beta bridge), E (strand), G (3-10 helix), I (pi helix),
P (polyproline II helix), S (bend), T (turn) and ~ (loop).
"""
from os import remove

from mddb_workflow.tools.get_reduced_trajectory import get_reduced_trajectory
from mddb_workflow.utils.auxiliar import save_json, ToolError
from mddb_workflow.utils.constants import OUTPUT_DSSP_FILENAME, DSSP_ANALYSIS_VERSION
from mddb_workflow.utils.gmx_spells import run_gromacs
from mddb_workflow.utils.type_hints import *

# Atoms a residue needs to be analysed
# Hydrogens are not needed since they are placed from the previous residue C and O atoms, as in DSSP (-hmode dssp)
# The O atom is not needed either: gmx dssp also assigns residues without it, such as C-terminal residues whose
# oxygens are named OT1 and OT2, and this keeps the bends and bridges of the residues next to them
DSSP_BACKBONE_ATOMS = {'N', 'CA', 'C'}
# gmx dssp writes this code between two residues where the backbone is broken (a gap or another chain)
BREAK_CODE = '='
# Maximum number of codes (frames x residues) in the output
# Big proteins get fewer frames so the output stays far below the 16 MiB the database accepts per analysis
MAXIMUM_CODES = 4_000_000


def dssp(
    structure: 'Structure',
    trajectory_file: 'File',
    output_directory: str,
    pbc_selection: 'Selection',
    cg_selection: 'Selection',
    snapshots: int,
    frames_limit: int = 1000,
):
    """Assign the secondary structure of every protein residue along the trajectory with gmx dssp.

    Residues in PBC, coarse grain residues and residues missing any of the N, CA or C atoms are not analysed.
    The output has one string per analysed frame, with one code per analysed residue.
    """
    # Set the residues to be analysed
    excluded_residue_indices = set(structure.get_selection_residue_indices(pbc_selection + cg_selection))
    protein_residue_indices = sorted(structure.get_selection_residue_indices(structure.select_protein()))
    residue_indices = []
    for residue_index in protein_residue_indices:
        if residue_index in excluded_residue_indices: continue
        atom_names = set(atom.name for atom in structure.residues[residue_index].atoms)
        if not DSSP_BACKBONE_ATOMS.issubset(atom_names): continue
        residue_indices.append(residue_index)
    if len(residue_indices) == 0:
        print(' No protein residues to run the analysis')
        return

    # Use a reduced trajectory with fewer frames for big proteins
    frames_limit = min(frames_limit, max(1, MAXIMUM_CODES // len(residue_indices)))
    reduced_trajectory_filepath, step, frames = get_reduced_trajectory(trajectory_file, snapshots, frames_limit)

    # Gromacs can not read mmCIF so we give it a PDB
    # Note that the whole structure is written so atom numbers match those in the trajectory
    structure_filepath = f'{output_directory}/.dssp_structure.pdb'
    structure.generate_pdb_file(structure_filepath, show_warnings=False, accept_limitations=True)
    # Write the residues to be analysed as an index group
    group_name = 'dssp'
    ndx_filepath = f'{output_directory}/.dssp.ndx'
    with open(ndx_filepath, 'w') as file:
        file.write(structure.select_residue_indices(residue_indices).to_ndx(group_name))

    # Run gmx dssp
    output_filepath = f'{output_directory}/.dssp.dat'
    run_gromacs(f'dssp -s {structure_filepath} -f {reduced_trajectory_filepath} -n {ndx_filepath} \
        -sel {group_name} -hmode dssp -o {output_filepath}')

    # Read the codes of every frame, one line per frame, and remove the backbone breaks
    with open(output_filepath, 'r') as file:
        frame_codes = [line.strip().replace(BREAK_CODE, '') for line in file if line.strip()]
    for path in [structure_filepath, ndx_filepath, output_filepath]:
        remove(path)
    if len(frame_codes) != frames:
        raise ToolError(f'gmx dssp returned {len(frame_codes)} frames while {frames} frames were expected')
    for codes in frame_codes:
        if len(codes) != len(residue_indices):
            raise ToolError(f'gmx dssp returned {len(codes)} residues while {len(residue_indices)} residues were expected')

    # Export the analysis in json format
    output = {
        'start': 0,
        'step': step,
        'residues': residue_indices,
        'frames': frame_codes,
        'version': DSSP_ANALYSIS_VERSION,
    }
    save_json(output, f'{output_directory}/{OUTPUT_DSSP_FILENAME}')
