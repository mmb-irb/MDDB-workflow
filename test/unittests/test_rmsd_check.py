"""Trajectory integrity test (sudden RMSD jumps)."""
from types import SimpleNamespace
import mdtraj as mdt
import numpy as np
import pytest
from mddb_workflow.analyses.rmsd_check import check_trajectory_integrity
from mddb_workflow.utils.auxiliar import TestFailure
from mddb_workflow.utils.selections import Selection
from mddb_workflow.utils.structures import Structure

WATERS = 1000
FRAMES = 400
# Odd frame in the middle of the trajectory
ODD_FRAME = 200


def write_rigid_waters(filename: str, odd_frame_change: str) -> Structure:
    """Write a trajectory of rigid waters which move and rotate at random, so their bonds change only by the xtc rounding.

    The odd frame has more rounding noise ('noise') or a hydrogen far from its oxygen ('broken').
    Return the structure with the water bonds.
    """
    rng = np.random.default_rng(0)
    angle = np.radians(104.52)
    water = np.array([[0, 0, 0], [0.09572, 0, 0], [0.09572 * np.cos(angle), 0.09572 * np.sin(angle), 0]])
    positions = np.empty((FRAMES, WATERS * 3, 3), dtype=np.float32)
    for frame in range(FRAMES):
        rotations = np.linalg.qr(rng.normal(size=(WATERS, 3, 3)))[0]
        centers = rng.uniform(1, 9, size=(WATERS, 1, 3))
        positions[frame] = (centers + water @ rotations.transpose(0, 2, 1)).reshape(-1, 3)
    if odd_frame_change == 'noise':
        positions[ODD_FRAME] += rng.uniform(-0.0005, 0.0005, size=positions[ODD_FRAME].shape)
    if odd_frame_change == 'broken':
        positions[ODD_FRAME, 1] += 0.5
    boxes = np.repeat(np.diag([10, 10, 10]).astype(np.float32)[np.newaxis], FRAMES, axis=0)
    with mdt.formats.XTCTrajectoryFile(filename, 'w') as writer:
        writer.write(positions, box=boxes)
    lines = []
    for atom_index in range(WATERS * 3):
        residue_number, atom_name = atom_index // 3 + 1, ['O', 'H1', 'H2'][atom_index % 3]
        lines.append(f'ATOM  {atom_index + 1:5d}  {atom_name:<3} HOH A{residue_number:4d}    '
            f'{0:8.3f}{0:8.3f}{0:8.3f}  1.00  0.00           {atom_name[0]}')
    structure = Structure.from_pdb('\n'.join(lines) + '\n')
    structure.bonds = [[index + 1, index + 2] if index % 3 == 0 else [index - index % 3] for index in range(WATERS * 3)]
    return structure


@pytest.mark.parametrize('odd_frame_change, fails', [('noise', False), ('broken', True)])
def test_rounding_noise_is_not_a_jump(tmp_path, monkeypatch, odd_frame_change, fails):
    """A frame whose bonds differ from the rest less than the xtc precision passes, though its z-score is high."""
    monkeypatch.chdir(tmp_path)
    structure = write_rigid_waters('trajectory.xtc', odd_frame_change)
    register = SimpleNamespace(tests={}, remove_warnings=lambda tag: None, update_test=lambda tag, value: None)
    arguments = dict(input_structure_filename='structure.pdb', input_trajectory_filename='trajectory.xtc',
        view_script_filename='jump.tcl', structure=structure, pbc_selection=Selection(list(range(WATERS * 3))),
        mercy=[], trust=[], register=register, check_selection='all', standard_deviations_cutoff=9,
        update_image=lambda: False, snapshots=FRAMES, md_index=0, skipped_frames=0)
    if fails:
        with pytest.raises(TestFailure, match='RMSD check has failed'):
            check_trajectory_integrity(**arguments)
    else:
        assert check_trajectory_integrity(**arguments)


MOLECULES = 20
BOX_SIZE = 10


def write_drifting_molecules(filename: str, jump: bool) -> Structure:
    """Write a trajectory of rigid molecules not under PBC which drift slowly and rotate, all of them in the same box.

    If jump is set then one molecule is moved a whole box vector in the odd frame and comes back in the next one.
    This is an imaging problem: with the closest periodic image the molecule would be in the same place.
    Return the structure with the bonds of every molecule.
    """
    rng = np.random.default_rng(0)
    angle = np.radians(104.52)
    molecule = np.array([[0, 0, 0], [0.09572, 0, 0], [0.09572 * np.cos(angle), 0.09572 * np.sin(angle), 0]])
    centers = rng.uniform(3, 7, size=(MOLECULES, 1, 3)) + np.cumsum(rng.normal(scale=0.02, size=(FRAMES, MOLECULES, 1, 3)), axis=0)
    # Molecules rotate at random, as the waters above, so their bonds change only by the xtc rounding
    rotations = np.linalg.qr(rng.normal(size=(FRAMES, MOLECULES, 3, 3)))[0]
    positions = (centers + molecule @ rotations.transpose(0, 1, 3, 2)).reshape(FRAMES, MOLECULES * 3, 3).astype(np.float32)
    if jump: positions[ODD_FRAME, 6:9, 0] += BOX_SIZE
    boxes = np.repeat(np.diag([BOX_SIZE] * 3).astype(np.float32)[np.newaxis], FRAMES, axis=0)
    with mdt.formats.XTCTrajectoryFile(filename, 'w') as writer:
        writer.write(positions, box=boxes)
    lines = []
    for atom_index in range(MOLECULES * 3):
        residue_number, atom_name = atom_index // 3 + 1, ['C1', 'C2', 'C3'][atom_index % 3]
        lines.append(f'ATOM  {atom_index + 1:5d}  {atom_name:<3} MOL A{residue_number:4d}    '
            f'{0:8.3f}{0:8.3f}{0:8.3f}  1.00  0.00           C')
    structure = Structure.from_pdb('\n'.join(lines) + '\n')
    structure.bonds = [[index + 1, index + 2] if index % 3 == 0 else [index - index % 3] for index in range(MOLECULES * 3)]
    return structure


@pytest.mark.parametrize('jump, fails', [(False, False), (True, True)])
def test_box_jump_of_a_molecule(tmp_path, monkeypatch, jump, fails):
    """A molecule not under PBC which jumps a whole box vector fails, though its periodic image does not move."""
    monkeypatch.chdir(tmp_path)
    structure = write_drifting_molecules('trajectory.xtc', jump)
    register = SimpleNamespace(tests={}, remove_warnings=lambda tag: None, update_test=lambda tag, value: None, add_warning=lambda *args, **kwargs: None)
    arguments = dict(input_structure_filename='structure.pdb', input_trajectory_filename='trajectory.xtc',
        view_script_filename='jump.tcl', structure=structure, pbc_selection=Selection([]),
        mercy=[], trust=[], register=register, check_selection='all', standard_deviations_cutoff=9,
        update_image=lambda: False, snapshots=FRAMES, md_index=0, skipped_frames=0)
    if fails:
        with pytest.raises(TestFailure, match='RMSD check has failed'):
            check_trajectory_integrity(**arguments)
    else:
        assert check_trajectory_integrity(**arguments)
