"""Trajectory integrity test (sudden RMSD jumps)."""
from types import SimpleNamespace
import mdtraj as mdt
import numpy as np
import pytest
from mddb_workflow.analyses.rmsd_check import MoleculeJumpFinder, check_trajectory_integrity, find_time_jumps, scale_cutoff, scale_molecule_jump_cutoff
from mddb_workflow.utils.auxiliar import TestFailure
from mddb_workflow.utils.selections import Selection
from mddb_workflow.utils.structures import Structure

WATERS = 1000
FRAMES = 400
# Odd frame in the middle of the trajectory
ODD_FRAME = 200


def write_rigid_waters(filename: str, odd_frame_change: str) -> Structure:
    """Write a trajectory of rigid waters which move and rotate at random, so their bonds change only by the xtc rounding.

    The odd frame has more rounding noise ('noise'), a bond a bit strained ('strained') or a single bond stretched beyond what bonds do ('broken').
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
    if odd_frame_change == 'strained':
        positions[ODD_FRAME, 1] += 0.02
    if odd_frame_change == 'broken':
        bond = positions[ODD_FRAME, 1] - positions[ODD_FRAME, 0]
        positions[ODD_FRAME, 1] += 0.15 * bond / np.linalg.norm(bond)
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


@pytest.mark.parametrize('odd_frame_change, fails', [('noise', False), ('strained', False), ('broken', True)])
def test_rounding_noise_is_not_a_jump(tmp_path, monkeypatch, odd_frame_change, fails):
    """A frame whose bonds change more than in the rest, but not enough to be an artifact, passes though its z-score is high."""
    monkeypatch.chdir(tmp_path)
    structure = write_rigid_waters('trajectory.xtc', odd_frame_change)
    register = SimpleNamespace(tests={}, remove_warnings=lambda tag: None, update_test=lambda tag, value: None)
    arguments = dict(input_structure_filename='structure.pdb', input_trajectory_filename='trajectory.xtc',
        view_script_filename='jump.tcl', structure=structure, pbc_selection=Selection(list(range(WATERS * 3))),
        mercy=[], trust=[], register=register, check_selection='all', standard_deviations_cutoff=9,
        update_image=lambda: False, snapshots=FRAMES, framestep=0.01, md_index=0, skipped_frames=0)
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
        update_image=lambda: False, snapshots=FRAMES, framestep=0.01, md_index=0, skipped_frames=0)
    if fails:
        with pytest.raises(TestFailure, match='RMSD check has failed'):
            check_trajectory_integrity(**arguments)
    else:
        assert check_trajectory_integrity(**arguments)


# Truncated octahedral box, turned as in fitted trajectories
OCTAHEDRAL_BOX = np.array([[6, 0, 0], [-2, 5.66, 0], [-2, -2.83, 4.9]])


@pytest.mark.parametrize('case, expected_jumps', [
    ('flexible', []), ('one frame', [100, 101]), ('permanent', [100]), ('split', []), ('free ligand', [])])
def test_box_jump_finder(case, expected_jumps):
    """Only whole molecules moving a box vector are jumps: neither flexible ends, molecules split by the boundaries nor fast ligands."""
    rng = np.random.default_rng(0)
    length = 20
    strand = np.array([(0.15 * i, 0, 0) for i in range(length)])
    fragments = [Selection(list(range(length))), Selection(list(range(length, 2 * length)))]
    structure = SimpleNamespace(bonds=[[other for other in (atom - 1, atom + 1) if 0 <= other < 2 * length and other // length == atom // length]
        for atom in range(2 * length)])
    finder = MoleculeJumpFinder(fragments, structure, 1)
    for frame in range(200):
        # The box turns in every frame, so a molecule left in another image would move all the time and not only once
        box = OCTAHEDRAL_BOX
        if case != 'permanent': box = box @ np.linalg.qr(rng.normal(size=(3, 3)))[0]
        other_strand = strand + [0, 0.5, 0] + rng.normal(scale=0.05, size=3)
        # The end of the molecule moves a lot from time to time
        if rng.random() < 0.05: other_strand[:5] += rng.normal(scale=0.5, size=3)
        if case == 'one frame' and frame == 100: other_strand += box[1]
        if case == 'permanent' and frame >= 100: other_strand += box[2]
        if case == 'split' and frame % 2: other_strand[10:] += box[0]
        if case == 'free ligand': other_strand += rng.normal(scale=1.5, size=3)
        finder.add_frame(np.concatenate([strand, other_strand]), box)
    assert list(finder.find_jumps()[0]) == expected_jumps


@pytest.mark.parametrize('framestep, cutoff', [(None, 9), (0.001, 9), (0.01, 9), (0.1, 10), (1, 11)])
def test_cutoff_increases_with_framestep(framestep, cutoff):
    """The z-score cutoff increases by 1 with every order of magnitude of the framestep, starting from 10 ps."""
    assert scale_cutoff(9, framestep) == pytest.approx(cutoff)


@pytest.mark.parametrize('times, expected_jumps', [
    (np.arange(100) * 10, []),
    # Joined trajectories
    (np.concatenate([np.arange(50), np.arange(50)]) * 1000, [50]),
    # Missing frames
    (np.concatenate([np.arange(50), np.arange(80, 130)]) * 10, [50]),
    # Rounded times of a very long trajectory
    (np.arange(100) * 10 + 5e8, []),
    # Times which were never set
    (np.zeros(100), [])])
def test_find_time_jumps(times, expected_jumps):
    """Time jumps are found, but not the rounding of times."""
    assert find_time_jumps(times.astype(np.float32)) == expected_jumps


def test_time_jumps_are_only_logged(tmp_path, monkeypatch, capsys):
    """Time jumps do not make the test fail and they are not saved in the register, which would reach the database."""
    monkeypatch.chdir(tmp_path)
    structure = write_rigid_waters('trajectory.xtc', 'noise')
    with mdt.formats.XTCTrajectoryFile('trajectory.xtc') as reader: positions, _, _, boxes = reader.read()
    times = np.concatenate([np.arange(FRAMES // 2), np.arange(FRAMES - FRAMES // 2)]).astype(np.float32)
    with mdt.formats.XTCTrajectoryFile('joined.xtc', 'w') as writer: writer.write(positions, time=times, box=boxes)
    # Adding any warning to this register would crash
    register = SimpleNamespace(tests={}, remove_warnings=lambda tag: None, update_test=lambda tag, value: None)
    assert check_trajectory_integrity(input_structure_filename='structure.pdb', input_trajectory_filename='joined.xtc',
        view_script_filename='jump.tcl', structure=structure, pbc_selection=Selection(list(range(WATERS * 3))),
        mercy=[], trust=[], register=register, check_selection='all', standard_deviations_cutoff=9,
        update_image=lambda: False, snapshots=FRAMES, framestep=1, md_index=0, skipped_frames=0)
    output = capsys.readouterr().out
    assert 'There are 1 sudden time jumps' in output
    assert 'Z-score cutoff: 11' in output


def test_box_jump_finder_molecule_left_away():
    """A molecule left boxes away in a turning box moves a lot in every frame, but its first jump must be found anyway."""
    rng = np.random.default_rng(0)
    fragments = [Selection([0, 1]), Selection([2, 3])]
    finder = MoleculeJumpFinder(fragments, SimpleNamespace(bonds=[[1], [0], [3], [2]]), 1)
    for frame in range(200):
        box = OCTAHEDRAL_BOX @ np.linalg.qr(rng.normal(size=(3, 3)))[0]
        positions = np.array([[0, 0, 0], [0.15, 0, 0], [0, 0.5, 0], [0.15, 0.5, 0]])
        positions[2:] += rng.normal(scale=0.05, size=3)
        if frame >= 20: positions[2:] += box[0] * 3
        finder.add_frame(positions, box)
    assert finder.find_jumps()[0][0] == 20


@pytest.mark.parametrize('framestep, cutoff', [(None, 3), (0.001, 1), (0.01, 1), (0.1, 2), (1, 3), (10, 4)])
def test_molecule_jump_cutoff_increases_with_framestep(framestep, cutoff):
    """Molecules may move more with every order of magnitude of the framestep. If it is missing then we use the cutoff of 1 ns."""
    assert scale_molecule_jump_cutoff(framestep) == pytest.approx(cutoff)


@pytest.mark.parametrize('jump_probability', [0.005, 0.1, 0.5, 1])
@pytest.mark.parametrize('case', ['bond', 'molecule'])
def test_repeated_jumps_with_no_box(tmp_path, monkeypatch, capsys, case, jump_probability):
    """Jumps are caught whatever their number, though with many jumps they do not stand out in the z-score."""
    monkeypatch.chdir(tmp_path)
    rng = np.random.default_rng(0)
    molecule_length, molecules = 50, 2
    atom_count = molecule_length * molecules
    line = np.arange(molecule_length)[:, np.newaxis] * [0.15, 0, 0]
    is_away = np.cumsum(rng.random(FRAMES) < jump_probability) % 2 == 1
    positions = np.empty((FRAMES, atom_count, 3), dtype=np.float32)
    for frame in range(FRAMES):
        positions[frame] = np.concatenate([line, line + [0, 1, 0]]) + rng.normal(scale=0.003, size=(atom_count, 3))
        # Either half of the second molecule or the whole molecule moves away
        first_atom = molecule_length + (molecule_length // 2 if case == 'bond' else 0)
        if is_away[frame]: positions[frame, first_atom:] += [0, 6, 0]
    assert is_away.any()
    with mdt.formats.XTCTrajectoryFile('trajectory.xtc', 'w') as writer: writer.write(positions)
    lines = [f'ATOM  {atom + 1:5d}  C   UNK {"AB"[atom // molecule_length]}{atom % molecule_length + 1:4d}    '
        f'{0:8.3f}{0:8.3f}{0:8.3f}  1.00  0.00           C' for atom in range(atom_count)]
    structure = Structure.from_pdb('\n'.join(lines) + '\n')
    structure.bonds = [[other for other in (atom - 1, atom + 1) if 0 <= other < atom_count and other // molecule_length == atom // molecule_length]
        for atom in range(atom_count)]
    register = SimpleNamespace(tests={}, remove_warnings=lambda tag: None, update_test=lambda tag, value: None)
    with pytest.raises(TestFailure, match='RMSD check has failed'):
        check_trajectory_integrity(input_structure_filename='structure.pdb', input_trajectory_filename='trajectory.xtc',
            view_script_filename='jump.tcl', structure=structure, pbc_selection=Selection([]),
            mercy=[], trust=[], register=register, check_selection='all', standard_deviations_cutoff=9,
            update_image=lambda: False, snapshots=FRAMES, framestep=1, md_index=0, skipped_frames=0)
    jumps_count = np.count_nonzero(np.diff(is_away))
    expected = f'changes more than 10 Å in {jumps_count} frames' if case == 'bond' else f'Whole molecules jump in {jumps_count} frames'
    assert expected in capsys.readouterr().out
