"""Helpers of the pockets analysis: pocket files, mdpocket outputs and the pocket volume."""
import os
from math import pi

import numpy as np
import pytest

import mddb_workflow.analyses.pockets as pockets_module
from mddb_workflow.analyses.pockets import write_pocket_pdb, read_alpha_spheres, read_first_frame_atoms
from mddb_workflow.analyses.pockets import read_finished_mdpocket_run, split_union_pocket
from mddb_workflow.analyses.pockets import get_frame_chunks, get_mdpocket_processes
from mddb_workflow.analyses.pockets import get_alpha_spheres_volume, get_volume_box, VOLUME_RADIUS_CORRECTION
from mddb_workflow.utils.auxiliar import get_available_memory, ToolError

# Example lines of mdpocket outputs
ALPHA_SPHERE_LINE = 'ATOM      0    C STP     4    {:8.3f}{:8.3f}{:8.3f}    0.00   {:6.2f}\n'
ATOM_LINE = 'ATOM  {:5d}    O GLY A  13    {:8.3f}{:8.3f}{:8.3f}  0.94  0.00           O 0\n'


def sphere_volume(radius: float) -> float:
    return 4 / 3 * pi * radius ** 3


@pytest.mark.unit_int
class TestAlphaSpheresVolume:
    """The volume follows fpocket: alpha sphere radii are corrected by -1.6 Å before measuring them."""

    def test_no_spheres(self):
        assert get_alpha_spheres_volume(np.zeros((0, 3)), np.zeros(0), np.random.default_rng(0)) == 0.0

    def test_one_sphere(self):
        radius = 4.0
        volume = get_alpha_spheres_volume(np.array([[10.0, -5.0, 3.0]]), np.array([radius]), np.random.default_rng(0))
        assert volume == pytest.approx(sphere_volume(radius + VOLUME_RADIUS_CORRECTION), rel=0.05)

    def test_overlapping_spheres(self):
        """Two spheres of corrected radius r whose centers are r apart: their union is 2 spheres minus a lens."""
        r = 3.0
        radii = np.array([r, r]) - VOLUME_RADIUS_CORRECTION
        centers = np.array([[0.0, 0.0, 0.0], [r, 0.0, 0.0]])
        lens = pi * (4 * r + r) * (2 * r - r) ** 2 / 12
        volume = get_alpha_spheres_volume(centers, radii, np.random.default_rng(1))
        assert volume == pytest.approx(2 * sphere_volume(r) - lens, rel=0.05)

    def test_repeated_spheres(self):
        """A repeated sphere does not change the volume."""
        centers = np.array([[1.0, 2.0, 3.0], [4.0, 2.0, 3.0]])
        radii = np.array([4.5, 4.0])
        single = get_alpha_spheres_volume(centers, radii, np.random.default_rng(2))
        repeated = get_alpha_spheres_volume(centers[[0, 0, 1]], radii[[0, 0, 1]], np.random.default_rng(2))
        assert single == repeated

    def test_reproducible(self):
        centers = np.random.default_rng(3).uniform(0, 8, (50, 3))
        radii = np.random.default_rng(4).uniform(3.4, 6.2, 50)
        first = get_alpha_spheres_volume(centers, radii, np.random.default_rng(5))
        second = get_alpha_spheres_volume(centers, radii, np.random.default_rng(5))
        assert first == second


@pytest.mark.unit_int
def test_write_pocket_pdb(tmp_path):
    """Grid points are written as atoms, in 'z', then 'y', then 'x' order, and returned as written."""
    path = tmp_path / 'pocket.pdb'
    # Grid of 2 x 3 x 4 points: index = x*12 + y*4 + z
    coordinates = write_pocket_pdb(str(path), {13, 0, 1}, (-4.65, 0.21, 10.5), (2, 3, 4))
    assert path.read_text() == (
        'ATOM      1  C   PTH     1       -4.65    0.21    10.5  0.00  0.00\n'
        'ATOM      2  C   PTH     1       -4.65    0.21    11.5  0.00  0.00\n'
        'ATOM      3  C   PTH     1       -3.65    0.21    11.5  0.00  0.00\n'
    )
    assert coordinates.tolist() == [[-4.65, 0.21, 10.5], [-4.65, 0.21, 11.5], [-3.65, 0.21, 11.5]]


@pytest.mark.unit_int
def test_read_alpha_spheres(tmp_path):
    """Frames end with ENDMDL, may be empty, and repeated spheres are removed."""
    path = tmp_path / 'union_mdpocket.pdb'
    path.write_text(
        'ATOM      0    C STP     4      35.386  22.432  34.989    0.00     3.83\n'
        'ATOM      1    C STP     4      35.386  22.432  34.989    0.00     3.83\n'
        'ATOM      2    O STP     4      35.566  21.578  33.075    0.00     4.55\n'
        'ENDMDL\n\n'
        'ENDMDL\n\n'
        # Numbers over 99999 are written in hexadecimal
        'ATOM  186a0    C STP     7    -100.123  -1.000   0.500    0.00     6.20\n'
        'ENDMDL\n\n'
    )
    frames = read_alpha_spheres(str(path))
    assert len(frames) == 3
    centers, radii = frames[0]
    assert centers.tolist() == [[35.386, 22.432, 34.989], [35.566, 21.578, 33.075]]
    assert radii.tolist() == [3.83, 4.55]
    assert frames[1][0].shape == (0, 3)
    assert frames[2][0].tolist() == [[-100.123, -1.0, 0.5]]
    assert frames[2][1].tolist() == [6.2]


@pytest.mark.unit_int
def test_read_first_frame_atoms(tmp_path):
    path = tmp_path / 'union_mdpocket_atoms.pdb'
    path.write_text(
        'MODEL        0\n'
        'ATOM    207    O GLY A  13      31.120  30.520  35.550  0.94  0.00           O 0\n'
        'ATOM    211   HA VAL A  14      31.050  27.800  35.120  0.00  0.00           H 0\n'
        'ENDMDL\n'
        'MODEL        1\n'
        'ATOM    207    O GLY A  13      31.000  30.000  35.000  0.94  0.00           O 0\n'
        'ENDMDL\n'
    )
    numbers, coordinates = read_first_frame_atoms(str(path))
    assert numbers == [207, 211]
    assert coordinates.tolist() == [[31.12, 30.52, 35.55], [31.05, 27.8, 35.12]]


def fpocket_volume_box(centers: np.ndarray, radii: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """The volume box as fpocket get_verts_volume_ptr builds it, sphere by sphere."""
    low = centers - radii[:, None] + VOLUME_RADIUS_CORRECTION
    high = centers + radii[:, None] + VOLUME_RADIUS_CORRECTION
    box_min, box_max = low[0].copy(), high[0].copy()
    for i in range(1, len(centers)):
        for axis in range(3):
            if box_min[axis] > low[i, axis]:
                box_min[axis] = low[i, axis]
            elif box_max[axis] < high[i, axis]:
                box_max[axis] = high[i, axis]
    return box_min, box_max


@pytest.mark.unit_int
class TestVolumeBox:
    def test_random_spheres(self):
        rng = np.random.default_rng(6)
        for count in [1, 2, 5, 50, 500]:
            centers = rng.uniform(-20, 20, (count, 3))
            radii = rng.uniform(3.4, 6.2, count)
            box_min, box_max = get_volume_box(centers, radii)
            expected_min, expected_max = fpocket_volume_box(centers, radii)
            assert box_min.tolist() == expected_min.tolist()
            assert box_max.tolist() == expected_max.tolist()

    def test_sphere_lowering_the_minimum_does_not_raise_the_maximum(self):
        """A big sphere around a small one lowers the minimum, so fpocket does not use it for the maximum."""
        centers = np.array([[0.0, 0.0, 0.0], [0.0, 0.0, 0.0]])
        radii = np.array([3.5, 6.0])
        box_min, box_max = get_volume_box(centers, radii)
        assert box_min.tolist() == [-6.0 - 1.6] * 3
        assert box_max.tolist() == [3.5 - 1.6] * 3
        assert box_max.tolist() == fpocket_volume_box(centers, radii)[1].tolist()


@pytest.mark.unit_int
@pytest.mark.parametrize('frames, chunks, expected', [
    (40, 1, [(0, 40)]),
    (40, 2, [(0, 20), (20, 40)]),
    (5, 16, [(0, 1), (1, 2), (2, 3), (3, 4), (4, 5)]),
    (3, 2, [(0, 2), (2, 3)]),
    (1, 0, [(0, 1)]),
])
def test_get_frame_chunks(frames, chunks, expected):
    assert get_frame_chunks(frames, chunks) == expected


@pytest.mark.unit_int
def test_frame_chunks_cover_all_frames():
    for frames in range(1, 120):
        for chunks in range(1, 70):
            bounds = get_frame_chunks(frames, chunks)
            assert bounds[0][0] == 0 and bounds[-1][1] == frames
            assert all(end > start for start, end in bounds)
            assert all(previous[1] == following[0] for previous, following in zip(bounds, bounds[1:]))


@pytest.mark.unit_int
class TestMdpocketProcesses:
    """One mdpocket run per CPU, as long as there is memory for all of them."""

    def test_limited_by_cpus(self, monkeypatch):
        monkeypatch.setattr(pockets_module, 'get_available_cpus', lambda: 4)
        monkeypatch.setattr(pockets_module, 'get_available_memory', lambda: 64 * 1024 ** 3)
        assert get_mdpocket_processes(25000, 100) == 4

    def test_limited_by_frames(self, monkeypatch):
        monkeypatch.setattr(pockets_module, 'get_available_cpus', lambda: 64)
        monkeypatch.setattr(pockets_module, 'get_available_memory', lambda: 64 * 1024 ** 3)
        assert get_mdpocket_processes(25000, 5) == 5

    def test_limited_by_memory(self, monkeypatch):
        monkeypatch.setattr(pockets_module, 'get_available_cpus', lambda: 64)
        run_memory = pockets_module.MDPOCKET_MEMORY_BASE + pockets_module.MDPOCKET_MEMORY_PER_ATOM * 25000
        monkeypatch.setattr(pockets_module, 'get_available_memory', lambda: 3 * run_memory + 1)
        assert get_mdpocket_processes(25000, 100) == 3

    def test_at_least_one(self, monkeypatch):
        monkeypatch.setattr(pockets_module, 'get_available_cpus', lambda: 8)
        monkeypatch.setattr(pockets_module, 'get_available_memory', lambda: 0)
        assert get_mdpocket_processes(25000, 100) == 1

    def test_unknown_memory(self, monkeypatch):
        monkeypatch.setattr(pockets_module, 'get_available_cpus', lambda: 8)
        monkeypatch.setattr(pockets_module, 'get_available_memory', lambda: None)
        assert get_mdpocket_processes(25000, 100) == 8


@pytest.mark.unit_int
def test_available_memory_follows_slurm(monkeypatch):
    """The memory requested to SLURM limits the available memory, minus what this process uses."""
    monkeypatch.delenv('SLURM_MEM_PER_CPU', raising=False)
    monkeypatch.setenv('SLURM_MEM_PER_NODE', '100000')
    memory = get_available_memory()
    assert memory is not None and 0 < memory < 100000 * 1024 ** 2
    monkeypatch.setenv('SLURM_MEM_PER_NODE', '1')
    assert get_available_memory() == 0
    # --mem=0 requests all the memory in the node, so it sets no limit of its own
    monkeypatch.setenv('SLURM_MEM_PER_NODE', '0')
    memory = get_available_memory()
    assert memory is None or memory > 0


def write_mdpocket_run(prefix: str, frames: list[list[tuple]], atoms: list[tuple]):
    """Write the alpha spheres and atoms files of a 'selected pocket' mdpocket run."""
    with open(prefix + '_mdpocket.pdb', 'w') as file:
        for spheres in frames:
            for sphere in spheres:
                file.write(ALPHA_SPHERE_LINE.format(*sphere))
            file.write('ENDMDL\n\n')
    with open(prefix + '_mdpocket_atoms.pdb', 'w') as file:
        for model in range(len(frames)):
            file.write(f'MODEL        {model}\n')
            for number, x, y, z in atoms:
                file.write(ATOM_LINE.format(number, x, y, z))
            file.write('ENDMDL\n')


@pytest.mark.unit_int
class TestFinishedMdpocketRun:
    frames = [[(1.0, 2.0, 3.0, 4.0)], [], [(1.5, 2.0, 3.0, 4.5), (2.0, 2.0, 3.0, 5.0)]]
    atoms = [(10, 1.0, 1.0, 1.0)]

    def test_finished(self, tmp_path):
        prefix = str(tmp_path / 'union_0-3')
        write_mdpocket_run(prefix, self.frames, self.atoms)
        alpha_spheres = read_finished_mdpocket_run(prefix, 3)
        assert [len(radii) for _, radii in alpha_spheres] == [1, 0, 2]

    def test_missing(self, tmp_path):
        assert read_finished_mdpocket_run(str(tmp_path / 'union_0-3'), 3) is None

    def test_missing_frames(self, tmp_path):
        prefix = str(tmp_path / 'union_0-3')
        write_mdpocket_run(prefix, self.frames[:2], self.atoms)
        assert read_finished_mdpocket_run(prefix, 3) is None

    def test_interrupted_in_the_middle_of_a_line(self, tmp_path):
        """A run killed while writing ends with half a line, which must not break the reading."""
        prefix = str(tmp_path / 'union_0-3')
        write_mdpocket_run(prefix, self.frames, self.atoms)
        path = prefix + '_mdpocket.pdb'
        content = open(path).read()
        cut = content.rindex('ENDMDL')
        with open(path, 'w') as file:
            file.write(content[:cut - 20])
        assert read_finished_mdpocket_run(prefix, 3) is None
        assert len(read_alpha_spheres(path)) == 2

    def test_no_atoms(self, tmp_path):
        prefix = str(tmp_path / 'union_0-3')
        write_mdpocket_run(prefix, self.frames, self.atoms)
        with open(prefix + '_mdpocket_atoms.pdb', 'w') as file:
            file.write('MODEL        0\n')
        assert read_finished_mdpocket_run(prefix, 3) is None


@pytest.mark.unit_int
def test_split_union_pocket():
    """Atoms within 4 Å of the pocket in the first frame and alpha spheres within 1 Å of it, as mdpocket does."""
    pocket = np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]])
    atom_numbers = [5, 3, 8, 9]
    # Atoms at 3.9 Å and 4.1 Å from the last pocket point, at 4 Å from the first one and far away
    atom_coordinates = np.array([[4.9, 0.0, 0.0], [5.1, 0.0, 0.0], [0.0, 4.0, 0.0], [20.0, 0.0, 0.0]])
    frames = [
        # A sphere within 1 Å of the pocket and one at 1.2 Å, which belongs to another pocket
        (np.array([[0.0, 0.9, 0.0], [-1.2, 0.0, 0.0]]), np.array([4.0, 4.0])),
        # No alpha spheres at all
        (np.zeros((0, 3)), np.zeros(0)),
        # Only alpha spheres of other pockets
        (np.array([[10.0, 0.0, 0.0]]), np.array([4.0])),
    ]
    atoms, volumes = split_union_pocket(pocket, atom_numbers, atom_coordinates, frames, np.random.default_rng(0))
    assert atoms == [5, 8]
    expected = get_alpha_spheres_volume(frames[0][0][:1], frames[0][1][:1], np.random.default_rng(0))
    assert volumes == [round(expected, 2), 0.0, 0.0]


@pytest.mark.unit_int
def test_failure_restores_directory(tmp_path, monkeypatch):
    """The analysis runs from the MD directory: a failure must not leave us there, nor the structure for mdpocket."""
    md_directory = tmp_path / 'md'
    md_directory.mkdir()

    def failing_analysis(*args):
        os.chdir(md_directory)
        (md_directory / pockets_module.MDPOCKET_STRUCTURE_FILENAME).write_text('ATOM\n')
        raise ToolError('mdpocket failed')
    monkeypatch.setattr(pockets_module, 'analyze_pockets_from_md_directory', failing_analysis)
    current_directory = os.getcwd()
    with pytest.raises(ToolError):
        pockets_module.pockets(None, None, str(md_directory / 'pockets'), None, 10)
    assert os.getcwd() == current_directory
    assert not (md_directory / pockets_module.MDPOCKET_STRUCTURE_FILENAME).exists()
