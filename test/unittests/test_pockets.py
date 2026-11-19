"""Helpers of the pockets analysis: pocket files, mdpocket outputs and the pocket volume."""
from math import pi

import numpy as np
import pytest

from mddb_workflow.analyses.pockets import write_pocket_pdb, read_alpha_spheres, read_first_frame_atoms
from mddb_workflow.analyses.pockets import get_alpha_spheres_volume, VOLUME_RADIUS_CORRECTION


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
