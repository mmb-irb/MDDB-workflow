"""Area per lipid: periodic 2D Voronoi tessellations of the leaflets with protein seeds, and the analysis maps."""
import json
import os
import MDAnalysis as mda
import numpy as np
import pytest
from MDAnalysis.coordinates.memory import MemoryReader
from mddb_workflow.analyses import area_per_lipid_kernel as kernel
from mddb_workflow.analyses.area_per_lipid import area_per_lipid, GRID_POINTS
from mddb_workflow.utils.constants import OUTPUT_APL_FILENAME

pytestmark = pytest.mark.CI

# Lattices as (a along x, b x, b y): orthorhombic, the two hexagonal conventions and a box smaller than a few cells
LATTICES = {
    'orthorhombic': (120.0, 0.0, 95.0),
    'hexagonal-60': (110.0, 55.0, 110 * np.sqrt(3) / 2),
    'hexagonal-120': (110.0, -55.0, 110 * np.sqrt(3) / 2),
    'small': (20.0, 0.0, 15.0),
}


def voronoi_areas(xy: np.ndarray, ax: float, bx: float, by: float) -> np.ndarray:
    """Get the Voronoi areas of the seeds of a lattice with the kernel."""
    nx, ny = kernel.get_cell_counts(len(xy), ax, bx, by)
    wrapped, cells, starts, order = kernel._cell_list(np.ascontiguousarray(xy, dtype=float), ax, bx, by, nx, ny)
    return kernel._voronoi_areas(wrapped, cells, starts, order, nx, ny, ax, bx, by)


def box_vectors(ax: float, bx: float, by: float, cz: float = 100.0) -> np.ndarray:
    return np.array([[ax, 0, 0], [bx, by, 0], [0, 0, cz]])


@pytest.mark.parametrize('lattice', LATTICES, ids=list(LATTICES))
def test_regular_seeds(lattice):
    """Seeds at regular fractions of the lattice cell have the same area, whatever the lattice."""
    ax, bx, by = LATTICES[lattice]
    fractions = (np.arange(8) + 0.25) / 8
    u, v = (values.ravel() for values in np.meshgrid(fractions, fractions))
    xy = np.column_stack((u * ax + v * bx, v * by))
    np.testing.assert_allclose(voronoi_areas(xy, ax, bx, by), ax * by / len(xy), rtol=1e-9)


@pytest.mark.parametrize('lattice', LATTICES, ids=list(LATTICES))
@pytest.mark.parametrize('count', [1, 2, 3, 10, 500])
def test_areas_fill_the_box(lattice, count):
    """Cells of seeds anywhere in the plane (wrapped into the lattice cell) cover the box once."""
    ax, bx, by = LATTICES[lattice]
    xy = np.random.default_rng(count).uniform(-200, 200, size=(count, 2))
    areas = voronoi_areas(xy, ax, bx, by)
    assert (areas > 0).all()
    assert areas.sum() == pytest.approx(ax * by, rel=1e-10)


@pytest.mark.parametrize('lattice', LATTICES, ids=list(LATTICES))
def test_same_areas_as_freud(lattice):
    """Areas are those of freud, which LiPyphilic uses, up to its single precision."""
    freud = pytest.importorskip('freud')
    ax, bx, by = LATTICES[lattice]
    xy = np.random.default_rng(1).uniform(-200, 200, size=(300, 2))
    box = freud.box.Box(Lx=ax, Ly=by, xy=bx / by, is2D=True)
    positions = box.wrap(np.column_stack((xy, np.zeros(len(xy)))))
    expected = freud.locality.Voronoi().compute((box, positions)).volumes
    np.testing.assert_allclose(voronoi_areas(xy, ax, bx, by), expected, atol=5e-3)


def test_seeds_at_the_same_position():
    """Seeds at the same position share their cell and the areas still cover the box."""
    xy = np.random.default_rng(2).uniform(0, 50, size=(100, 2))
    xy[5] = xy[17]
    areas = voronoi_areas(xy, 50.0, 0.0, 50.0)
    assert areas[5] > 0 and areas[17] > 0
    assert areas.sum() == pytest.approx(2500, rel=1e-10)


def test_protein_seeds_within_the_cutoff():
    """Only other atoms within the cutoff of some head atom in 3D, across the periodic z boundary too, are seeds."""
    fractions = (np.arange(10) + 0.5) * 10
    x, y = (values.ravel() for values in np.meshgrid(fractions, fractions))
    heads = np.column_stack((x, y, np.full(len(x), 2.0)))
    # Near in z, far in z, near across the z boundary of the 100 Å box
    others = np.array([[47.0, 47.0, 8.0], [50.0, 50.0, 40.0], [21.0, 21.0, 97.0]])
    areas, grid, protein_count = kernel.tessellate_leaflet(heads, others, box_vectors(100.0, 0.0, 100.0), 10.0, 20)
    assert protein_count == 2
    assert areas.sum() < 1e4
    # Protein cells have the grid points next to their atoms (points every 5 Å from 2.5 Å) and nothing else
    assert np.isnan(grid[9, 9]) and np.isnan(grid[4, 4])
    assert np.isnan(grid).sum() == 2


def test_grid_has_the_area_of_the_nearest_lipid():
    """Every grid point has the area of the lipid whose cell has it."""
    rng = np.random.default_rng(3)
    heads = np.column_stack((rng.uniform(0, 60, size=(40, 2)), np.zeros(40)))
    areas, grid, _ = kernel.tessellate_leaflet(heads, np.empty((0, 3)), box_vectors(60.0, 0.0, 40.0), 10.0, 30)
    points_x, points_y = np.meshgrid((np.arange(30) + 0.5) / 30 * 60, (np.arange(30) + 0.5) / 30 * 40, indexing='ij')
    wrapped = heads[:, :2] % [60.0, 40.0]
    # Nearest head with the minimum image convention
    dx = points_x.ravel()[:, None] - wrapped[None, :, 0]
    dy = points_y.ravel()[:, None] - wrapped[None, :, 1]
    dx -= 60.0 * np.round(dx / 60.0)
    dy -= 40.0 * np.round(dy / 40.0)
    nearest = np.argmin(dx ** 2 + dy ** 2, axis=1)
    np.testing.assert_array_equal(grid.ravel(), areas[nearest])


def make_bilayer_universe(dimensions: list[float], frames: int = 2, box: bool = True) -> tuple['mda.Universe', dict]:
    """Make a bilayer of 10 x 10 lipids per leaflet (one head atom each) at z 30 and 70 with a protein crossing the
    middle of the membrane instead of the 4 central lipids, and its membrane map. Without box, the trajectory has none.
    """
    fractions = (np.arange(10) + 0.5) / 10
    u, v = (values.ravel() for values in np.meshgrid(fractions, fractions))
    a, b = dimensions[0], dimensions[1]
    gamma = np.radians(dimensions[5])
    xy = np.column_stack((u * a + v * b * np.cos(gamma), v * b * np.sin(gamma)))
    # Lipids of the middle of the box are replaced by the protein
    keep = np.hypot(u - 0.5, v - 0.5) > 0.08
    xy = xy[keep]
    lipids = len(xy)
    center = np.array([0.5 * a + 0.5 * b * np.cos(gamma), 0.5 * b * np.sin(gamma)])
    # CA atoms on a cylinder of 6 Å around the center, like a helix bundle
    helix_z = np.arange(20.0, 81.0, 1.5)
    angles = np.radians(100) * np.arange(len(helix_z))
    helix = np.column_stack((center[0] + 6 * np.cos(angles), center[1] + 6 * np.sin(angles), helix_z))
    positions = np.concatenate((np.column_stack((xy, np.full(lipids, 70.0))),
                                np.column_stack((xy, np.full(lipids, 30.0))), helix))
    residues = 2 * lipids + len(helix)
    universe = mda.Universe.empty(residues, n_residues=residues, atom_resindex=np.arange(residues), trajectory=True)
    universe.add_TopologyAttr('name', ['P'] * 2 * lipids + ['CA'] * len(helix))
    universe.add_TopologyAttr('resname', ['POPC'] * 2 * lipids + ['ALA'] * len(helix))
    coordinates = np.tile(positions, (frames, 1, 1)).astype(np.float32)
    universe.load_new(coordinates, format=MemoryReader, dimensions=np.tile(dimensions, (frames, 1)) if box else None)
    membrane_map = {'n_mems': 1, 'mems': {'0': {'type': 'bilayer', 'leaflets': {},
        'polar_atoms': {'top': list(range(lipids)), 'bot': list(range(lipids, 2 * lipids))}}}}
    return universe, membrane_map


@pytest.mark.parametrize('gamma', [90, 60], ids=['orthorhombic', 'hexagonal'])
def test_analysis(tmp_path, gamma):
    """Lipids share the box area left by the protein, whose cells are out of the maps."""
    dimensions = [80.0, 80.0, 100.0, 90.0, 90.0, gamma]
    universe, membrane_map = make_bilayer_universe(dimensions)
    area_per_lipid(membrane_map, universe, str(tmp_path), snapshots=2)
    with open(os.path.join(tmp_path, OUTPUT_APL_FILENAME)) as file:
        data = json.load(file)['data']
    box_area = 80.0 * 80.0 * np.sin(np.radians(gamma))
    lipids = len(membrane_map['mems']['0']['polar_atoms']['top'])
    # Protein seeds take area, so lipids have less than the box area over the lipids
    assert data['median'] < box_area / lipids
    assert data['median'] > 0.8 * box_area / 100
    for leaflet in ('upper leaflet', 'lower leaflet'):
        grid = np.array(data[leaflet])
        assert grid.shape == (GRID_POINTS, GRID_POINTS)
        # The middle of the lattice cell is protein and the origin is lipids. Grid points are at fractions of the box x
        # and y lengths, so the middle of hexagonal cells is not the middle of the grid
        middle = (0.5 * np.array([80.0 + 80.0 * np.cos(np.radians(gamma)), 80.0 * np.sin(np.radians(gamma))])
            / [80.0, box_area / 80.0] * GRID_POINTS).astype(int)
        assert grid[middle[0], middle[1]] == -1
        assert grid[0, 0] > 0
        assert 0 < (grid == -1).sum() < 0.1 * grid.size
    np.testing.assert_allclose(data['grid_x'][-1], 80.0 * (1 - 0.5 / GRID_POINTS))


@pytest.mark.parametrize('dimensions', [None, [80.0, 80.0, 100.0, 70.0, 90.0, 90.0]], ids=['no box', 'tilted box'])
def test_analysis_skipped(tmp_path, dimensions, capsys):
    """Systems without box or with the box tilted out of the membrane plane are skipped."""
    universe, membrane_map = make_bilayer_universe(dimensions or [80.0, 80.0, 100.0, 90.0, 90.0, 90.0],
        box=dimensions is not None)
    area_per_lipid(membrane_map, universe, str(tmp_path), snapshots=2)
    assert not os.path.exists(os.path.join(tmp_path, OUTPUT_APL_FILENAME))
    assert 'skipping area per lipid analysis' in capsys.readouterr().out
