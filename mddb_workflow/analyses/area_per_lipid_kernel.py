# Numba kernels of the area per lipid analysis
#
# The area of a lipid is the area of the cell of its head atom in the 2D Voronoi tessellation of its leaflet, as in
# LiPyphilic's AreaPerLipid (which tessellates with freud), with the protein atoms close to the leaflet as extra seeds
# so the area the protein occupies is not given to the lipids around it. Tessellations are periodic in the xy lattice
# of the box, whose a vector is along x and b vector in the xy plane, so hexagonal boxes work as well as orthorhombic.
#
# The cell of a seed starts as a square around the seed, larger than the Wigner-Seitz cell of the lattice, and it is
# clipped by the perpendicular bisector with every image of the other seeds (and its own images), visited in rings of
# cells of a cell list around the seed, until the remaining rings are farther than twice the farthest vertex of the
# cell, so no other bisector can cut it (the approach of voro++, on which freud is built).
#
# The analysis imports this module when it runs, so numba is only loaded then.

import math
import numba
import numpy as np

from mddb_workflow.utils.numba_tools import compile_kernel, get_thread_count

# Average number of seeds in every cell of the cell lists
SEEDS_PER_CELL = 2
# Vertices a Voronoi cell may have while it is clipped (leaflet cells end with about 6)
MAX_VERTICES = 256


@compile_kernel(parallel=False)
def _locate(x: float, y: float, ax: float, bx: float, by: float, nx: int, ny: int):
    """Wrap a xy position in the lattice cell and find its cell in a nx x ny cell list.

    Return the wrapped x and y and the x and y indices of its cell.
    """
    v = y / by
    u = (x - v * bx) / ax
    u -= math.floor(u)
    v -= math.floor(v)
    # Rounding may leave 1 for tiny negative values
    if u >= 1.0: u = 0.0
    if v >= 1.0: v = 0.0
    cell_x = min(int(u * nx), nx - 1)
    cell_y = min(int(v * ny), ny - 1)
    return u * ax + v * bx, v * by, cell_x, cell_y


@compile_kernel(parallel=False)
def _cell_list(xy: np.ndarray, ax: float, bx: float, by: float, nx: int, ny: int):
    """Wrap xy positions in the lattice cell and sort them in a nx x ny cell list.

    Return the wrapped positions, the cell of every position, the start of every cell in the sorted positions (with the
    end as last value) and the indices of the positions sorted by cell.
    """
    count = len(xy)
    wrapped = np.empty((count, 2))
    cells = np.empty(count, np.int64)
    starts = np.zeros(nx * ny + 1, np.int64)
    for i in range(count):
        x, y, cell_x, cell_y = _locate(xy[i, 0], xy[i, 1], ax, bx, by, nx, ny)
        wrapped[i, 0] = x
        wrapped[i, 1] = y
        cells[i] = cell_y * nx + cell_x
        starts[cells[i] + 1] += 1
    for cell in range(nx * ny):
        starts[cell + 1] += starts[cell]
    filled = starts[:-1].copy()
    order = np.empty(count, np.int64)
    for i in range(count):
        order[filled[cells[i]]] = i
        filled[cells[i]] += 1
    return wrapped, cells, starts, order


@compile_kernel(parallel=False)
def _ring_cells(ring: int, cell_x: int, cell_y: int, ax: float, bx: float, by: float, nx: int, ny: int):
    """Get the cells at a ring (Chebyshev distance in cells) of a cell, with the shift of their periodic image.

    Cells beyond the lattice cell are its periodic images, so every image of every seed is in one ring only.
    Return the cell indices and the x and y shifts of every cell.
    """
    size = 1 if ring == 0 else 8 * ring
    cells = np.empty(size, np.int64)
    shift_x = np.empty(size)
    shift_y = np.empty(size)
    count = 0
    for dy in range(-ring, ring + 1):
        # Inner rows only have the first and the last cells of the ring
        step = 1 if dy == -ring or dy == ring else 2 * ring
        for dx in range(-ring, ring + 1, step):
            image_x, image_y = cell_x + dx, cell_y + dy
            lattice_x, lattice_y = image_x // nx, image_y // ny
            cells[count] = (image_y - lattice_y * ny) * nx + image_x - lattice_x * nx
            shift_x[count] = lattice_x * ax + lattice_y * bx
            shift_y[count] = lattice_y * by
            count += 1
    return cells, shift_x, shift_y


@compile_kernel(parallel=False)
def _cell_height(ax: float, bx: float, by: float, nx: int, ny: int) -> float:
    """Get the shortest height of the cells of a cell list: seeds n rings away are at least n heights apart."""
    return min(ax * by / math.hypot(bx, by) / nx, by / ny)


@compile_kernel(parallel=False)
def _clip(px: np.ndarray, py: np.ndarray, count: int, qx: np.ndarray, qy: np.ndarray,
          normal_x: float, normal_y: float, offset: float) -> int:
    """Clip a convex polygon of count vertices (px, py) by the half plane x normal_x + y normal_y <= offset.

    The clipped polygon is written in (qx, qy) and its number of vertices returned, or -1 if it has too many.
    A vertex on the line is kept once, without an intersection next to it.
    """
    clipped = 0
    for k in range(count):
        following = k + 1 if k + 1 < count else 0
        side = px[k] * normal_x + py[k] * normal_y - offset
        following_side = px[following] * normal_x + py[following] * normal_y - offset
        if side <= 0:
            if clipped >= MAX_VERTICES: return -1
            qx[clipped] = px[k]
            qy[clipped] = py[k]
            clipped += 1
        if (side < 0 and following_side > 0) or (side > 0 and following_side < 0):
            if clipped >= MAX_VERTICES: return -1
            t = side / (side - following_side)
            qx[clipped] = px[k] + t * (px[following] - px[k])
            qy[clipped] = py[k] + t * (py[following] - py[k])
            clipped += 1
    return clipped


@compile_kernel(parallel=False)
def _cell_area(i: int, wrapped: np.ndarray, cells: np.ndarray, starts: np.ndarray, order: np.ndarray, nx: int,
               ny: int, ax: float, bx: float, by: float) -> float:
    """Get the area of the Voronoi cell of a seed, NaN if it had too many vertices while it was clipped."""
    px, py = np.empty(MAX_VERTICES), np.empty(MAX_VERTICES)
    qx, qy = np.empty(MAX_VERTICES), np.empty(MAX_VERTICES)
    # The Wigner-Seitz cell is within half the sum of the lattice vectors from its center
    half = ax + math.hypot(bx, by)
    px[0], py[0] = -half, -half
    px[1], py[1] = half, -half
    px[2], py[2] = half, half
    px[3], py[3] = -half, half
    count = 4
    # Squared distance of the farthest vertex of the cell
    reach = 2 * half * half
    height = _cell_height(ax, bx, by, nx, ny)
    # Positions are not wrapped again: in skewed lattices that moves them by rounding errors
    x, y = wrapped[i, 0], wrapped[i, 1]
    ring = 0
    while True:
        ring_cells, shift_x, shift_y = _ring_cells(ring, cells[i] % nx, cells[i] // nx, ax, bx, by, nx, ny)
        for c in range(len(ring_cells)):
            for k in range(starts[ring_cells[c]], starts[ring_cells[c] + 1]):
                j = order[k]
                # The seed itself, the only one without shift in the first ring
                if j == i and ring == 0: continue
                dx = wrapped[j, 0] + shift_x[c] - x
                dy = wrapped[j, 1] + shift_y[c] - y
                distance = dx * dx + dy * dy
                if distance == 0:
                    # Seeds at the same position split their cell along x by index
                    dx, dy, offset = (1.0 if j > i else -1.0), 0.0, 0.0
                elif distance >= 4 * reach:
                    continue
                else:
                    offset = 0.5 * distance
                count = _clip(px, py, count, qx, qy, dx, dy, offset)
                if count < 0: return np.nan
                px, qx = qx, px
                py, qy = qy, py
                reach = 0.0
                for v in range(count):
                    reach = max(reach, px[v] * px[v] + py[v] * py[v])
        # Seeds in the next rings are at least ring heights away, so their bisectors are beyond the cell
        if (ring * height) ** 2 >= 4 * reach: break
        ring += 1
    area = 0.0
    for v in range(count):
        following = v + 1 if v + 1 < count else 0
        area += px[v] * py[following] - px[following] * py[v]
    return 0.5 * area


@compile_kernel
def _voronoi_areas(wrapped: np.ndarray, cells: np.ndarray, starts: np.ndarray, order: np.ndarray, nx: int, ny: int,
                   ax: float, bx: float, by: float) -> np.ndarray:
    """Get the area of the periodic Voronoi cell of every seed."""
    areas = np.empty(len(wrapped))
    for i in numba.prange(len(wrapped)):
        areas[i] = _cell_area(i, wrapped, cells, starts, order, nx, ny, ax, bx, by)
    return areas


@compile_kernel
def _nearest_seeds(points: np.ndarray, wrapped: np.ndarray, starts: np.ndarray, order: np.ndarray, nx: int, ny: int,
                   ax: float, bx: float, by: float) -> np.ndarray:
    """Get the nearest seed to every xy point, which is the seed whose Voronoi cell has the point.

    The seed with the lowest index wins ties. There must be some seed.
    """
    nearest = np.empty(len(points), np.int64)
    height = _cell_height(ax, bx, by, nx, ny)
    for p in numba.prange(len(points)):
        x, y, cell_x, cell_y = _locate(points[p, 0], points[p, 1], ax, bx, by, nx, ny)
        best_distance = np.inf
        best = -1
        ring = 0
        while True:
            cells, shift_x, shift_y = _ring_cells(ring, cell_x, cell_y, ax, bx, by, nx, ny)
            for c in range(len(cells)):
                for k in range(starts[cells[c]], starts[cells[c] + 1]):
                    j = order[k]
                    dx = wrapped[j, 0] + shift_x[c] - x
                    dy = wrapped[j, 1] + shift_y[c] - y
                    distance = dx * dx + dy * dy
                    if distance < best_distance or (distance == best_distance and j < best):
                        best_distance, best = distance, j
            if best >= 0 and (ring * height) ** 2 >= best_distance: break
            ring += 1
        nearest[p] = best
    return nearest


@compile_kernel
def _close_to_seeds(points: np.ndarray, wrapped: np.ndarray, z: np.ndarray, starts: np.ndarray, order: np.ndarray,
                    nx: int, ny: int, ax: float, bx: float, by: float, cz: float, cutoff: float) -> np.ndarray:
    """Find the xyz points within the cutoff of any seed in 3D, periodic in the xy lattice and along z by cz."""
    close = np.zeros(len(points), np.bool_)
    height = _cell_height(ax, bx, by, nx, ny)
    squared_cutoff = cutoff * cutoff
    for p in numba.prange(len(points)):
        x, y, cell_x, cell_y = _locate(points[p, 0], points[p, 1], ax, bx, by, nx, ny)
        ring = 0
        while not close[p]:
            cells, shift_x, shift_y = _ring_cells(ring, cell_x, cell_y, ax, bx, by, nx, ny)
            for c in range(len(cells)):
                for k in range(starts[cells[c]], starts[cells[c] + 1]):
                    j = order[k]
                    dx = wrapped[j, 0] + shift_x[c] - x
                    dy = wrapped[j, 1] + shift_y[c] - y
                    distance = dx * dx + dy * dy
                    if distance > squared_cutoff: continue
                    dz = z[j] - points[p, 2]
                    dz -= cz * round(dz / cz)
                    if distance + dz * dz <= squared_cutoff:
                        close[p] = True
                        break
                if close[p]: break
            # Seeds in the next rings are at least ring heights away
            if ring * height > cutoff: break
            ring += 1
    return close


def get_cell_counts(seed_count: int, ax: float, bx: float, by: float) -> tuple[int, int]:
    """Get the cells of a cell list along a and b so every cell has about SEEDS_PER_CELL seeds."""
    area = ax * by
    spacing = math.sqrt(area * SEEDS_PER_CELL / max(seed_count, 1))
    # Widths of the lattice cell across its b and a sides
    width_a, width_b = area / math.hypot(bx, by), by
    return max(1, int(width_a / spacing)), max(1, int(width_b / spacing))


def tessellate_leaflet(
    heads: np.ndarray,
    others: np.ndarray,
    box: np.ndarray,
    cutoff: float,
    grid_points: int,
) -> tuple[np.ndarray, np.ndarray, int]:
    """Tessellate a leaflet with its head atoms and the other atoms (e.g. protein) within the cutoff of them in 3D.

    Args:
        heads: xyz positions (Å) of the head atoms, one per lipid.
        others: xyz positions (Å) of the atoms which take area from the lipids when they are close to the leaflet.
        box: triclinic box vectors (Å), with a along x, b in the xy plane and c along z.
        cutoff: distance (Å) to any head atom within which other atoms are seeds of the tessellation.
        grid_points: points of the grid along a and b.

    Returns:
        - The area (Å²) of every lipid.
        - The area of the lipid whose cell has every grid point, NaN for points in cells of other atoms. The grid is
          indexed as [x, y] and its points are at (i + 0.5) / grid_points of the box x and y lengths.
        - The number of other atoms which were seeds.

    """
    numba.set_num_threads(get_thread_count())
    ax, bx, by, cz = float(box[0, 0]), float(box[1, 0]), float(box[1, 1]), float(box[2, 2])
    heads = np.ascontiguousarray(heads, dtype=np.float64)
    others = np.ascontiguousarray(others, dtype=np.float64)
    # Other atoms close to the leaflet
    if len(heads) == 0:
        others = others[:0]
    elif len(others) > 0:
        nx, ny = get_cell_counts(len(heads), ax, bx, by)
        wrapped, _, starts, order = _cell_list(heads[:, :2], ax, bx, by, nx, ny)
        close = _close_to_seeds(others, wrapped, heads[:, 2].copy(), starts, order, nx, ny, ax, bx, by, cz, cutoff)
        others = others[close]
    seeds = np.concatenate((heads[:, :2], others[:, :2]))
    if len(seeds) == 0:
        return np.empty(0), np.full((grid_points, grid_points), np.nan), 0
    nx, ny = get_cell_counts(len(seeds), ax, bx, by)
    wrapped, cells, starts, order = _cell_list(seeds, ax, bx, by, nx, ny)
    areas = _voronoi_areas(wrapped, cells, starts, order, nx, ny, ax, bx, by)
    if np.isnan(areas).any():
        raise RuntimeError(f'Some Voronoi cells have more than {MAX_VERTICES} vertices')
    # Grid of the lattice cell: the rectangle of the box x and y lengths has every point of the plane once
    fractions = (np.arange(grid_points) + 0.5) / grid_points
    grid_x, grid_y = np.meshgrid(fractions * ax, fractions * by, indexing='ij')
    points = np.column_stack((grid_x.ravel(), grid_y.ravel()))
    nearest = _nearest_seeds(points, wrapped, starts, order, nx, ny, ax, bx, by)
    # Lipids are the first seeds
    is_lipid = nearest < len(heads)
    grid = np.full(len(points), np.nan)
    grid[is_lipid] = areas[nearest[is_lipid]]
    return areas[:len(heads)], grid.reshape(grid_points, grid_points), len(others)
