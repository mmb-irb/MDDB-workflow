"""Clusters analysis: trajectories longer than the frames limit are clustered every few frames, within a memory budget."""
import json
import tracemalloc
import numpy as np
import mdtraj as mdt
import pytest
from mddb_workflow.analyses import clusters
from mddb_workflow.tools.get_reduced_trajectory import calculate_frame_step
from mddb_workflow.utils.auxiliar import numerate_filename
from mddb_workflow.utils.constants import OUTPUT_CLUSTERS_FILENAME
from mddb_workflow.utils.file import File
from mddb_workflow.utils.selections import Selection
from mddb_workflow.utils.structures import Structure

# A 10-residue CA chain, like the CLN025 pilot whose 1,000,001 frames ran clusters out of memory
N_ATOMS = 10
N_STATES = 3
# Frames spent in a state before jumping to another (200 ns at 10 ps per frame)
DWELL_FRAMES = 20_000
FRAMESTEP = 0.01


def write_synthetic_md(directory, n_frames: int, dwell_frames: int = DWELL_FRAMES) -> tuple[File, File]:
    """Write a CA chain jumping between rigid conformations, with thermal noise, as a structure and a trajectory."""
    rng = np.random.default_rng(0)
    topology = mdt.Topology()
    chain = topology.add_chain()
    for _ in range(N_ATOMS):
        residue = topology.add_residue('ALA', chain)
        topology.add_atom('CA', mdt.element.carbon, residue)
    states = rng.normal(scale=0.5, size=(N_STATES, N_ATOMS, 3)).astype(np.float32)
    structure_path = str(directory / 'structure.pdb')
    mdt.Trajectory(states[0:1], topology).save_pdb(structure_path)
    trajectory_path = str(directory / 'trajectory.xtc')
    sequence = np.arange(n_frames // dwell_frames + 1) % N_STATES
    with mdt.formats.XTCTrajectoryFile(trajectory_path, 'w') as trajectory:
        # Write in chunks so the test itself never holds the whole trajectory
        for start in range(0, n_frames, dwell_frames):
            n_chunk = min(dwell_frames, n_frames - start)
            noise = rng.normal(scale=0.03, size=(n_chunk, N_ATOMS, 3)).astype(np.float32)
            trajectory.write(states[sequence[start // dwell_frames]] + noise)
    return File(structure_path), File(trajectory_path)


def run_clusters(directory, structure_file: File, trajectory_file: File, monkeypatch, **kwargs) -> tuple[dict, int]:
    """Run the analysis without screenshots, which need VMD rendering, and return its output and peak traced memory."""
    monkeypatch.setattr(clusters, 'get_screenshot', lambda *args, **kwargs: {})
    output_directory = directory / 'clusters'
    output_directory.mkdir()
    tracemalloc.start()
    try:
        clusters.clusters_analysis(
            structure_file=structure_file,
            trajectory_file=trajectory_file,
            interactions=[],
            structure=Structure.from_file(structure_file.path),
            pbc_selection=Selection(),
            cg_selection=Selection(),
            output_directory=str(output_directory),
            is_time_dependent=True,
            input_framestep=FRAMESTEP,
            **kwargs,
        )
        _, peak = tracemalloc.get_traced_memory()
    finally:
        tracemalloc.stop()
    with open(numerate_filename(str(output_directory / OUTPUT_CLUSTERS_FILENAME), 0)) as file:
        return json.load(file), peak


def all_frames(output: dict) -> list[int]:
    """List every frame in the output: clustered frames and the noise frames of transitions and excursions."""
    frames = [frame for cluster in output['clusters'] for frame in cluster['frames']]
    for event in output['transitions'] + output['excursions']:
        frames += [frame for segment in event['frames'] for frame in segment]
    return sorted(frames)


@pytest.mark.unit_int
def test_long_trajectory_within_memory_budget(tmp_path, monkeypatch):
    """A 1,000,001-frame trajectory is clustered every few frames, with memory that does not grow with its length.

    Clustering every frame would need ~160 GB (HDBSCAN neighbours grow with the square of the frames), and
    loading every frame 120 MB here: the budget is half of that. What remains growing with the length is the
    frame index mdtraj keeps to seek in the trajectory, ~20 bytes per frame.
    """
    n_frames = 1_000_001
    frames_limit = 10_000
    structure_file, trajectory_file = write_synthetic_md(tmp_path, n_frames)
    output, peak = run_clusters(tmp_path, structure_file, trajectory_file, monkeypatch, frames_limit=frames_limit)
    trajectory_file.remove()
    all_coordinates_bytes = n_frames * N_ATOMS * 3 * 4
    assert peak < all_coordinates_bytes / 2, f'peak traced memory {peak / 1e6:.0f} MB'

    step, n_clustered = calculate_frame_step(n_frames, frames_limit)
    assert output['step'] == step == 101
    # Every clustered frame appears once, numbered as a frame of the whole trajectory
    assert all_frames(output) == list(range(0, n_frames, step))
    assert len(all_frames(output)) == n_clustered
    for cluster in output['clusters']:
        assert cluster['main'] in cluster['frames'] and cluster['less'] in cluster['frames']
    # The states are still found, the 1 ns TICA lag being one clustered frame (1.01 ns)
    assert output['reduction'] == 'tica'
    assert len(output['clusters']) == N_STATES


@pytest.mark.unit_int
def test_trajectory_within_limit_keeps_every_frame(tmp_path, monkeypatch):
    """A trajectory with no more frames than the limit is clustered frame by frame, as before the limit."""
    n_frames = 3000
    structure_file, trajectory_file = write_synthetic_md(tmp_path, n_frames, dwell_frames=500)
    output, _ = run_clusters(tmp_path, structure_file, trajectory_file, monkeypatch, frames_limit=n_frames)
    assert output['step'] == 1
    assert all_frames(output) == list(range(n_frames))
    assert len(output['clusters']) == N_STATES
