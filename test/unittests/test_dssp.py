"""DSSP analysis: secondary structure codes of the protein residues along the trajectory, with gmx dssp."""
import json
import shutil
from pathlib import Path

import mdtraj as mdt
import pytest

from mddb_workflow.analyses import dssp as dssp_module
from mddb_workflow.analyses.dssp import dssp
from mddb_workflow.utils.constants import GLOBALS, OUTPUT_DSSP_FILENAME
from mddb_workflow.utils.file import File
from mddb_workflow.utils.selections import Selection
from mddb_workflow.utils.structures import Structure

pytestmark = pytest.mark.unit_int

# An antibody-antigen complex: 3 chains, 558 residues, 9 frames, with C-terminal oxygens named OT1 and OT2
RAW_PROJECT = Path(__file__).parent.parent / 'data' / 'input' / 'raw_project'
SNAPSHOTS = 9
GMX_DSSP_CODES = set('HBEGIPST~')

WATER_PDB = '''\
ATOM      1  OW  SOL A   1       0.000   0.000   0.000  1.00  0.00           O
ATOM      2  HW1 SOL A   1       0.957   0.000   0.000  1.00  0.00           H
ATOM      3  HW2 SOL A   1      -0.240   0.927   0.000  1.00  0.00           H
END
'''


@pytest.fixture
def raw_md(tmp_path, monkeypatch) -> tuple[Structure, File]:
    """Copy the raw project structure and trajectory, since reduced trajectories are written next to the trajectory."""
    monkeypatch.setitem(GLOBALS, 'working_directory', str(tmp_path))
    for filename in ['raw_structure.pdb', 'raw_trajectory.xtc']:
        shutil.copy(RAW_PROJECT / filename, tmp_path)
    return Structure.from_file(str(tmp_path / 'raw_structure.pdb')), File(str(tmp_path / 'raw_trajectory.xtc'))


def run_dssp(structure: Structure, trajectory_file: File, output_directory: Path, **kwargs) -> dict:
    """Run the analysis and return its output."""
    dssp(structure=structure, trajectory_file=trajectory_file, output_directory=str(output_directory),
        pbc_selection=Selection(), cg_selection=Selection(), snapshots=SNAPSHOTS, **kwargs)
    with open(output_directory / OUTPUT_DSSP_FILENAME) as file:
        return json.load(file)


def mdtraj_codes(tmp_path: Path, frames: list[int]) -> list[str]:
    """Get the DSSP codes of MDtraj, an independent DSSP implementation, with the gmx dssp loop code."""
    trajectory = mdt.load(str(tmp_path / 'raw_trajectory.xtc'), top=str(tmp_path / 'raw_structure.pdb'))
    codes = mdt.compute_dssp(trajectory[frames], simplified=False)
    return [''.join('~' if code == ' ' else code for code in frame) for frame in codes]


def assert_same_codes(output: dict, expected: list[str]):
    """Check codes are those of MDtraj, but for the polyproline helices (P) MDtraj does not assign."""
    assert len(output['frames']) == len(expected)
    for codes, expected_codes in zip(output['frames'], expected):
        assert set(codes) <= GMX_DSSP_CODES
        assert len(codes) == len(expected_codes)
        for code, expected_code in zip(codes, expected_codes):
            assert code == expected_code or (code == 'P' and expected_code == '~')


def test_codes_of_every_protein_residue(raw_md, tmp_path):
    """Every residue gets the code of MDtraj, C-terminal residues with OT1 and OT2 oxygens included."""
    structure, trajectory_file = raw_md
    output = run_dssp(structure, trajectory_file, tmp_path)
    assert output['residues'] == list(range(558))
    assert (output['start'], output['step']) == (0, 1)
    assert_same_codes(output, mdtraj_codes(tmp_path, list(range(SNAPSHOTS))))
    # Antibodies are mostly beta sheets
    assert sum(codes.count('E') for codes in output['frames']) > 0.3 * 558 * SNAPSHOTS


def test_fewer_frames_for_big_proteins(raw_md, tmp_path, monkeypatch):
    """Proteins with many residues get fewer frames, so the output does not grow above the maximum codes."""
    monkeypatch.setattr(dssp_module, 'MAXIMUM_CODES', 558 * 3)
    structure, trajectory_file = raw_md
    output = run_dssp(structure, trajectory_file, tmp_path)
    assert output['step'] == 3
    assert_same_codes(output, mdtraj_codes(tmp_path, [0, 3, 6]))


def test_residues_left_out(raw_md, tmp_path):
    """Residues in PBC or coarse grain are not analysed."""
    structure, trajectory_file = raw_md
    dssp(structure=structure, trajectory_file=trajectory_file, output_directory=str(tmp_path),
        pbc_selection=structure.select_residue_indices(list(range(10))),
        cg_selection=structure.select_residue_indices(list(range(548, 558))),
        snapshots=SNAPSHOTS)
    with open(tmp_path / OUTPUT_DSSP_FILENAME) as file:
        output = json.load(file)
    assert output['residues'] == list(range(10, 548))
    assert all(len(codes) == 538 for codes in output['frames'])


def test_no_protein(tmp_path, capsys):
    """Systems with no protein are skipped without an output."""
    structure_path = tmp_path / 'water.pdb'
    structure_path.write_text(WATER_PDB)
    dssp(structure=Structure.from_file(str(structure_path)), trajectory_file=File(str(tmp_path / 'water.xtc')),
        output_directory=str(tmp_path), pbc_selection=Selection(), cg_selection=Selection(), snapshots=1)
    assert 'No protein residues' in capsys.readouterr().out
    assert not (tmp_path / OUTPUT_DSSP_FILENAME).exists()
