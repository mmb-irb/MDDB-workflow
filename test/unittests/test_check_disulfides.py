"""Tests for the disulfide bonds test. No internet connection is required since PDB entries are made up."""
import pytest

from mddb_workflow.mwf import TaskResolver
from mddb_workflow.tools import check_disulfides as module
from mddb_workflow.tools.check_disulfides import PDBProtein, check_disulfides, map_sequence
from mddb_workflow.utils.auxiliar import TestFailure as WorkflowTestFailure
from mddb_workflow.utils.constants import DISULFIDE_BONDS_FLAG, DISULFIDE_BONDS_VIEW_FILENAME
from mddb_workflow.utils.file import File
from mddb_workflow.utils.register import Register
from mddb_workflow.utils.structures import Structure

NAMES = {'A': 'ALA', 'C': 'CYS', 'D': 'ASP', 'E': 'GLU', 'F': 'PHE', 'G': 'GLY', 'H': 'HIS', 'K': 'LYS',
    'L': 'LEU', 'N': 'ASN', 'P': 'PRO', 'Q': 'GLN', 'R': 'ARG', 'S': 'SER', 'T': 'THR', 'V': 'VAL', 'W': 'TRP', 'Y': 'TYR'}
# Cysteines are residues 5 and 25
SEQUENCE = 'MKTACDEFGHKLNPQRSTVWYAEKCDLGHENRTAVFQDPLKSYWE'.replace('M', 'G')
CYSTEINES = (5, 25)


def get_atoms(sequence: str, chain_index: int = 0, bonded: tuple = CYSTEINES, sulfur_shift: float = 0) -> list[tuple]:
    """Make up the atoms of a chain. Residues are in a line but the sulfurs of the two bonded cysteines are together."""
    atoms = []
    for number, letter in enumerate(sequence, 1):
        x, y = number * 3.8, chain_index * 100.0
        atoms.append((number, letter, 'CA', 'C', x, y, 0.0))
        if letter != 'C': continue
        position = (60.0 + 2.0 * bonded.index(number) + sulfur_shift, y + 30.0, 0.0) if number in bonded else (x, y, 2.0)
        atoms.append((number, letter, 'SG', 'S', *position))
    return atoms


def write_mmcif(path, chains: list[str], bonded: tuple = CYSTEINES, unresolved: tuple = ()) -> str:
    """Write a PDB entry with copies of the same protein."""
    lines = ['data_TEST', 'loop_', '_entity_poly_seq.entity_id', '_entity_poly_seq.num', '_entity_poly_seq.mon_id']
    lines += [f'1 {number} {NAMES[letter]}' for number, letter in enumerate(chains[0], 1)]
    fields = ['id', 'label_atom_id', 'label_comp_id', 'label_asym_id', 'label_entity_id', 'label_seq_id',
        'Cartn_x', 'Cartn_y', 'Cartn_z', 'auth_asym_id', 'auth_seq_id', 'pdbx_PDB_model_num']
    lines += ['loop_', *[f'_atom_site.{field}' for field in fields]]
    for index, sequence in enumerate(chains):
        for number, letter, name, _, x, y, z in get_atoms(sequence, index, bonded):
            if number in unresolved: continue
            chain = 'AB'[index]
            lines.append(f'{len(lines)} {name} {NAMES[letter]} {chain} 1 {number} {x} {y} {z} {chain} {number + 100} 1')
    path.write_text('\n'.join(lines) + '\n')
    return str(path)


def build_structure(chains: list[str], disulfides: list[tuple]) -> Structure:
    """Build a structure. Disulfides are pairs of (chain, residue number)."""
    lines, sulfurs = [], {}
    for index, sequence in enumerate(chains):
        for number, letter, name, element, x, y, z in get_atoms(sequence, index, sulfur_shift=1):
            if name == 'SG': sulfurs[('AB'[index], number)] = len(lines)
            lines.append(f'ATOM  {len(lines) + 1:5d}  {name:<3} {NAMES[letter]} {"AB"[index]}{number:4d}    '
                f'{x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00          {element:>2}  ')
    structure = Structure.from_pdb('\n'.join(lines) + '\n')
    bonds = [[] for _ in lines]
    for a, b in disulfides:
        bonds[sulfurs[a]].append(sulfurs[b])
        bonds[sulfurs[b]].append(sulfurs[a])
    structure.bonds = bonds
    return structure


@pytest.fixture
def run(tmp_path, monkeypatch):
    """Run the test with made up PDB entries."""
    def run_test(structure, pdbs: dict, mercy=(), pdb_ids=None, protein_map=(), uniprot=()):
        entries = {pdb_id: PDBProtein(pdb_id, write_mmcif(tmp_path / f'{pdb_id}.cif', **options))
            for pdb_id, options in pdbs.items()}
        requested = []
        def get_pdb_protein(pdb_id):
            requested.append(pdb_id)
            return entries[pdb_id]
        monkeypatch.setattr(module, 'get_pdb_protein', get_pdb_protein)
        monkeypatch.setattr(module, 'get_uniprot_pdb_ids', lambda uniprot_id: list(pdbs))
        monkeypatch.setattr(module, 'get_uniprot_disulfides', lambda uniprot_id: (SEQUENCE, list(uniprot)))
        register = Register(File(str(tmp_path / '.register.json')))
        run_test.register, run_test.requested = register, requested
        return check_disulfides(structure, File(str(tmp_path / 'structure.pdb')),
            list(pdbs) if pdb_ids is None else pdb_ids, list(protein_map), register, list(mercy))
    run_test.view = tmp_path / DISULFIDE_BONDS_VIEW_FILENAME
    return run_test


BOND = [(('A', 5), ('A', 25))]
PROTEIN_MAP = [{'name': 'A', 'match': {'ref': {'uniprot': 'P00000'}}}]
# Bonds in UniProt, with their description
UNIPROT = {'uniprot': [(5, 25, '')], 'protein_map': PROTEIN_MAP}


def test_same_bonds(run):
    assert run(build_structure([SEQUENCE], BOND), {'1AAA': {'chains': [SEQUENCE]}}) == {'result': True}
    assert run.register.tests[DISULFIDE_BONDS_FLAG] is True


def test_missing_uniprot_bond_kills(run):
    with pytest.raises(WorkflowTestFailure, match='vmd -e') as error:
        run(build_structure([SEQUENCE], []), {}, **UNIPROT)
    # Both the numeration in the system and in UniProt are shown
    assert 'A5(CYS) — A25(CYS)' in str(error.value) and 'UniProt P00000: 5 — 25' in str(error.value)
    assert run.register.tests[DISULFIDE_BONDS_FLAG] is False
    assert run.view.exists()
    # Residues before the protein do not change the result
    with pytest.raises(WorkflowTestFailure, match='A9.CYS. — A29.CYS.'):
        run(build_structure(['RGSH' + SEQUENCE], []), {}, **UNIPROT)


def test_missing_uniprot_bond_with_mercy(run):
    # The bond is also in the PDB but it is reported only once
    pdb = {'1AAA': {'chains': [SEQUENCE]}}
    assert run(build_structure([SEQUENCE], []), pdb, mercy=[DISULFIDE_BONDS_FLAG], **UNIPROT) == {'result': False}
    warning, = run.register.get_warnings(DISULFIDE_BONDS_FLAG)
    assert warning['selection'] == {'n': 4, 're': [4, 24]}
    # The warning and the view are removed once the bond is there
    assert run(build_structure([SEQUENCE], BOND), pdb, **UNIPROT) == {'result': True}
    assert run.register.get_warnings(DISULFIDE_BONDS_FLAG) == []
    assert not run.view.exists()


@pytest.mark.parametrize('sequence, expected', [
    # A mutated cysteine, a mutation close to it and a mutation which is far
    (SEQUENCE[:4] + 'S' + SEQUENCE[5:], 'na'), (SEQUENCE[:5] + 'S' + SEQUENCE[6:], 'na'),
    (SEQUENCE[:43] + 'A' + SEQUENCE[44:], False),
])
def test_uniprot_mutation(run, sequence, expected):
    result = run(build_structure([sequence], []), {}, mercy=[DISULFIDE_BONDS_FLAG], **UNIPROT)
    assert result == {'result': expected}
    assert len(run.register.get_warnings(DISULFIDE_BONDS_FLAG)) == (expected is False)


def test_uniprot_conditional_bonds(run, capsys):
    """Bonds which are not always there (e.g. redox-active) are only logged."""
    bonds = {'uniprot': [(5, 25, 'Redox-active')], 'protein_map': PROTEIN_MAP}
    assert run(build_structure([SEQUENCE], []), {}, **bonds) == {'result': 'na'}
    assert 'Redox-active' in capsys.readouterr().out
    assert run.register.get_warnings(DISULFIDE_BONDS_FLAG) == []


def test_missing_pdb_bond_is_not_lethal(run):
    """Bonds which are not in UniProt have a warning with the affected residues, but the workflow goes on."""
    pdb = {'1AAA': {'chains': [SEQUENCE]}}
    assert run(build_structure([SEQUENCE], []), pdb) == {'result': 'na'}
    warning, = run.register.get_warnings(DISULFIDE_BONDS_FLAG)
    assert warning['selection'] == {'n': 4, 're': [4, 24]}
    assert 'A105(CYS) — A125(CYS)' in warning['description']
    assert run.view.exists()


@pytest.mark.parametrize('position', [5, 6])
def test_nearby_mutation(run, capsys, position):
    """A mutation in the cysteine or close to it is logged, but nothing is written in the metadata."""
    mutated = SEQUENCE[:position - 1] + 'S' + SEQUENCE[position:]
    # Sulfurs are placed close to the residue 6 so it is close to the bond
    pdb = {'1AAA': {'chains': [SEQUENCE]}}
    original = module.NEARBY_DISTANCE
    module.NEARBY_DISTANCE = 60
    assert run(build_structure([mutated], []), pdb) == {'result': 'na'}
    module.NEARBY_DISTANCE = original
    assert '(SER) in the system' in capsys.readouterr().out
    assert run.register.get_warnings(DISULFIDE_BONDS_FLAG) == []
    assert run.register.tests[DISULFIDE_BONDS_FLAG] == 'na'


def test_far_mutation(run):
    """A mutation far from the bond does not change the result."""
    mutated = SEQUENCE[:43] + 'A' + SEQUENCE[44:]
    run(build_structure([mutated], []), {'1AAA': {'chains': [SEQUENCE]}})
    assert len(run.register.get_warnings(DISULFIDE_BONDS_FLAG)) == 1


def test_unresolved_cysteines(run):
    pdb = {'1AAA': {'chains': [SEQUENCE], 'unresolved': (5, 25)}}
    assert run(build_structure([SEQUENCE], BOND), pdb) == {'result': 'na'}
    assert run(build_structure([SEQUENCE], []), pdb) == {'result': 'na'}


def test_bond_between_copies(run, monkeypatch):
    """A bond between two copies of a protein is not expected inside a single copy."""
    def get_bonds(pdb):
        return {(('A', '1', 5), ('B', '1', 25)): 2.0, (('A', '1', 25), ('B', '1', 5)): 2.0}
    original = PDBProtein.__init__
    def init(self, *args):
        original(self, *args)
        self.bonds = get_bonds(self)
    monkeypatch.setattr(PDBProtein, '__init__', init)
    pdb = {'1AAA': {'chains': [SEQUENCE, SEQUENCE]}}
    # There is only one copy, so there is nothing missing
    assert run(build_structure([SEQUENCE], []), pdb) == {'result': True}
    dimer = [(('A', 5), ('B', 25)), (('A', 25), ('B', 5))]
    assert run(build_structure([SEQUENCE] * 2, dimer), pdb) == {'result': True}
    assert run(build_structure([SEQUENCE] * 2, []), pdb) == {'result': 'na'}
    warning, = run.register.get_warnings(DISULFIDE_BONDS_FLAG)
    assert '2 disulfide bonds are missing' in warning['description']


def test_uniprot_search(run):
    """Without PDB ids several entries are tried until cysteines are resolved."""
    pdbs = {'1AAA': {'chains': [SEQUENCE], 'unresolved': (5, 25)}, '1BBB': {'chains': [SEQUENCE]}, '1CCC': {'chains': [SEQUENCE]}}
    assert run(build_structure([SEQUENCE], BOND), pdbs, pdb_ids=[], protein_map=PROTEIN_MAP) == {'result': True}
    assert run.requested == ['1AAA', '1BBB']
    # Chains with no reference have nothing to be compared with
    assert run(build_structure([SEQUENCE], []), pdbs, pdb_ids=[],
        protein_map=[{'name': 'A', 'match': {'ref': 'noref'}}]) == {'result': 'na'}


def test_no_cysteines(run):
    assert run(build_structure([SEQUENCE.replace('C', 'S')], []), {'1AAA': {'chains': [SEQUENCE]}}) == {'result': 'na'}
    assert run.requested == []


def test_map_sequence_with_extra_residues():
    """Residues which are not in the reference must not shift the numeration."""
    assert map_sequence(SEQUENCE, 'GSHHHHHHGS' + SEQUENCE)[10 + 24] == 25
    assert map_sequence(SEQUENCE, 'WYRKLPNDEFWYRKLPNDEFWYRKL') == {}


def test_runs_before_metadata():
    """Warnings must be there when the project metadata is written, no matter the order of the requested tasks."""
    assert TaskResolver(include=['pmeta', 'stopology', 'disulfide']).project_tasks[0] == 'disulfide'
    assert TaskResolver().project_tasks[0] == 'disulfide'
