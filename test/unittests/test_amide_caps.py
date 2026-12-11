"""C-terminal amide caps are classified as amide whatever their residue name, so they are found as amidations."""
import pytest

from mddb_workflow.utils.structures import Structure

pytestmark = pytest.mark.CI

# An alanine with no hydrogens: N, CA, C, O, CB
ALANINE = [('N', 'N'), ('CA', 'C'), ('C', 'C'), ('O', 'O'), ('CB', 'C')]
ALANINE_BONDS = [(0, 1), (1, 2), (2, 3), (1, 4)]


def build_capped_alanine(cap_name: str, cap_atoms: list[tuple[str, str]],
                         cap_bonds: list[tuple[int, int]]) -> Structure:
    """Build an alanine followed by a C-terminal cap residue bonded to its carbonyl carbon (atom 2)."""
    atoms = [(name, element, 'ALA', 1) for name, element in ALANINE]
    atoms += [(name, element, cap_name, 2) for name, element in cap_atoms]
    lines = [f'ATOM  {index + 1:5d}  {name:<3} {residue:<4}A{number:4d}    '
             f'{index * 1.5:8.3f}{0:8.3f}{0:8.3f}  1.00  0.00          {element:>2}'
             for index, (name, element, residue, number) in enumerate(atoms)]
    structure = Structure.from_pdb('\n'.join(lines) + '\n')
    offset = len(ALANINE)
    bonded_pairs = ALANINE_BONDS + [(2, offset)] + [(first + offset, second + offset) for first, second in cap_bonds]
    bonds = [[] for _ in atoms]
    for first, second in bonded_pairs:
        bonds[first].append(second)
        bonds[second].append(first)
    structure.bonds = bonds
    return structure


@pytest.mark.parametrize('cap_name, cap_atoms, cap_bonds', [
    # N-methyl amide
    ('NME', [('N', 'N'), ('H', 'H'), ('C', 'C'), ('H1', 'H'), ('H2', 'H'), ('H3', 'H')],
     [(0, 1), (0, 2), (2, 3), (2, 4), (2, 5)]),
    # Plain amide as named in the PDB (e.g. written by OpenMM)
    ('NH2', [('N', 'N'), ('HN1', 'H'), ('HN2', 'H')], [(0, 1), (0, 2)]),
    # Plain amide as named in Amber
    ('NHE', [('N', 'N'), ('H1', 'H'), ('H2', 'H')], [(0, 1), (0, 2)]),
])
def test_amide_caps(cap_name, cap_atoms, cap_bonds):
    """C-terminal amide caps are classified as amides and make the capped residue an amidation PTM."""
    structure = build_capped_alanine(cap_name, cap_atoms, cap_bonds)
    assert structure.residues[0].classification == 'protein'
    assert structure.residues[1].classification == 'amide'
    assert list(structure.find_ptms()) == [{'name': 'Amidation', 'residue_index': 0}]
