from collections.abc import Collection
from itertools import combinations
from os import remove
from os.path import abspath
import urllib.request
import numpy as np
import requests
from Bio.PDB.MMCIF2Dict import MMCIF2Dict

from mddb_workflow.analyses.mindist import remove_view_script
from mddb_workflow.tools.generate_map import aligner, normalize_protein_sequence, read_uniprot_response
from mddb_workflow.tools.generate_topology import format_selection
from mddb_workflow.tools.structure_corrector import get_focus_commands, to_tcl_bonds
from mddb_workflow.utils.auxiliar import TestFailure, RequestError, RateLimitError, MISSING_BONDS
from mddb_workflow.utils.auxiliar import warn, retry_request, get_retry_after, request_pdb_data
from mddb_workflow.utils.auxiliar import download_mmcif, get_auxiliar_filepath, protein_residue_name_to_letter
from mddb_workflow.utils.constants import DISULFIDE_BONDS_FLAG, DISULFIDE_BONDS_VIEW_FILENAME
from mddb_workflow.utils.constants import NO_REFERABLE_FLAG, NOT_FOUND_FLAG
from mddb_workflow.utils.selections import Selection
from mddb_workflow.utils.type_hints import *

# Two sulfurs closer than this distance (Å) in the PDB are considered to be bonded
# A disulfide bond is around 2.05 Å long and not bonded sulfurs are rarely closer than 3.5 Å
DISULFIDE_DISTANCE = 3
# If any residue closer than this distance (Å) to the bond is different then we can not be sure the bond must be there
NEARBY_DISTANCE = 10
# A chain is compared to a PDB chain only if most of its aligned residues are identical
MIN_IDENTITY = 0.9
# The aligned region must cover at least this fraction of the shortest sequence
MIN_COVERAGE = 0.5
# Maximum number of PDB entries to be downloaded for every UniProt id
MAX_PDBS_PER_UNIPROT = 10

# A position in the sequence of a PDB entity: the entity id and the residue number, starting at 1
Position = tuple[str, int]


class PDBProtein:
    """Protein entities in a PDB entry, with their whole sequences and the coordinates of the resolved residues."""

    def __init__(self, pdb_id: str, mmcif_filepath: str):
        self.pdb_id = pdb_id
        mmcif = MMCIF2Dict(mmcif_filepath)
        # Read the whole sequence of every entity, including residues which are not resolved
        entity_residues = {}
        for entity, number, name in zip(mmcif.get('_entity_poly_seq.entity_id', []),
            mmcif.get('_entity_poly_seq.num', []), mmcif.get('_entity_poly_seq.mon_id', [])):
            # There may be several options for the same residue, in which case we keep the first one
            entity_residues.setdefault(entity, {}).setdefault(int(number), name)
        self.sequences = {}
        for entity, residues in entity_residues.items():
            sequence = ''.join(protein_residue_name_to_letter(residues[number]) for number in sorted(residues))
            sequence = normalize_protein_sequence(sequence)
            # Skip nucleic acids
            if all(letter == 'X' for letter in sequence): continue
            self.sequences[entity] = sequence
        # Read the resolved residues of every chain in the first model
        def get_field(name: str) -> list[str]:
            return mmcif[f'_atom_site.{name}']
        coords = np.array([get_field('Cartn_x'), get_field('Cartn_y'), get_field('Cartn_z')], dtype=float).T
        models = get_field('pdbx_PDB_model_num')
        # Atoms, the cysteine sulfurs and the label in the PDB format of every residue in every chain
        # Residues are identified by their chain, entity and number
        self.residue_coords = {}
        self.sulfurs = {}
        self.labels = {}
        for index, (model, chain, entity, number, name, atom_name, auth_chain, auth_number) in enumerate(zip(
            models, get_field('label_asym_id'), get_field('label_entity_id'), get_field('label_seq_id'),
            get_field('label_comp_id'), get_field('label_atom_id'), get_field('auth_asym_id'), get_field('auth_seq_id'))):
            if model != models[0]: break
            if entity not in self.sequences: continue
            residue = (chain, entity, int(number))
            self.residue_coords.setdefault(residue, []).append(coords[index])
            self.labels[residue] = f'{auth_chain}{auth_number}({name})'
            # Cysteines may have several alternate locations
            if atom_name == 'SG': self.sulfurs.setdefault(residue, []).append(coords[index])
        self.residue_coords = {residue: np.array(atoms) for residue, atoms in self.residue_coords.items()}
        self.sulfurs = {residue: np.array(atoms) for residue, atoms in self.sulfurs.items()}
        # Find disulfide bonds
        self.bonds = {}
        for residue_a, residue_b in combinations(self.sulfurs, 2):
            distance = get_min_distance(self.sulfurs[residue_a], self.sulfurs[residue_b])
            if distance < DISULFIDE_DISTANCE: self.bonds[(residue_a, residue_b)] = distance

    @property
    def resolved_cysteines(self) -> set[Position]:
        """Get the sequence positions of the cysteines whose sulfur is resolved in any chain."""
        return {residue[1:] for residue in self.sulfurs}

    def get_bonded_positions(self) -> dict[tuple[Position, Position], dict]:
        """Group bonds by sequence position, since the same protein may be repeated in several chains.

        For every pair of positions find if the bond is in the same chain (intra) or between chains (inter),
        if it is in all the copies of the protein where it could be and an example of the bond.
        """
        bonded = {}
        for (residue_a, residue_b), distance in self.bonds.items():
            if residue_a[1:] > residue_b[1:]: residue_a, residue_b = residue_b, residue_a
            data = bonded.setdefault((residue_a[1:], residue_b[1:]),
                {'intra': False, 'inter': False, 'bonded': set(), 'example': (residue_a, residue_b), 'distance': distance})
            data['intra' if residue_a[0] == residue_b[0] else 'inter'] = True
            data['bonded'] |= {residue_a, residue_b}
        for positions, data in bonded.items():
            copies = {residue for residue in self.sulfurs if residue[1:] in positions}
            data['in_all_copies'] = data.pop('bonded') == copies
        return bonded

    def get_nearby_residues(self, residues: tuple[tuple, tuple]) -> list[tuple]:
        """Get residues which are close to the sulfurs in the given cysteines, including the cysteines."""
        sulfurs = np.concatenate([self.sulfurs[residue] for residue in residues])
        return [residue for residue, atoms in self.residue_coords.items()
            if get_min_distance(atoms, sulfurs) < NEARBY_DISTANCE]


def get_min_distance(coords_a: np.ndarray, coords_b: np.ndarray) -> float:
    """Get the minimum distance between two groups of atoms."""
    return float(np.linalg.norm(coords_a[:, None] - coords_b[None], axis=-1).min())


def map_sequence(reference: str, sequence: str) -> dict[int, int]:
    """Align a sequence to a reference and get the reference residue number (starting at 1) of every sequence index.

    Return an empty map if sequences are not the same protein.
    """
    if all(letter == 'X' for letter in sequence): return {}
    alignments = aligner.align(reference, sequence)
    if len(alignments) == 0: return {}
    residue_map = {}
    identical = 0
    for (reference_start, _), (start, end) in zip(*alignments[0].aligned):
        for offset in range(end - start):
            reference_index, index = int(reference_start + offset), int(start + offset)
            residue_map[index] = reference_index + 1
            if reference[reference_index] == sequence[index]: identical += 1
    if len(residue_map) < MIN_COVERAGE * min(len(reference), len(sequence)): return {}
    if identical < MIN_IDENTITY * len(residue_map): return {}
    return residue_map


def get_uniprot_disulfides(uniprot_id: str) -> tuple[str, list[tuple[int, int, str]]]:
    """Get the sequence of a protein and its disulfide bonds according to UniProt.

    Every bond has the numbers of both cysteines and a description, which is empty for most bonds.
    Bonds with other proteins are not returned, since UniProt has no residue number for the other cysteine.
    """
    # Bonds are annotated in the canonical sequence, not in the isoforms (e.g. Q8WWI5-2)
    accession = uniprot_id.split('-')[0]
    request = urllib.request.Request(f'https://www.ebi.ac.uk/proteins/api/proteins/{accession}')
    request.add_header('Referer', 'https://www.uniprot.org/')
    response = read_uniprot_response(request)
    # Obsolete entries have no sequence
    if 'sequence' not in response: return '', []
    bonds = []
    for feature in response.get('features', []):
        if feature['type'] != 'DISULFID': continue
        begin, end = feature['begin'], feature['end']
        # Some positions are unknown
        if not begin.isdigit() or not end.isdigit() or begin == end: continue
        bonds.append((int(begin), int(end), feature.get('description') or ''))
    return response['sequence']['sequence'], bonds


@retry_request
def get_uniprot_pdb_ids(uniprot_id: str) -> list[str]:
    """Get PDB ids including a protein, sorted by coverage and resolution, according to the PDBe."""
    # The PDBe does not support isoforms (e.g. Q8WWI5-2)
    accession = uniprot_id.split('-')[0]
    response = requests.get(f'https://www.ebi.ac.uk/pdbe/api/mappings/best_structures/{accession}', timeout=60)
    # The API answers 404 when there are no structures for the protein
    if response.status_code == 404: return []
    if response.status_code == 429:
        raise RateLimitError(f'Too many requests to the PDBe API for {accession}',
            retry_after=get_retry_after(response.headers))
    if response.status_code != 200:
        raise RequestError(f'Something went wrong with the PDBe API request for {accession} '
            f'(error {response.status_code}): {response.text}')
    # The same PDB is repeated for every chain
    return list(dict.fromkeys(entry['pdb_id'].upper() for entry in response.json()[accession]))


def get_pdb_protein(pdb_id: str) -> Optional[PDBProtein]:
    """Download a PDB entry and read its proteins. Return None if the PDB does not exist."""
    # Obsolete entries are replaced
    entry = request_pdb_data(pdb_id, 'query ($id: String!) { entry(entry_id: $id) { rcsb_id } }')
    if entry is None: return None
    pdb_id = entry['rcsb_id']
    mmcif_filepath = get_auxiliar_filepath(f'.{pdb_id}_disulfides.cif')
    download_mmcif(pdb_id, mmcif_filepath)
    pdb_protein = PDBProtein(pdb_id, mmcif_filepath)
    remove(mmcif_filepath)
    return pdb_protein


def get_residue_sulfurs(residue: 'Residue') -> list['Atom']:
    """Get the sulfur atoms of a cysteine."""
    if protein_residue_name_to_letter(residue.name) != 'C': return []
    return [atom for atom in residue.atoms if atom.element == 'S']


def find_disulfides(structure: 'Structure', cysteines: list['Residue']) -> set[tuple[int, int]]:
    """Get pairs of residue indices whose sulfurs are bonded."""
    sulfur_residues = {atom.index: residue.index for residue in cysteines for atom in get_residue_sulfurs(residue)}
    disulfides = set()
    for atom_index, residue_index in sulfur_residues.items():
        for bonded_index in structure.bonds[atom_index]:
            other_index = sulfur_residues.get(bonded_index, None)
            if other_index is None or other_index == residue_index: continue
            disulfides.add(tuple(sorted((residue_index, other_index))))
    return disulfides


class DisulfideComparison:
    """Compare disulfide bonds in the structure to disulfide bonds in UniProt and in PDB entries.

    UniProt is the most reliable source, but it does not tell which residues are bonded between different proteins.
    When a pair of cysteines may be compared to several PDB entries only the first one is used.
    """

    def __init__(self, structure: 'Structure'):
        self.structure = structure
        self.chains = structure.get_parsed_chains(only_protein=True)
        chain_residues = [structure.residues[index] for chain in self.chains for index in chain['residue_indices']]
        self.cysteines = [residue for residue in chain_residues if get_residue_sulfurs(residue)]
        self.disulfides = find_disulfides(structure, self.cysteines)
        # Residues which have been already compared to any PDB
        self.compared_residues = set()
        # Bonds in the structure which are also in UniProt or in the PDB
        self.confirmed = set()
        # Bonds in the structure which are not in the PDB, although both cysteines are resolved
        self.unexpected = []
        # Bonds in UniProt which are missing in the structure
        self.missing = []
        # Bonds in the PDB, but not in UniProt, which are missing in the structure
        self.pdb_missing = []
        # Bonds in UniProt and in the PDB which are missing in the structure, but there is a reason to not be sure
        # e.g. a mutation close to the bond
        self.uncertain = []
        self.pdb_uncertain = []

    def are_compared(self, residue_indices: Collection[int]) -> bool:
        """Check if all residues have been compared already."""
        return set(residue_indices).issubset(self.compared_residues)

    def compare_uniprot(self, uniprot_id: str, reference: str, bonds: list[tuple[int, int, str]]):
        """Compare the bonds in all chains to the bonds in UniProt."""
        if not bonds: return
        # Find the residue in every chain for every number in the reference sequence
        chain_numbers = {}
        for chain in self.chains:
            sequence_map = map_sequence(normalize_protein_sequence(reference), normalize_protein_sequence(chain['sequence']))
            if not sequence_map: continue
            chain_numbers[chain['name']] = {number: chain['residue_indices'][index] for index, number in sequence_map.items()}
        # Some cysteines have several possible bonds
        partners = {}
        for number_a, number_b, _ in bonds:
            partners.setdefault(number_a, set()).add(number_b)
            partners.setdefault(number_b, set()).add(number_a)
        residue_numbers = {index: number for numbers in chain_numbers.values() for number, index in numbers.items()}
        satisfied = set()
        for bond in self.disulfides:
            number_a, number_b = [residue_numbers.get(index, None) for index in bond]
            if number_b not in partners.get(number_a, set()): continue
            self.confirmed.add(bond)
            satisfied |= set(bond)
        for number_a, number_b, description in bonds:
            for chain_a, numbers in chain_numbers.items():
                # Both cysteines are usually in the same chain, unless the protein was cut
                other_chains = [chain for chain, others in chain_numbers.items()
                    if number_b in others and number_a not in others]
                chain_b = chain_a if number_b in numbers else next(iter(other_chains), None)
                # Skip the bond if any of the cysteines is not in the system
                if number_a not in numbers or chain_b is None: continue
                residues = (numbers[number_a], chain_numbers[chain_b][number_b])
                if satisfied & set(residues): continue
                missing = {'residues': sorted(residues), 'source': f'UniProt {uniprot_id}: {number_a} — {number_b}'}
                reasons = self.get_nearby_mutations(residues, reference, residue_numbers)
                # Bonds with a description happen only in some conditions (e.g. redox-active)
                if description: reasons.append(f'this bond has the following description in UniProt: {description}')
                if reasons: self.uncertain.append({**missing, 'reasons': reasons})
                else: self.missing.append(missing)

    def get_nearby_mutations(self, bond: tuple[int, int], reference: str, residue_numbers: dict[int, int]) -> list[str]:
        """Find residues close to two cysteines, including them, which are different in the UniProt sequence."""
        cysteines = [self.structure.residues[index] for index in bond]
        cysteine_coords = np.array([atom.coords for residue in cysteines for atom in residue.atoms])
        mutations = []
        for chain in self.chains:
            if chain['name'] not in {residue.chain.name for residue in cysteines}: continue
            for index in chain['residue_indices']:
                residue = self.structure.residues[index]
                letter = protein_residue_name_to_letter(residue.name)
                # Skip residues which are not in the reference or can not be compared
                if letter == 'X' or index not in residue_numbers: continue
                number = residue_numbers[index]
                if reference[number - 1] == letter: continue
                coords = np.array([atom.coords for atom in residue.atoms])
                if get_min_distance(coords, cysteine_coords) < NEARBY_DISTANCE:
                    mutations.append(f'{residue.label} in the system is {reference[number - 1]}{number} in UniProt')
        return mutations

    def is_reported(self, bond: Collection[int]) -> bool:
        """Check if a missing bond has been already found."""
        return any(set(missing['residues']) == set(bond) for missing in
            [*self.missing, *self.uncertain, *self.pdb_missing, *self.pdb_uncertain])

    def compare(self, pdb: PDBProtein):
        """Compare all bonds to the bonds in a PDB entry."""
        # Find the residues in the structure for every position in the PDB sequences, one per chain at most
        position_residues = {}
        residue_positions = {}
        for entity, reference in pdb.sequences.items():
            for chain in self.chains:
                sequence_map = map_sequence(reference, normalize_protein_sequence(chain['sequence']))
                for index, number in sequence_map.items():
                    residue_index = chain['residue_indices'][index]
                    position_residues.setdefault((entity, number), {})[chain['name']] = residue_index
                    residue_positions.setdefault(residue_index, set()).add((entity, number))
        if not residue_positions:
            print(f'  No chain matches the proteins in {pdb.pdb_id}')
            return
        bonded_positions = pdb.get_bonded_positions()
        resolved = pdb.resolved_cysteines
        self._compare_structure_bonds(pdb, residue_positions, bonded_positions, resolved)
        self._compare_pdb_bonds(pdb, position_residues, bonded_positions)
        for position in resolved:
            self.compared_residues |= set(position_residues.get(position, {}).values())

    def _compare_structure_bonds(self, pdb: PDBProtein, residue_positions: dict, bonded_positions: dict, resolved: set):
        """Find which bonds in the structure are also in the PDB."""
        for bond in self.disulfides:
            if bond in self.confirmed or self.are_compared(bond): continue
            pairs = [tuple(sorted((a, b))) for a in residue_positions.get(bond[0], set()) & resolved
                for b in residue_positions.get(bond[1], set()) & resolved]
            if any(pair in bonded_positions for pair in pairs):
                self.confirmed.add(bond)
                continue
            # A bond between two copies of a protein can not be found in a PDB with one single copy
            chain_a, chain_b = [self.structure.residues[index].chain.name for index in bond]
            if chain_a != chain_b:
                pairs = [(a, b) for a, b in pairs if a[0] != b[0]
                    or len({residue[0] for residue in pdb.residue_coords if residue[1] == a[0]}) > 1]
            if pairs: self.unexpected.append((bond, pdb.pdb_id))

    def _compare_pdb_bonds(self, pdb: PDBProtein, position_residues: dict, bonded_positions: dict):
        """Find which bonds in the PDB are missing in the structure."""
        for (position_a, position_b), data in bonded_positions.items():
            residues_a, residues_b = position_residues.get(position_a, {}), position_residues.get(position_b, {})

            def may_be_bonded(chain_a: str, chain_b: str) -> bool:
                """Check if the bond is expected between two chains.

                Bonds inside a protein are expected in the same chain, while bonds between copies
                of the same protein are expected in different chains.
                """
                if position_a[0] != position_b[0]: return True
                return data['intra'] if chain_a == chain_b else data['inter']
            candidates = [((index_a, index_b), (chain_a, chain_b))
                for chain_a, index_a in residues_a.items() for chain_b, index_b in residues_b.items()
                if index_a != index_b and may_be_bonded(chain_a, chain_b)]
            # Discard residues which already have this bond
            bonded = {index for bond, _ in candidates if tuple(sorted(bond)) in self.disulfides for index in bond}
            candidates = [(bond, chains) for bond, chains in candidates
                if not bonded & set(bond) and not self.are_compared(bond)]
            # If there are several candidates (e.g. several copies of the protein) then the closest ones go first
            candidates.sort(key=lambda candidate: self.get_distance(candidate[0]))
            for bond, chains in candidates:
                if bonded & set(bond): continue
                bonded |= set(bond)
                if self.is_reported(bond): continue
                pdb_label = ' — '.join(pdb.labels[residue] for residue in data['example'])
                missing = {'residues': sorted(bond), 'source': f'PDB {pdb.pdb_id}: {pdb_label} ({data["distance"]:.2f} Å)'}
                reasons = self.get_nearby_differences(pdb, data['example'], chains, position_residues)
                if not data['in_all_copies']:
                    reasons.append('the bond is not in all the copies of the protein in the PDB')
                if reasons: self.pdb_uncertain.append({**missing, 'reasons': reasons})
                else: self.pdb_missing.append(missing)

    def get_distance(self, residue_indices: Collection[int]) -> float:
        """Get the minimum distance between the atoms of two residues."""
        coords_a, coords_b = [np.array([atom.coords for atom in self.structure.residues[index].atoms])
            for index in residue_indices]
        return get_min_distance(coords_a, coords_b)

    def get_nearby_differences(self, pdb: PDBProtein, pdb_bond: tuple, chains: tuple, position_residues: dict) -> list[str]:
        """Find residues close to a bond in the PDB which are different or missing in the structure."""
        # Chains in the structure to be compared to every protein in the bond
        entity_chains = {}
        for pdb_residue, chain in zip(pdb_bond, chains):
            entity_chains.setdefault(pdb_residue[1], set()).add(chain)
        differences = []
        for pdb_residue in pdb.get_nearby_residues(pdb_bond):
            _, entity, number = pdb_residue
            letter = pdb.sequences[entity][number - 1]
            # Modified residues can not be compared
            if letter == 'X': continue
            for chain in sorted(entity_chains.get(entity, [])):
                residue_index = position_residues.get((entity, number), {}).get(chain, None)
                if residue_index is None:
                    differences.append(f'{pdb.labels[pdb_residue]} in the PDB is missing in chain {chain}')
                    continue
                residue = self.structure.residues[residue_index]
                if protein_residue_name_to_letter(residue.name) != letter:
                    differences.append(f'{pdb.labels[pdb_residue]} in the PDB is {residue.label} in the system')
        return list(dict.fromkeys(differences))


def write_disulfides_view_script(
    script_filename: str,
    structure_filename: str,
    cysteines: 'Selection',
    missing_bonds: list[tuple[int, int]],
):
    """Write a VMD script to see the missing disulfide bonds.

    The affected cysteines are shown in licorice and their sulfurs as spheres.
    Missing bonds are drawn as red dashed lines.
    """
    sulfurs = Selection(sorted(set(index for bond in missing_bonds for index in bond)))
    commands = [
        '# Missing disulfide bonds',
        f'mol new {{{abspath(structure_filename)}}} waitfor all',
        'set main [molinfo top]',
        'mol delrep 0 $main',
        # The whole protein
        'mol representation NewCartoon',
        'mol color Chain',
        'mol selection {protein}',
        'mol material Transparent',
        'mol addrep $main',
        # The affected cysteines
        'mol representation Licorice 0.2',
        'mol color Name',
        f'mol selection {{{cysteines.to_vmd()}}}',
        'mol material Opaque',
        'mol addrep $main',
        'mol representation VDW 0.4',
        f'mol selection {{{sulfurs.to_vmd()}}}',
        'mol addrep $main',
        # Missing bonds
        'graphics $main color red',
        f'foreach bond {to_tcl_bonds(missing_bonds)} {{',
        # Every sulfur is selected apart to keep the order
        '    lassign $bond a b',
        '    set start [measure center [atomselect $main "index $a"]]',
        '    set end [measure center [atomselect $main "index $b"]]',
        '    graphics $main line $start $end width 4 style dashed',
        '}',
        # Center the view in the affected cysteines and zoom in
        *get_focus_commands(cysteines),
        'puts "Cysteines which should be bonded are shown in licorice and their sulfurs as spheres"',
        'puts "Missing disulfide bonds are drawn as red dashed lines"',
    ]
    with open(script_filename, 'w') as script_file:
        script_file.write('\n'.join(commands) + '\n')


def get_uniprot_cysteines(comparison: DisulfideComparison, protein_map: list[dict]) -> dict[str, set[int]]:
    """Get the residue indices of the cysteines of every UniProt id."""
    chain_residues = {chain['name']: set(chain['residue_indices']) for chain in comparison.chains}
    cysteine_indices = {residue.index for residue in comparison.cysteines}
    uniprot_cysteines = {}
    for chain_data in protein_map:
        reference = chain_data['match']['ref']
        if not reference or reference in (NO_REFERABLE_FLAG, NOT_FOUND_FLAG): continue
        cysteines = chain_residues[chain_data['name']] & cysteine_indices
        if cysteines: uniprot_cysteines.setdefault(reference['uniprot'], set()).update(cysteines)
    return uniprot_cysteines


def compare_to_pdbs(comparison: DisulfideComparison, pdb_ids: list[str], uniprot_cysteines: dict[str, set[int]]):
    """Compare the structure to the PDB ids in the inputs or, if there are none, to PDB entries with the same UniProt ids."""
    if pdb_ids:
        for pdb_id in pdb_ids:
            print(f' Comparing disulfide bonds to PDB {pdb_id}')
            pdb = get_pdb_protein(pdb_id)
            if pdb: comparison.compare(pdb)
        return
    compared_pdb_ids = set()
    for uniprot_id, cysteines in uniprot_cysteines.items():
        uniprot_pdb_ids = get_uniprot_pdb_ids(uniprot_id)
        print(f' There are {len(uniprot_pdb_ids)} PDB entries with UniProt {uniprot_id}')
        for pdb_id in uniprot_pdb_ids[:MAX_PDBS_PER_UNIPROT]:
            # Stop when all cysteines have been found
            if comparison.are_compared(cysteines): break
            if pdb_id in compared_pdb_ids: continue
            compared_pdb_ids.add(pdb_id)
            print(f' Comparing disulfide bonds to PDB {pdb_id}')
            pdb = get_pdb_protein(pdb_id)
            if pdb: comparison.compare(pdb)


def check_disulfides(
    structure: 'Structure',
    structure_file: 'File',
    pdb_ids: list[str],
    protein_map: list[dict],
    register: 'Register',
    mercy: list[str],
) -> dict:
    """Check that known disulfide bonds are in the system.

    UniProt is the most reliable source: the test fails if a bond in UniProt is missing in the system.
    PDB entries are used to find other bonds, such as the ones between different proteins.
    If they are missing there is only a warning, since close sulfurs in the PDB do not mean they are always bonded.
    The PDB ids in the inputs file are used. If there are none then PDB entries with the same UniProt ids are searched.
    """
    view_filename = f'{register.file.basepath}/{DISULFIDE_BONDS_VIEW_FILENAME}'
    # Remove the results from previous runs
    register.remove_warnings(DISULFIDE_BONDS_FLAG)
    remove_view_script(view_filename)

    def set_not_applicable(reason: str) -> dict:
        print(f' Test is not applicable: {reason}')
        register.update_test(DISULFIDE_BONDS_FLAG, 'na')
        return {'result': 'na'}
    if any(bonds == MISSING_BONDS for bonds in structure.bonds):
        return set_not_applicable('there are missing bonds')
    comparison = DisulfideComparison(structure)
    if not comparison.cysteines:
        return set_not_applicable('there are no cysteines')
    uniprot_cysteines = get_uniprot_cysteines(comparison, protein_map)
    for uniprot_id in uniprot_cysteines:
        reference, bonds = get_uniprot_disulfides(uniprot_id)
        print(f' There are {len(bonds)} disulfide bonds in UniProt {uniprot_id}')
        comparison.compare_uniprot(uniprot_id, reference, bonds)
    compare_to_pdbs(comparison, pdb_ids, uniprot_cysteines)

    def get_bond_label(residue_indices: Collection[int]) -> str:
        return ' — '.join(structure.residues[index].label for index in residue_indices)
    print(f' {len(comparison.confirmed)} of {len(comparison.disulfides)} disulfide bonds in the system are also in UniProt or in the PDB')
    unexpected_bonds = {bond for bond, _ in comparison.unexpected}
    unknown_bonds = comparison.disulfides - comparison.confirmed - unexpected_bonds
    for bond in sorted(unknown_bonds):
        print(f'  {get_bond_label(bond)} can not be checked: it is not in UniProt and these cysteines are not resolved in any PDB')
    for bond, pdb_id in comparison.unexpected:
        warn(f'Disulfide bond {get_bond_label(bond)} is not in UniProt neither in PDB {pdb_id}')
    # These warnings are only for the workflow user, so they are not saved in the register
    for missing in comparison.uncertain + comparison.pdb_uncertain:
        warn(f'A disulfide bond is missing in the system: {get_bond_label(missing["residues"])}. In {missing["source"]}\n'
            'However we can not be sure it should be there:\n  ' + '\n  '.join(missing['reasons']))

    def get_sulfurs(missing: dict) -> list['Atom']:
        return [get_residue_sulfurs(structure.residues[index])[0] for index in missing['residues']]

    def get_description(missing_bonds: list[dict]) -> str:
        description = f'{len(missing_bonds)} disulfide bonds are missing:'
        for missing in missing_bonds:
            distance = get_min_distance(*[np.array([atom.coords]) for atom in get_sulfurs(missing)])
            description += f'\n  {get_bond_label(missing["residues"])} ({distance:.2f} Å). In {missing["source"]}'
        return description

    def get_cysteines(missing_bonds: list[dict]) -> 'Selection':
        return Selection(sorted(atom_index for missing in missing_bonds
            for index in missing['residues'] for atom_index in structure.residues[index].atom_indices))
    # Write a VMD script for the user to see missing bonds
    view_hint = f'To see the missing disulfide bonds run:\n  vmd -e {view_filename}'
    all_missing = comparison.missing + comparison.pdb_missing
    if all_missing:
        write_disulfides_view_script(view_filename, structure_file.path, get_cysteines(all_missing),
            [tuple(atom.index for atom in get_sulfurs(missing)) for missing in all_missing])
    if comparison.missing:
        register.update_test(DISULFIDE_BONDS_FLAG, False)
        message = 'Some disulfide bonds in UniProt are missing in the system.'
        description = get_description(comparison.missing)
        if DISULFIDE_BONDS_FLAG not in mercy:
            raise TestFailure(f'{message}\n{description}\n{view_hint}\n'
                f'If these bonds are missing on purpose you can use the "--mercy {DISULFIDE_BONDS_FLAG}" flag to continue.')
        # Residues to be shown in the client
        data = {'selection': format_selection(structure, get_cysteines(comparison.missing))}
        register.add_warning(DISULFIDE_BONDS_FLAG, message, description, data)
    # Bonds which are only in the PDB are never lethal
    if comparison.pdb_missing:
        data = {'selection': format_selection(structure, get_cysteines(comparison.pdb_missing))}
        register.add_warning(DISULFIDE_BONDS_FLAG, 'Some disulfide bonds in the PDB are missing in the system.',
            get_description(comparison.pdb_missing), data)
    if all_missing: print(f' {view_hint}')
    if comparison.missing: return {'result': False}
    if comparison.uncertain:
        return set_not_applicable('we can not be sure about some of the missing disulfide bonds')
    # If there is no bond to check then all cysteines must be resolved in the PDB to know that they are not bonded
    nothing_missing = not comparison.pdb_missing and not comparison.pdb_uncertain \
        and comparison.are_compared([residue.index for residue in comparison.cysteines])
    if not comparison.confirmed and not nothing_missing:
        return set_not_applicable('there is no known disulfide bond to be checked')
    print(' Test has passed successfully')
    register.update_test(DISULFIDE_BONDS_FLAG, True)
    return {'result': True}
