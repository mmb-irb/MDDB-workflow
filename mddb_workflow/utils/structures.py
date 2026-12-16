# Main handler of the toolbelt
import os
import re
import math
import pytraj
import MDAnalysis
import numpy as np
import networkx as nx
from bisect import bisect

from mddb_workflow.utils.file import File
from mddb_workflow.utils.selections import Selection
from mddb_workflow.utils.vmd_spells import get_vmd_selection_atom_indices, get_covalent_bonds, VMD_MMCIF_ELEMENTS
from mddb_workflow.utils.mdt_spells import sort_trajectory_atoms
from mddb_workflow.utils.gmx_spells import make_index, read_ndx
from mddb_workflow.utils.auxiliar import InputError, ToolError, MISSING_BONDS
from mddb_workflow.utils.auxiliar import is_imported, residue_name_to_letter, otherwise, warn, protein_residue_name_to_letter
from mddb_workflow.utils.auxiliar import get_auxiliar_filepath, download_mmcif
from mddb_workflow.utils.constants import SUPPORTED_ION_ELEMENTS, SUPPORTED_ELEMENTS
from mddb_workflow.utils.constants import STANDARD_COUNTER_CATION_ATOM_NAMES, STANDARD_COUNTER_ANION_ATOM_NAMES
from mddb_workflow.utils.constants import STANDARD_SOLVENT_RESIDUE_NAMES, STANDARD_COUNTER_ION_ATOM_NAMES
from mddb_workflow.utils.constants import STANDARD_DUMMY_ATOM_NAMES, DUMMY_ATOM_ELEMENT, CG_ATOM_ELEMENT
from mddb_workflow.utils.constants import PROTEIN_RESIDUE_NAME_LETTERS, NUCLEIC_RESIDUE_NAME_LETTERS
from mddb_workflow.utils.constants import DNA_RESIDUE_NAME_LETTERS, RNA_RESIDUE_NAME_LETTERS
from mddb_workflow.utils.constants import FATTY_RESIDUE_NAMES, STEROID_RESIDUE_NAMES, MIN_LEAFLET_LIPIDS
from mddb_workflow.utils.constants import SIRAH_ION_RESIDUE_NAMES
from mddb_workflow.utils.constants import AVAILABLE_CAPS, AVAILABLE_LOWS, AVAILABLE_LETTERS
from mddb_workflow.tools.cg_lipids import coarse_grain_lipid_classification
from mddb_workflow.utils.type_hints import *


def get_auxiliar_pdb_filepath() -> str:
    """Get the path of the auxiliar structure file to be used by this class when it needs to write to disk.
    Note that this must be requested from a function, or the globals may be not updated.
    """
    return get_auxiliar_filepath('.auxiliar_structure.pdb')


def get_auxiliar_vmd_filepath(vmd_format: str) -> str:
    """Get the path of the auxiliar structure file to be read by VMD.
    Note that this must be requested from a function, or the globals may be not updated.
    """
    return get_auxiliar_filepath(f'.auxiliar_structure.{vmd_format}')


# Set some specific constants
ATOMS_PER_AMINOACID_LIMIT = 30

# Residue names of C-terminal amide caps: N-methyl amide (NME) and plain amide (NH2 in the PDB, NHE in Amber)
AMIDE_CAP_RESIDUE_NAMES = {'NME', 'NH2', 'NHE'}

# Set the limits to warn about chains which are probably wrongly assigned
# Number of chains made of a single residue with the same residue name
SUSPICIOUS_SINGLE_RESIDUE_CHAINS = 10
# Ratio between the number of chains and residues
SUSPICIOUS_CHAINS_PER_RESIDUE = 0.5

# Set letters to be found in alphanumerical bases
hexadecimal_letters = set(AVAILABLE_CAPS[:6] + AVAILABLE_LOWS[:6])
alphanumerical_letters = set(AVAILABLE_CAPS[6:] + AVAILABLE_LOWS[6:])
# Residue numbers which do not fit in 4 decimal characters are written in hexadecimal from 10000 (2710) on,
# while lower numbers stay decimal (VMD and generate_pdb do so)
FIRST_HEXADECIMAL_RESIDUE_NUMBER = 10000
# How far apart consecutive residue numbers of a chain may be to read a number without hexadecimal letters
# (e.g. '2719') as part of a hexadecimal run, so gaps are tolerated but a decimal number is not mistaken for one
HEXADECIMAL_RUN_MAX_GAP = 1000

# Set the expected number of bonds for each atom according to its element
coherent_bonds_with_hydrogen = {
    'H': {'min': 1, 'max': 1},
    'O': {'min': 1, 'max': 2},
    'N': {'min': 1, 'max': 4},
    'C': {'min': 2, 'max': 4},
    'S': {'min': 1, 'max': 6},
    'P': {'min': 2, 'max': 6},
}
# WARNING: Not deeply tested
coherent_bonds_without_hydrogen = {
    'O': {'min': 0, 'max': 2},
    'N': {'min': 1, 'max': 3},
    'C': {'min': 1, 'max': 3},
    'S': {'min': 1, 'max': 4},
    'P': {'min': 2, 'max': 4},
}
# Set the expected number of bonds for atoms in united atom residues (e.g. GROMOS, Berger lipids)
# Their carbons have the hydrogens absorbed so they may have as few bonds as in a structure without hydrogens
# e.g. a terminal methyl is a single carbon with 1 bond
# However polar hydrogens may be still explicit and absorbed hydrogens never add bonds
# So they may have as many bonds as in a structure with hydrogens (e.g. quaternary carbons, ammonium nitrogens)
coherent_bonds_united_atom = {
    element: {
        'min': coherent_bonds_without_hydrogen.get(element, limits)['min'],
        'max': limits['max'],
    } for element, limits in coherent_bonds_with_hydrogen.items()
}

# Set the limit of residue numbers according to PDB format (4 characters, starts count at 1)
# This means the last number is 9999 and it is equivalent to index 9998
pdb_last_decimal_residue_index = 9998

# Set the flag mmCIF uses to state missing files
MMCIF_MISSING_VALUE = '?'
# Set the flag mmCIF uses to state values which do not apply
MMCIF_INAPPLICABLE_VALUE = '.'
# Set the mmCIF atom site fields we write, in order
MMCIF_ATOM_FIELDS = ['group_PDB', 'id', 'type_symbol', 'label_atom_id', 'label_alt_id', 'label_comp_id',
    'label_asym_id', 'label_entity_id', 'label_seq_id', 'pdbx_PDB_ins_code', 'Cartn_x', 'Cartn_y', 'Cartn_z',
    'occupancy', 'B_iso_or_equiv', 'pdbx_formal_charge', 'auth_seq_id', 'auth_comp_id', 'auth_asym_id',
    'auth_atom_id', 'pdbx_PDB_model_num']
# Set the prefix of atom field names in the header of the mmCIF atom table
MMCIF_ATOM_FIELD_PREFIX = '_atom_site.'
# Set the mmCIF line headers of lines with atom data
MMCIF_ATOM_HEADERS = {'ATOM', 'HETATM', 'ANISOU'}


class Atom:
    """An atom class."""

    def __init__(self,
        name: Optional[str] = None,
        element: Optional[str] = None,
        coords: Optional[Coords] = None,
        ):
        self.name = name
        self.element = element
        self.coords = tuple(coords) if coords else None
        # Set variables to store references to other related instances
        # These variables will be set further by the structure
        self._structure = None
        self._index = None
        self._residue_index = None

    def __repr__(self):
        return f'<Atom {self.name}>'

    def __eq__(self, other):
        if type(self) != type(other):
            return False
        return self._residue_index == other._residue_index and self.name == other.name

    def __hash__(self):
        return hash((self.index))

    def get_structure(self) -> Optional['Structure']:
        """Get the parent structure (read only).
        This value is set by the structure itself.
        """
        return self._structure
    structure: 'Structure' = property(get_structure, None, None, "The parent structure (read only)")

    def get_index(self) -> Optional[int]:
        """Get the residue index according to parent structure residues (read only).
        This value is set by the structure itself.
        """
        return self._index
    index = property(get_index, None, None, "The residue index according to parent structure residues (read only)")

    def get_residue_index(self) -> int:
        """Get the atom residue index according to parent structure residues.
        If residue index is set then make changes in all the structure to make this change coherent.
        """
        return self._residue_index
    def set_residue_index(self, new_residue_index: int):
        """Set the atom residue index, moving the atom to the new residue."""
        # If the new residue index is the current residue index then do nothing
        # WARNING: It is important to stop this here or it could delete a residue which is not to be deleted
        if new_residue_index == self.residue_index:
            return
        # If there is not strucutre yet it means the residue is beeing set before the structure
        # We just save the residue index and wait for the structure to be set
        if not self.structure:
            self._residue_index = new_residue_index
            return
        # Relational indices are updated through a top-down hierarchy
        # Affected residues are the ones to update this atom internal residue index
        new_residue = self.structure.residues[new_residue_index]
        new_residue.add_atom(self)
    residue_index = property(get_residue_index, set_residue_index, None,
                             "The atom residue index according to parent structure residues")

    def get_residue(self) -> Optional['Residue']:
        """Get the atom residue.
        If residue is set then make changes in all the structure to make this change coherent.
        """
        # If there is not strucutre yet it means the atom is beeing set before the structure
        # In this case it is not possible to get related residues in the structure
        # It also may happend that the residue is missing because the atom has been set rawly
        if not self.structure or self.residue_index == None:
            return None
        # Get the residue in the structure according to the residue index
        return self.structure.residues[self.residue_index]
    def set_residue(self, new_residue: 'Residue'):
        """Find the new residue index and set it as the atom residue index.
        Note that the residue must be set in the structure already.
        """
        new_residue_index = new_residue.index
        if new_residue_index == None:
            raise ValueError(f'Residue {new_residue} is not set in the structure')
        self.set_residue_index(new_residue_index)
    residue: 'Residue' = property(get_residue, set_residue, None, "The atom residue")

    def get_chain_index(self) -> Optional[int]:
        """Get the atom chain index according to parent structure chains."""
        # The residue may be missing if the atom has been set rawly
        if not self.residue:
            return None
        return self.residue.chain_index
    def set_chain_index(self, new_chain_index: int):
        """Set the atom chain index, moving the atom to the new chain."""
        # If the new chain index is the current chain index do nothing
        # WARNING: It is important to stop this here or it could delete a chain which is not to be deleted
        if new_chain_index == self.chain_index: return
        # If there is not strucutre yet it means the chain is beeing set before the structure
        # We just save the chain index and wait for the structure to be set
        if not self.structure:
            raise RuntimeError('Trying to set chain of a tom with no structure')
        # Relational indices are updated through a top-down hierarchy
        # Affected chains are the ones to update this residue internal chain index
        # WARNING: It is critical to find the new chain before removing/adding residues
        # WARNING: It may happend that we remove the last residue in the current chain and the current chain is purged
        # WARNING: Thus the 'new_chain_index' would be obsolete since the structure.chains list would have changed
        new_chain = self.structure.chains[new_chain_index]
        new_chain.add_atom(self)
    chain_index = property(get_chain_index, set_chain_index, None,
                           "The atom chain index according to parent structure chains")

    def get_chain(self) -> Optional['Chain']:
        """Get the atom chain (read only).
        In order to change the chain it must be changed in the atom residue.
        """
        # If there is not strucutre yet it means the atom is beeing set before the structure
        # In this case it is not possible to get related residues in the structure
        # It also may happend that the chain is missing because the atom has been set rawly
        if not self.structure or self.chain_index == None:
            return None
        # Get the chain in the structure according to the chain index
        return self.structure.chains[self.chain_index]
    def set_chain(self, new_chain: Union['Chain', str]):
        """Set the atom chain, given the chain or its name."""
        # In case the chain is just a string we must find/create the corresponding chain
        if type(new_chain) == str:
            # Get the residue structure
            structure = self.structure
            if not structure:
                raise ValueError(f'Cannot find the corresponding {new_chain} chain without the structure')
            # Get the chain with this name or create it if does not exist yet
            new_chain = structure.find_or_create_chain(new_chain)
        # Find the new chain index and set it as the residue chain index
        # Note that the chain must be set in the structure already
        self.set_chain_index(new_chain.index)

    chain: 'Chain' = property(get_chain, set_chain, None, "The atom chain")

    def get_bonds(self,
        skip_ions: bool = False,
        skip_dummies: bool = False,
        only_residue: bool = False,
        safe: bool = True,
        ) -> Optional[list[int]]:
        """Get indices of other atoms in the structure which are covalently bonded to this atom."""
        if not self.structure:
            raise ValueError('The atom has not a structure defined')
        if self.index == None:
            raise ValueError('The atom has not an index defined')
        bonds = self.structure.get_bonds(safe)[self.index]
        # If the skip ions argument is passed then remove atom indices of supported ion atoms
        if skip_ions:
            bonds = list(set(bonds) - self.structure.ion_atom_indices)
        if skip_dummies:
            bonds = list(set(bonds) - self.structure.dummy_atom_indices)
        if only_residue:
            bonds = list(set(bonds).intersection(set(self.residue.atom_indices)))
        return bonds

    # Atoms indices of atoms in the structure which are covalently bonded to this atom
    bonds = property(get_bonds, None, None,
                     'Atoms indices of atoms in the structure which are covalently bonded to this atom')

    def get_bonded_atoms(self) -> list['Atom']:
        """Get bonded atoms."""
        return [self.structure.atoms[atom_index] for atom_index in self.bonds]

    def get_selection(self) -> 'Selection':
        """Generate a selection for this atom."""
        return Selection([self.index])

    def clone(self) -> 'Atom':
        """Copy the atom name, element and coordinates into a new atom."""
        return Atom(self.name, self.element, self.coords)

    def copy(self) -> 'Atom':
        """Make a copy of the current atom."""
        atom_copy = self.clone()
        atom_copy._structure = self._structure
        atom_copy._index = self._index
        atom_copy._residue_index = self._residue_index
        return atom_copy

    def is_fatty_candidate(self) -> bool:
        """Check if this atom meets specific criteria:
        1. It is a carbon.
        2. It is connected only to other carbons and hydrogens.
        3. It is connected to 1 or 2 carbons.
        """
        # Ignore non carbon atoms
        if self.element != 'C':
            return False
        # Get bonded atom elements
        bonded_atoms_elements = [atom.element for atom in self.get_bonded_atoms()]
        # Check only carbon and hydrogen atoms to be bonded
        if any((element != 'C' and element != 'H') for element in bonded_atoms_elements):
            return False
        # Check it is connected to 1 or 2 carbons
        connected_carbons_count = bonded_atoms_elements.count('C')
        if connected_carbons_count != 1 and connected_carbons_count != 2:
            return False
        return True

    def is_carbohydrate_candidate(self) -> bool:
        """Check if this atom meets specific criteria:
        1. It is a carbon.
        2. It is connected only to other carbons, hydrogens or oxygens.
        3. It is connected to 1 or 2 carbons.
        4. It is connected to 1 oxygen.
        """
        # Ignore non carbon atoms
        if self.element != 'C':
            return False
        # Get bonded atom elements
        bonded_atoms_elements = [atom.element for atom in self.get_bonded_atoms()]
        # Check only carbon and hydrogen atoms to be bonded
        if any((element != 'C' and element != 'H' and element != 'O') for element in bonded_atoms_elements):
            return False
        # Check it is connected to 1 or 2 carbons
        connected_carbons_count = bonded_atoms_elements.count('C')
        if connected_carbons_count != 1 and connected_carbons_count != 2:
            return False
        # Check it is connected to 1 oxygen
        connected_oxygens_count = bonded_atoms_elements.count('O')
        if connected_oxygens_count != 1:
            return False
        return True

    def is_ion(self) -> bool:
        """Check if it is an ion by checking if it has no bonds with other atoms."""
        return len(self.bonds) == 0

    def guess_element(self) -> str:
        """Guess an atom element from its name and number of bonds."""
        # If the atom name is among the known dummy atoms then return a standard element for dummy atoms
        name = self.name.upper()
        for dummy_name in STANDARD_DUMMY_ATOM_NAMES:
            if re.fullmatch(dummy_name, name):
                return DUMMY_ATOM_ELEMENT
        # If the element is already the "coarse grained" flag then return this very same flag
        # WARNING: This has to be preset before guessing or the guess may fail
        if self.is_cg():
            return CG_ATOM_ELEMENT
        # Get the normalized atom name
        atom_name = self.name.upper()
        # Find a obvios element name in the atom name
        element = self.get_name_suggested_element()
        # Check if the atom is single
        # Being alone in the residue is the most clear sign
        # WARNING: However someone may have set several ions in a single residue
        # WARNING: If the atom is not alone in the residue then make sure it is connected to its partners
        is_single_atom = self.residue.atom_count == 1 or len(self.get_bonds(only_residue=True, safe=False)) == 0
        # If it is a single atom then we assume it is an ion
        if is_single_atom:
            # If the name is SOD then it is clearly sodium, not sulfur
            if atom_name == 'SOD':
                return 'Na'
            # If the name is POT then it is clearly potassium, not phosphor
            if atom_name == 'POT':
                return 'K'
        # Otherwise we asume it is a polymeric atom
        else:
            # If the name is CA/CS then it is an alpha/delta carbon/carboxile, not a calcium/cadmium/cobalt/caesium
            if element in ['Ca', 'Cd', 'Co', 'Cs']:
                return 'C'
            # If the name is NA/NI then it is an alpha nitrogen, not a sodium/nickel
            if element in ['Na', 'Ni']:
                return 'N'
            # If the name is HG then it is an gamma hydrogen, not a mercury
            if element == 'Hg':
                return 'H'
        return element

    def get_name_suggested_element(self) -> str:
        """Guess an atom element from its name only."""
        # Get the atom name and its characters length
        name = self.name
        length = len(name)
        next_character = None
        for i, character in enumerate(name):
            # Get the next character, since element may be formed by 2 letters
            if i < length - 1:
                next_character = name[i+1]
                # If next character is not a string then ignore it
                if not next_character.isalpha():
                    next_character = None
            # Try to get all possible matches between the characters and the supported atoms
            # First letter is always caps
            character = character.upper()
            # First try to match both letters together
            if next_character:
                # Start with the second letter in caps
                next_character = next_character.upper()
                both = character + next_character
                if both in SUPPORTED_ELEMENTS:
                    return both
                # Continue with the second letter in lowers
                next_character = next_character.lower()
                both = character + next_character
                if both in SUPPORTED_ELEMENTS:
                    return both
            # Finally, try with the first character alone
            if character in SUPPORTED_ELEMENTS:
                return character
        raise InputError(f"Cannot guess atom element from atom name '{name}'")

    def get_label(self) -> str:
        """Get a standard label."""
        residue_label = self.residue.label if self.residue else 'unassigned'
        return f'{residue_label}.{self.name} (index {self.index})'
    # The atom standard label (read only)
    label = property(get_label, None, None)

    def is_cg(self) -> bool:
        """Ask if the current atom is in coarse grain."""
        return self.element == CG_ATOM_ELEMENT


class Residue:
    """A residue class."""
    def __init__(self,
        name: Optional[str] = None,
        number: Optional[int] = None,
        icode: Optional[str] = None,
        ):
        self.name = name
        self.number = number
        self.icode = icode
        # Set variables to store references to other related instaces
        # These variables will be set further by the structure
        self._structure = None
        self._index = None
        self._atom_indices = []
        self._chain_index = None
        self._classification = None

    def __repr__(self):
        return f'<Residue {self.label}>'

    def __eq__(self, other):
        if type(self) != type(other):
            return False
        return (
            self._chain_index == other._chain_index and
            # self.name == other.name and
            self.number == other.number and
            self.icode == other.icode
        )

    def __hash__(self):
        # WARNING: This is susceptible to duplicated residues
        return hash((self._chain_index, self.number, self.icode))
        # WARNING: This is not susceptible to duplicated residues
        # return hash(tuple(self._atom_indices))

    def get_structure(self) -> Optional['Structure']:
        """Get the parent structure (read only).
        This value is set by the structure itself.
        """
        return self._structure
    structure: 'Structure' = property(get_structure, None, None,
                         "The parent structure (read only)")

    def get_index(self) -> Optional[int]:
        """Get the residue index according to parent structure residues (read only).
        This value is set by the structure itself.
        """
        return self._index
    def set_index(self, index):
        """Set the residue index, updating its atoms and chain."""
        # Update residue atoms
        for atom in self.atoms:
            atom._residue_index = index
        # Update residue chain (this is unefficient)
        chain_residue_index = self.chain._residue_indices.index(self._index)
        self.chain._residue_indices[chain_residue_index] = index
        # Finally update self index
        self._index = index
    index = property(get_index, set_index, None,
                     "The residue index according to parent structure residues (read only)")

    def get_atom_indices(self) -> list[int]:
        """Get the atom indices according to parent structure atoms for atoms in this residue.
        If atom indices are set then make changes in all the structure to make this change coherent.
        """
        return self._atom_indices
    def set_atom_indices(self, new_atom_indices: list[int]):
        """Set the residue atom indices, updating the atoms."""
        # If there is not strucutre yet it means the residue is beeing set before the structure
        # We just save atom indices and wait for the structure to be set
        if not self.structure:
            self._atom_indices = new_atom_indices
            return
        # Update the current atoms
        for atom in self.atoms:
            atom._residue_index = None
        # Update the new atoms
        for index in new_atom_indices:
            atom = self.structure.atoms[index]
            atom._residue_index = self.index
        # Now new indices are coherent and thus we can save them
        self._atom_indices = new_atom_indices
    atom_indices = property(get_atom_indices, set_atom_indices, None,
                            "The atom indices according to parent structure atoms for atoms in this residue")

    def get_atoms(self) -> list['Atom']:
        """Get the atoms in this residue.
        If atoms are set then make changes in all the structure to make this change coherent.
        """
        # If there is not strucutre yet it means the chain is beeing set before the structure
        # In this case it is not possible to get related atoms in the structure
        if not self.structure:
            return []
        # Get atoms in the structure according to atom indices
        atoms = self.structure.atoms
        return [atoms[atom_index] for atom_index in self.atom_indices]
    def set_atoms(self, new_atoms: list['Atom']):
        """Set the residue atoms, which must be in the structure already."""
        # Find indices for new atoms and set their indices as the new atom indices
        # Note that atoms must be set in the structure already
        new_atom_indices = []
        for new_atom in new_atoms:
            new_atom_index = new_atom.index
            if new_atom_index == None:
                raise ValueError('Atom ' + str(new_atom) + ' is not set in the structure')
            new_atom_indices.append(new_atom_index)
        self.set_atom_indices(new_atom_indices)
    atoms: list['Atom'] = property(get_atoms, set_atoms, None, "The atoms in this residue")

    def get_atom_count(self) -> int:
        """Get the number of atoms in the residue."""
        return len(self.atom_indices)
    atom_count = property(get_atom_count, None, None, "The number of atoms in the residue (read only)")

    def add_atom(self, new_atom: 'Atom'):
        """Add an atom to the residue."""
        # Remove the atom from its previous residue owner
        if new_atom.residue_index:
            new_atom.residue.remove_atom(new_atom)
        # Insert the new atom index in the list of atom indices keeping the order
        new_atom_index = new_atom.index
        sorted_atom_index = bisect(self.atom_indices, new_atom_index)
        self.atom_indices.insert(sorted_atom_index, new_atom_index)
        # Update the atom internal index
        new_atom._residue_index = self.index

    def remove_atom(self, current_atom: 'Atom'):
        """Remove an atom from the residue."""
        # Remove the current atom index from the atom indices list
        self.atom_indices.remove(current_atom.index)  # This index MUST be in the list
        # If we removed the last atom then this residue must be removed from its structure
        if len(self.atom_indices) == 0 and self.structure:
            self.structure.purge_residue(self)
        # Update the atom internal index
        current_atom._residue_index = None

    def get_chain_index(self) -> int:
        """Get the chain index of the residue according to parent structure."""
        # If chain index is set then make changes in all the structure to make this change coherent
        return self._chain_index
    def set_chain_index(self, new_chain_index: int):
        """Set the residue chain index, moving the residue to the new chain."""
        # If the new chain index is the current chain index do nothing
        # WARNING: It is important to stop this here or it could delete a chain which is not to be deleted
        if new_chain_index == self.chain_index:
            return
        # If there is not strucutre yet it means the chain is beeing set before the structure
        # We just save the chain index and wait for the structure to be set
        if not self.structure:
            self._chain_index = new_chain_index
            return
        # Relational indices are updated through a top-down hierarchy
        # Affected chains are the ones to update this residue internal chain index
        # WARNING: It is critical to find the new chain before removing/adding residues
        # WARNING: It may happend that we remove the last residue in the current chain and the current chain is purged
        # WARNING: Thus the 'new_chain_index' would be obsolete since the structure.chains list would have changed
        new_chain = self.structure.chains[new_chain_index]
        if self.chain:
            self.chain.remove_residue(self)
        new_chain.add_residue(self)
    chain_index = property(get_chain_index, set_chain_index, None,
                           "The residue chain index according to parent structure chains")

    def get_chain(self) -> Optional['Chain']:
        """Get the residue chain."""
        # If there is not strucutre yet then it means the residue is set before the structure
        # In this case it is not possible to get related chain in the structure
        if not self.structure or self.chain_index == None:
            return None
        # Get the chain in the structure according to the chain index
        return self.structure.chains[self.chain_index]
    def set_chain(self, new_chain: Union['Chain', str]):
        """Set the residue chain.

        If chain is set then make changes in all the structure to make this change coherent
        """
        # In case the chain is just a string we must find/create the corresponding chain
        if type(new_chain) == str:
            # Get the residue structure
            structure = self.structure
            if not structure:
                raise ValueError(f'Cannot find the corresponding {new_chain} chain without the structure')
            # Get the chain with this name or create it if does not exist yet
            new_chain = structure.find_or_create_chain(new_chain)
        # Find the new chain index and set it as the residue chain index
        # Note that the chain must be set in the structure already
        self.set_chain_index(new_chain.index)
    chain: 'Chain' = property(get_chain, set_chain, None, "The residue chain")

    def get_bonded_atom_indices(self) -> list[int]:
        """Get atom indices from atoms bonded to this residue."""
        # Get all bonds among residue atoms
        all_bonds = []
        for atom in self.atoms:
            all_bonds += atom.bonds
        # Remove self atom indices from the list
        external_bonds = set(all_bonds) - set(self.atom_indices)
        return list(external_bonds)

    def get_bonded_atoms(self) -> list['Atom']:
        """Get atoms bonded to this residue."""
        return [self.structure.atoms[atom_index] for atom_index in self.get_bonded_atom_indices()]

    def get_bonded_residue_indices(self) -> list[int]:
        """Get residue indices from residues bonded to this residue."""
        return list(set([atom.residue_index for atom in self.get_bonded_atoms()]))

    def get_bonded_residues(self) -> list['Residue']:
        """Get residues bonded to this residue."""
        return [self.structure.residues[residue_index] for residue_index in self.get_bonded_residue_indices()]

    def is_bonded_with_residue(self, other: 'Residue') -> bool:
        """Given another residue, check if it is bonded with this residue."""
        bonded_atom_indices = set(self.get_bonded_atom_indices())
        if next((index for index in other.atom_indices if index in bonded_atom_indices), None) != None: return True
        return False

    def is_missing_any_bonds(self) -> bool:
        """Check if any residue atom has missing bonds."""
        return any(atom.bonds == MISSING_BONDS for atom in self.atoms)

    def is_coherent(self) -> bool:
        """Make sure atoms within the residue are all bonded."""
        # If bonds are missing then just say everything is
        if self.is_missing_any_bonds():
            raise RuntimeError('Trying to check if residue with missing bonds is coherent')
        # Exclude the requested atoms from the test
        # WARNING: We cannot exclude dummy atoms here, since a dummy atom may connect groups of non-dummy atoms
        # e.g. Martini Coarse Grain POPC residues
        residue_selection = self.get_selection()
        # Make sure there is only one fragment
        # WARNING: If there is more than one fragemnt then we must rid of fragments which are all made of dummy atoms
        # These dummy atoms may be dissconnected from the residue entirely
        residue_fragments = list(self.structure.find_fragments(residue_selection, exclude_dummy_fragments=True))
        return len(residue_fragments) == 1

    def get_classification(self) -> str:
        """Get the residue biochemistry classification.

        WARNING: Note that this logic will not work in a structure without hydrogens.

        Available classifications:
        - protein
        - dna
        - rna
        - carbohydrate
        - fatty
        - steroid
        - ion
        - solvent
        - acetyl
        - amide
        - other
        """
        # Return the internal value, if any
        if self._classification:
            return self._classification
        # If this is a CG residue then we can not classify it
        if self.is_cg(): return self.get_classification_by_name()
        # If this residue is missing bonds then we can not classify it
        # Some parts of the logic like the find_rings logic rely on bonds
        if self.is_missing_any_bonds(): return self.get_classification_by_name()
        # If we dont have a value then we must classify the residue
        # -------------------------------------------------------------------------------------------------------
        # Ions are single atom residues
        if self.atom_count == 1:
            self._classification = 'ion'
            return self._classification
        # -------------------------------------------------------------------------------------------------------
        # At this point we need atoms to have elements fixed
        # WARNING: missing elements would result in silent failure to recognize some classifications
        self.structure.fix_atom_elements()
        # Solvent is water molecules
        # First rely on the residue name and a reasonable number of atoms
        # We consider 5 as the maximum number since there are TIP5P models
        if self.name in STANDARD_SOLVENT_RESIDUE_NAMES and self.atom_count <= 5:
            self._classification = 'solvent'
            return self._classification
        # It may be water with a not known name
        # Literally check if its a molecule with 3 atoms: 2 hydrogens and 1 oxygen
        # Dummy atoms are not counted, since they may be virtual sites (e.g. MW in TIP4P water named 'water')
        if self.atom_count <= 5:
            atom_elements = [atom.element for atom in self.atoms if atom.element != DUMMY_ATOM_ELEMENT]
            if len(atom_elements) == 3 and atom_elements.count('H') == 2 and atom_elements.count('O') == 1:
                self._classification = 'solvent'
                return self._classification
        # -------------------------------------------------------------------------------------------------------
        # Check if the residue is bonded or not to other residues or alone
        is_single_residue = len(self.get_bonded_residue_indices()) == 0
        # -------------------------------------------------------------------------------------------------------
        # Protein definition according to vmd:
        # a residue with atoms named C, N, CA, and O
        # In our case we accept OC1 and OC2 or OT1 and OT2 instead of O for terminal residues
        # Also in our case the residue must be bonded to other residues
        atom_names = set([atom.name for atom in self.atoms])
        if (not is_single_residue and all((name in atom_names) for name in ['C', 'N', 'CA']) and
            ('O' in atom_names or {'OC1', 'OC2'} <= atom_names or {'OT1', 'OT2'} <= atom_names or
            {'O1', 'O2'} <= atom_names)):
            self._classification = 'protein'
            return self._classification
        # -------------------------------------------------------------------------------------------------------
        # Nucleic acids definition according to vmd:
        # a residue with atoms named P, O1P, O2P and either O3’, C3’, C4’, C5’, O5’ or O3*, C3*, C4*, C5*, O5*
        # Apparently it has been fixed so now a residue does not need to be phosphorylated to be considered nucleic
        # LORE: This included the condition "all((name in atom_names) for name in ['P', 'OP1', 'OP2'])"
        # Also in our case the residue must be bonded to other residues
        if not is_single_residue and (
            (all((name in atom_names) for name in ["O3'", "C3'", "C4'", "C5'", "O5'"]) or
            all((name in atom_names) for name in ["O3*", "C3*", "C4*", "C5*", "O5*"]))):
            # At this point we know it is nucleic
            # We must tell the difference between DNA and RNA
            if "O2'" in atom_names or "O2*" in atom_names:
                self._classification = 'rna'
            else:
                self._classification = 'dna'
            return self._classification
        # -------------------------------------------------------------------------------------------------------
        # To define carbohydrates search for rings made of 1 oxygen and 'n' carbons
        # WARNING: This logic may fail for some very specific molecules such as furine
        # LIMITATION: This logic only aims for cyclical carbohydrates. The linear form of carbohydrates is not yet consider
        rings = self.find_rings(6)
        for ring in rings:
            ring_elements = [atom.element for atom in ring]
            # Check the ring has 1 oxygen
            oxygen_count = ring_elements.count('O')
            if oxygen_count != 1:
                continue
            # Check the rest are only carbon
            carbon_count = ring_elements.count('C')
            if carbon_count != len(ring) - 1:
                continue
            self._classification = 'carbohydrate'
            return self._classification
        # -------------------------------------------------------------------------------------------------------
        # To define steroids search for 3 6-carbon rings and 1 5-carbon ring (at least)
        # WARNING: According to this logic some exotical non-steroid molecules may result in false positives
        num_6_carbon_rings = 0
        num_5_carbon_rings = 0
        for ring in rings:
            ring_elements = [atom.element for atom in ring]
            if any(element != 'C' for element in ring_elements):
                continue
            ring_lenght = len(ring)
            if ring_lenght == 5:
                num_5_carbon_rings += 1
            if ring_lenght == 6:
                num_6_carbon_rings += 1
        if num_6_carbon_rings >= 3 and num_5_carbon_rings >= 1:
            self._classification = 'steroid'
            return self._classification
        # -------------------------------------------------------------------------------------------------------
        # To define fatty acids search for a series of carbon atoms connected together (3 at least)
        # These carbon atoms must be connected only to hydrogen in addition to 1-2 carbon
        # These carbons must not be bonded in a cycle so check atoms not be repeated in the series
        bonded_fatty_atoms = []

        def get_bonded_fatty_atoms_recursive(current_atom: Atom, previous_atom: Optional[Atom] = None) -> bool:
            # Iterate over the input atom bonded atoms
            for bonded_atom in current_atom.get_bonded_atoms():
                # Discard the previous atom to avoid an infinite loop
                if bonded_atom == previous_atom:
                    continue
                # If we find an atom which is already in the fatty atoms list then it means we are cycling
                if bonded_atom in bonded_fatty_atoms:
                    return False
                # If this is not a fatty atom then discard it
                if not bonded_atom.is_fatty_candidate():
                    continue
                # Add the current bonded fatty atom to the list
                bonded_fatty_atoms.append(bonded_atom)
                # Find more bonded fatty atoms and add them to list as well
                if get_bonded_fatty_atoms_recursive(current_atom=bonded_atom, previous_atom=current_atom) == False:
                    return False
            return True
        # Now check all atoms and try to set the series until we find one which works
        already_checked_atoms = []
        for atom in self.atoms:
            # If we already checked this atom trough the recursive logic then skip it
            if atom in already_checked_atoms:
                continue
            # If the atom is not a fatty candidate then skip it
            if not atom.is_fatty_candidate():
                continue
            # Now that we have found a suitable candidate atom we start the series
            bonded_fatty_atoms = [atom]
            if get_bonded_fatty_atoms_recursive(atom) and len(bonded_fatty_atoms) >= 6:
                self._classification = 'fatty'
                return self._classification
            already_checked_atoms += bonded_fatty_atoms
        # -------------------------------------------------------------------------------------------------------
        # Check if it is an acetylation capping terminal
        if self.name == 'ACE':
            self._classification = 'acetyl'
            return self._classification
        # -------------------------------------------------------------------------------------------------------
        # Check if it is an amide capping terminal
        if self.name in AMIDE_CAP_RESIDUE_NAMES:
            self._classification = 'amide'
            return self._classification
        # -------------------------------------------------------------------------------------------------------
        self._classification = 'other'
        return self._classification

    def get_classification_by_name(self) -> str:
        """Set an alternative function to "try" to classify the residues according only to its name.
        This is useful for corase grain residues whose atoms may not reflect the real atoms.
        WARNING: This logic is very limited and will return "unknown" most of the times.
        WARNING: This logic relies mostly in atom names, which may be not standard.
        Coarse grained lipids with unknown residue names are recognised by their bead names (see cg_lipids).
        """
        if self.name in PROTEIN_RESIDUE_NAME_LETTERS:
            return 'protein'
        if self.name in DNA_RESIDUE_NAME_LETTERS:
            return 'dna'
        if self.name in RNA_RESIDUE_NAME_LETTERS:
            return 'rna'
        if self.name in NUCLEIC_RESIDUE_NAME_LETTERS:
            return self.get_nucleic_classification()
        if self.name in FATTY_RESIDUE_NAMES:
            return 'fatty'
        if self.name in STEROID_RESIDUE_NAMES:
            return 'steroid'
        if self.name in STANDARD_COUNTER_ION_ATOM_NAMES or self.name in SIRAH_ION_RESIDUE_NAMES:
            return 'ion'
        if self.name in STANDARD_SOLVENT_RESIDUE_NAMES:
            return 'solvent'
        if self.is_cg():
            lipid_classification = coarse_grain_lipid_classification(tuple(atom.name for atom in self.atoms))
            if lipid_classification: return lipid_classification
        # If we do not know what it is
        return 'unknown'

    def get_nucleic_classification(self) -> str:
        """Classify a nucleic residue whose name is used for both DNA and RNA (e.g. A, C, G) by the names of the other
        residues in its chain: it is DNA or RNA if they have only DNA or only RNA names.
        Strands may be split in several chains, some of them with no DNA or RNA names (e.g. coarse grained strands
        whose chains were assigned again), so then the residue is classified by the names of the whole structure.
        It is 'nucleic' if they have both DNA and RNA names or none.
        """
        if self.chain:
            classification = get_nucleic_classification_by_names(set(residue.name for residue in self.chain.residues))
            if classification != 'nucleic': return classification
        if self.structure:
            return get_nucleic_classification_by_names(set(residue.name for residue in self.structure.residues))
        return 'nucleic'

    # The residue biochemistry classification (read only)
    classification = property(get_classification, None, None)

    def is_large_aa(self) -> bool:
        """Check if this residue is a large aminoacid."""
        # Make sure the residue name corresponds to an aminoacid
        letter = protein_residue_name_to_letter(self.name)
        if letter == 'X' or self.atom_count <= ATOMS_PER_AMINOACID_LIMIT:
            return False
        return True

    def get_selection(self) -> 'Selection':
        """Generate a selection for this residue."""
        return Selection(self.atom_indices)

    def clone(self) -> 'Residue':
        """Copy the residue name, number, icode and classification into a new residue."""
        cloned_residue = Residue(self.name, self.number, self.icode)
        # Keep the original classification, it may have been forced
        cloned_residue._classification = self._classification
        return cloned_residue

    def copy(self) -> 'Residue':
        """Make a copy of the current residue."""
        residue_copy = self.clone()
        residue_copy._structure = self._structure
        residue_copy._index = self._index
        residue_copy._atom_indices = self._atom_indices
        residue_copy._chain_index = self._chain_index
        return residue_copy

    def get_letter(self) -> str:
        """Get the residue equivalent single letter code.
        Note that this makes sense for aminoacids and nucleotides only.
        Non recognized residue names return 'X'.
        """
        return residue_name_to_letter(self.name)

    def get_formula(self) -> str:
        """Get the formula of the residue."""
        elements = [atom.element for atom in self.atoms]
        unique_elements = list(set(elements))
        formula = ''
        for unique_element in unique_elements:
            count = elements.count(unique_element)
            number = get_lower_numbers(str(count)) if count > 1 else ''
            formula += unique_element + number
        return formula

    def find_rings(self, max_ring_size: int) -> list[list[Atom]]:
        """Find rings in the residue."""
        # Create graph and add edges in one pass
        G = nx.Graph()
        G.add_edges_from(
            (atom.index, bonded_atom)
            for atom in self.atoms
            for bonded_atom in atom.bonds
        )
        # Get cycles and convert to atoms in one comprehension
        cycles = list(nx.simple_cycles(G, max_ring_size))
        # Create a mapping from structure atom indices to residue-local atom indices
        residue_atom_indices = {atom.index: i for i, atom in enumerate(self.atoms)}
        # Return the rings as lists of Atom objects
        rings = []
        has_warning = False
        for cycle in cycles:
            try:
                rings.append([self.atoms[residue_atom_indices[i]] for i in cycle])
            except KeyError:
                has_warning = True
        if has_warning:
            warn(f"Residue {self.name}.{self.index} contains cycles with atoms outside the residue")
        return rings

    def split(self,
        first_residue_atom_indices: list[int],
        second_residue_atom_indices: list[int],
        first_residue_name: Optional[str] = None,
        second_residue_name: Optional[str] = None,
        first_residue_number: Optional[int] = None,
        second_residue_number: Optional[int] = None,
        first_residue_icode: Optional[str] = None,
        second_residue_icode: Optional[str] = None,
    ) -> tuple['Residue', 'Residue']:
        """Split this residue in 2 residues and return them in a tuple.
        Keep things coherent in the structure (renumerate all residues below this one).
        Note that all residue atoms must be covered by the splits.
        """
        # This function is expected to be called in a residue with an already set structure
        if not self.structure:
            raise InputError('The split function should be called when the residue has an already defined structure')
        # Make sure all atoms in the residue are covered between both the first and the second residue
        if set(self.atom_indices) != set(first_residue_atom_indices + second_residue_atom_indices):
            print('Residue atoms: ' + ', '.join([str(v) for v in set(self.atom_indices)]))
            print('Covered atoms: ' + ', '.join([str(v) for v in set(first_residue_atom_indices + second_residue_atom_indices)]))
            raise InputError('All atom indices must be covered between both the first and the second residue')
        # Reuse this first residue instead of creating a new one
        if first_residue_name:
            self.name = first_residue_name
        if first_residue_number:
            self.number = first_residue_number
        if first_residue_icode:
            self.icode = first_residue_icode
        # Set the new second residue
        _second_residue_name = second_residue_name if second_residue_name else self.name
        _second_residue_number = second_residue_number if second_residue_number else self.number
        _second_residue_icode = second_residue_icode if second_residue_icode else get_next_letter(self.icode)
        if _second_residue_icode is None: raise RuntimeError('No more letters in the alphabet for icodes')
        second_residue = Residue(_second_residue_name, _second_residue_number, _second_residue_icode)
        second_residue._structure = self.structure
        new_residue_index = self.index + 1
        second_residue._index = new_residue_index
        # Insert the second residue in the structure residues list right after this residue
        self.structure.residues.insert(new_residue_index, second_residue)
        # Set the second residue index
        # Update the index of all residues which have been shifted after the insertion
        for residue_index in range(new_residue_index + 1, len(self.structure.residues)):
            residue = self.structure.residues[residue_index]
            residue.index = residue_index
        # Now transfer atoms from residue 1 to residue 2 as it is specified
        # Note that this will automatically update every atom
        second_residue.atom_indices = second_residue_atom_indices
        # Now add the new residue to the chain
        self.chain.add_residue(second_residue)

    def split_by_atom_names(self,
        first_residue_atom_names: list[str],
        second_residue_atom_names: list[str],
        first_residue_name: Optional[str] = None,
        second_residue_name: Optional[str] = None,
        first_residue_number: Optional[int] = None,
        second_residue_number: Optional[int] = None,
        first_residue_icode: Optional[str] = None,
        second_residue_icode: Optional[str] = None,
    ) -> tuple['Residue', 'Residue']:
        """Parse atom names to atom indices and then call the split function."""
        # Check all atom names to exist in the residue
        input_atom_names = set(first_residue_atom_names + second_residue_atom_names)
        residue_atom_names = set([atom.name for atom in self.atoms])
        if input_atom_names != residue_atom_names:
            print(self)
            print(self.atoms)
            print('Input atom names: ' + ', '.join(input_atom_names))
            print('Residue atom names: ' + ', '.join(residue_atom_names))
            raise InputError('All residue atoms must be covered between both the first and the second residue atom names')
        # Convert atom names to atom indices
        first_residue_atom_indices = [self.get_atom_by_name(name).index for name in first_residue_atom_names]
        second_residue_atom_indices = [self.get_atom_by_name(name).index for name in second_residue_atom_names]
        # Call the actual split logic
        return self.split(first_residue_atom_indices, second_residue_atom_indices, first_residue_name,
            second_residue_name, first_residue_number, second_residue_number, first_residue_icode, second_residue_icode)

    def get_atom_by_name(self, atom_name: str) -> 'Atom':
        """Get a residue atom given its name."""
        return next((atom for atom in self.atoms if atom.name == atom_name), None)

    def get_label(self) -> str:
        """Get a standard label."""
        chainname = self.chain.name.strip() if self.chain else ''
        return f'{chainname}{self.number}{self.icode}({self.name})'
    label = property(get_label, None, None,
                     "The residue standard label (read only)")

    def is_cg(self) -> bool:
        """Ask if the current residue is in coarse grain.
        Note that we assume there may be not hybrid aa/cg residues.
        """
        return any(atom.element == CG_ATOM_ELEMENT for atom in self.atoms)


class Chain:
    """A chain of residues."""
    def __init__(self,
        name: Optional[str] = None,
        classification: Optional[str] = None,
        ):
        self.name = name
        self._classification = classification
        # Set variables to store references to other related instaces
        # These variables will be set further by the structure
        self._structure = None
        self._index = None
        self._residue_indices = []

    def __repr__(self):
        return f'<Chain {self.name}>'

    def __eq__(self, other):
        return self.name == other.name

    def __hash__(self):
        return hash(self.name)

    def get_structure(self) -> Optional['Structure']:
        """Get the parent structure (read only)."""
        # This value is set by the structure itself
        return self._structure
    structure: 'Structure' = property(get_structure, None, None, "The parent structure (read only)")

    def get_index(self) -> Optional[int]:
        """Get the residue index according to parent structure residues (read only)."""
        # This value is set by the structure itself
        return self._index
    def set_index(self, index: int):
        """Set the residue index according to parent structure residues."""
        # When the index is set all residues are updated with the next chain index
        for residue in self.residues:
            residue._chain_index = index
        self._index = index
    index = property(get_index, set_index, None, "The residue index according to parent structure residues (read only)")

    def get_residue_indices(self) -> list[int]:
        """Get the residue indices according to parent structure residues for residues in this chain."""
        return self._residue_indices
    def set_residue_indices(self, new_residue_indices: list[int]):
        """Set the residue indices.

        If residue indices are set then make changes in all the structure to make this change coherent
        """
        # If there is not strucutre yet it means the chain is beeing set before the structure
        # We just save residue indices and wait for the structure to be set
        if not self.structure:
            self._residue_indices = new_residue_indices
            return
        # Update the current residues
        for residue in self.residues:
            residue._chain_index = None
        # Update the new residues
        for index in new_residue_indices:
            residue = self.structure.residues[index]
            residue._chain_index = self.index
        # In case the new residue indices list is empty this chain must be removed from its structure
        if len(new_residue_indices) == 0:
            self.structure.purge_chain(self)
        # Now new indices are coherent and thus we can save them
        self._residue_indices = new_residue_indices
    residue_indices = property(get_residue_indices, set_residue_indices, None, "The residue indices according to parent structure residues for residues in this residue")

    def get_residues(self) -> list['Residue']:
        """Get the residues in this chain.
        If residues are set then make changes in all the structure to make this change coherent.
        """
        # If there is not strucutre yet it means the chain is beeing set before the structure
        # In this case it is not possible to get related residues in the structure
        if not self.structure:
            return []
        # Get residues in the structure according to residue indices
        residues = self.structure.residues
        return [residues[residue_index] for residue_index in self.residue_indices]

    def set_residues(self, new_residues: list['Residue']):
        """Find indices for new residues and set their indices as the new residue indices.
        Note that residues must be set in the structure already.
        """
        new_residue_indices = []
        for new_residue in new_residues:
            new_residue_index = new_residue.index
            if new_residue_index == None:
                raise ValueError(f'Residue {new_residue} is not set in the structure')
            new_residue_indices.append(new_residue_index)
        self.set_residue_indices(new_residue_indices)
        # Set the new residues chain index to this chain index
        for residue in new_residues:
            residue.chain_index = self.index
    residues: list['Residue'] = property(get_residues, set_residues, None, "The residues in this chain")

    def add_residue(self, residue: 'Residue'):
        """Add a residue to the chain."""
        # Insert the new residue index in the list of residue indices keeping the order
        sorted_residue_index = bisect(self.residue_indices, residue.index)
        self.residue_indices.insert(sorted_residue_index, residue.index)
        # Update the residue internal chain index
        residue._chain_index = self.index

    def remove_residue(self, residue: 'Residue'):
        """Remove a residue from the chain.
        WARNING: Note that this function does not trigger the set_residue_indices.
        """
        self.residue_indices.remove(residue.index)  # This index MUST be in the list
        # If we removed the last residue then this chain must be removed from its structure
        if len(self.residue_indices) == 0 and self.structure:
            self.structure.purge_chain(self)
        # Update the residue internal chain index
        residue._chain_index = None

    def get_atom_indices(self) -> list[int]:
        """Get atom indices for all atoms in the chain (read only).
        In order to change atom indices they must be changed in their corresponding residues.
        """
        return [index for residue in self.residues for index in residue.atom_indices]
    atom_indices = property(get_atom_indices, None, None, "Atom indices for all atoms in the chain (read only)")

    def get_atoms(self) -> list[int]:
        """Get the atoms in the chain (read only).
        In order to change atoms they must be changed in their corresponding residues.
        """
        return [atom for residue in self.residues for atom in residue.atoms]
    atoms: list['Atom'] = property(get_atoms, None, None, "Atoms in the chain (read only)")

    def add_atom(self, new_atom: 'Atom'):
        """Add an atom to the chain."""
        # We do not handle the atom from the chain itself, but this is the job of the resiude
        # If the atom has not residue we can do nothing, since it is the residue who must handle this
        if new_atom.residue_index is None:
            raise RuntimeError('Trying to assign an atom with no residue to a chain')
        # If the residue already belong to this chain then the atom as well
        residue = new_atom.residue
        if residue in self.residues: return
        # Otherwise we find or create a brand new residue identical to the atom resiude
        # The residue must match not only in number and insertion code, but also in name
        new_residue = self.find_or_create_residue(residue.name, residue.number, residue.icode)
        # Finally we add the atom to this residue and let it handle the rest
        new_residue.add_atom(new_atom)

    # DANI: Not tested
    def remove_atom(self, current_atom: 'Atom'):
        """Remove an atom from the chain."""
        # We do not handle the atom from the chain itself, but this is the job of the resiude
        # If the atom has not residue we can do nothing, since it is the residue who must handle this
        # However this atom is not in the chain by definition
        if current_atom.residue_index is None:
            raise RuntimeError('Trying to remove an atom with no residue from a chain.\n'
                'Note that an atom with no residue is not in any chain.')
        # If the residue already does not belong to this chain then the atom as well
        current_resiude = current_atom.residue
        if current_resiude not in self.residues: return
        # Let the residue handle the rest
        current_resiude.remove_atom(current_atom)

    def get_atom_count(self) -> int:
        """Get the number of atoms in the chain (read only)."""
        return len(self.atom_indices)
    atom_count = property(get_atom_count, None, None, "Number of atoms in the chain (read only)")

    def get_residue_count(self) -> int:
        """Get the number of residues in the chain (read only)."""
        return len(self._residue_indices)
    residue_count = property(get_residue_count, None, None, "Number of residues in the chain (read only)")

    def get_classification(self) -> str:
        """Get the chain classification."""
        if self._classification:
            return self._classification
        self._classification = self.structure.get_selection_classification(self.get_selection())
        return self._classification

    def set_classification(self, classification: str):
        """Force the chain classification."""
        self._classification = classification

    classification = property(get_classification, set_classification, None,
                              "Classification of the chain (manual or automatic)")

    def get_sequence(self) -> str:
        """Get the residues sequence in one-letter code."""
        return ''.join([residue_name_to_letter(residue.name) for residue in self.residues])

    def get_selection(self) -> 'Selection':
        """Generate a selection for this chain."""
        return Selection(self.atom_indices)

    def clone(self) -> 'Chain':
        """Copy the chain name into a new chain."""
        return Chain(self.name)

    def copy(self) -> 'Chain':
        """Make a copy of the current chain."""
        chain_copy = self.clone()
        chain_copy._structure = self._structure
        chain_copy._index = self._index
        chain_copy.residue_indices = self.residue_indices
        return chain_copy

    def has_cg(self) -> bool:
        """Ask if the current chain has at least one coarse grain atom/residue."""
        return any(atom.element == CG_ATOM_ELEMENT for atom in self.atoms)

    def is_missing_any_bonds(self) -> bool:
        """Check if any chain atom has missing bonds."""
        return any(atom.bonds == MISSING_BONDS for atom in self.atoms)

    def find_residue(self, number: int, icode: str = '', name: Optional[str] = None) -> Optional['Residue']:
        """Find a residue by its number and insertion code. Name is optional."""
        # Iterate chain residues
        for residue in self.residues:
            if residue.number == number and residue.icode == icode and (name is None or residue.name == name):
                return residue
        return None

    def find_or_create_residue(self, name: str, number: int, icode: str = '') -> 'Residue':
        """Find a residue by its number and insertion code or create it if does not exist."""
        # Find if the number and icode belong to an already existing residue
        residue = self.find_residue(number, icode, name)
        if residue is not None: return residue
        # If the chain does not exist yet then create it
        new_residue = Residue(name, number, icode)
        self.structure.set_new_residue(new_residue)
        # Also add it to the chain
        self.add_residue(new_residue)
        return new_residue


class Structure:
    """A structure is a group of atoms organized in chains and residues."""
    def __init__(self,
        atoms: list['Atom'] = [],
        residues: list['Residue'] = [],
        chains: list['Chain'] = [],
        residue_numeration_base: int = 10,
        ):
        self.atoms: list['Atom'] = []
        self.residues: list['Residue'] = []
        self.chains: list['Chain'] = []
        # Set references between instances
        for atom in atoms:
            self.set_new_atom(atom)
        for residue in residues:
            self.set_new_residue(residue)
        for chain in chains:
            self.set_new_chain(chain)
        # --- Set other internal variables ---
        # Set bonds between atoms
        self._unsafe_bonds = None
        self._bonds = None
        # Set fragments of bonded atoms
        self._fragments = None
        # --- Set other auxiliar variables ---
        # Trajectory atom sorter is a function used to sort coordinates in a trajectory file
        # This function is generated when sorting indices in the structure
        # Also the new atom order is saved
        self.trajectory_atom_sorter = None
        self.new_atom_order = None
        # Track when atom elements have been fixed
        self._fixed_atom_elements = False
        # Save indices of supported ion atoms
        self._ion_atom_indices = None
        self._dummy_atom_indices = None
        # Set the scale of the residue numbers
        # It may be decimal (10), hexadecimal(16) or alphanumeric(36)
        # Decimal numbers which switch to hexadecimal from 10000 on (as VMD writes them) are read as such,
        # and then the base is 16 (see parse_hybrid_residue_numbers)
        # Other hybrid scales (e.g. hybrid-36: 1-9999 decimal and base 36 further) are not explicitly supported
        # The scale is only informative: generate_pdb always writes numbers in decimal up to 9999 and in hexadecimal further
        # The default values is used only when the structure is not read from a PDB
        self.residue_numeration_base = residue_numeration_base

    def __repr__(self):
        return f'<Structure ({self.atom_count} atoms)>'

    def get_bonds(self, safe: bool = True) -> list[list[int]]:
        """Get the bonds between atoms.
        The safe argument makes sure elemnts are corrected before the calculation.
        Note that elements are important since atom radii are taken in count to calculate bonds.
        """
        # Return the stored value, if exists
        # If we already have safe bonds then it makes no sense to use unsafe bonds
        if self._bonds:
            return self._bonds
        # If bonds are not to be safe
        if not safe:
            # Return the stored value, if exists
            if self._unsafe_bonds:
                return self._unsafe_bonds
            # If not, we must calculate the bonds using vmd
            self._unsafe_bonds = self.find_covalent_bonds(safe_elements=False)
            return self._unsafe_bonds
        # If not, we must calculate the bonds using vmd
        bonds = self.find_covalent_bonds()
        self.set_bonds(bonds)
        # Since we already have safe bonds we get rid of unsafe bonds, in case they exist
        self._unsafe_bonds = None
        return bonds
    def set_bonds(self, bonds: list[list[int]]):
        """Set structure bonds."""
        self._bonds = bonds
        # Reset fragments
        self._fragments = None
    def del_bonds(self):
        """Delete structure bonds."""
        self.set_bonds(None)
    bonds = property(get_bonds, set_bonds, del_bonds, "The structure bonds")

    def get_fragments(self) -> list['Selection']:
        """Get the groups of atoms which are covalently bonded."""
        # Return the stored value, if exists
        if self._fragments != None:
            return self._fragments
        # Otherwise, find fragments in all structure atoms
        self._fragments = list(self.find_fragments())
        return self._fragments
    # Fragments of covalently bonded atoms (read only)
    fragments: list['Selection'] = property(get_fragments, None, None, "The structure fragments (read only)")

    def find_fragments(self,
        selection: Optional['Selection'] = None,
        coherent: bool = True,
        exclude_dummy_fragments: bool = False,
        atom_bonds: Optional[list[list[int]]] = None,
    ) -> Generator['Selection', None, None]:
        """Find fragments in a selection of atoms. A fragment is a selection of
        covalently bonded atoms. All atoms are searched if no selection is provided.

        WARNING: Note that fragments generated from a specific selection may not
        match the structure fragments. A selection including 2 separated regions of a
        structure fragment will yield 2 fragments.

        For convenience, bonds between non-consecutive residues are excluded from this logic.
        This is useful to ignore disulfide bonds.
        May also help to properly find chains in CG simulations where chains may be bonded.

        There is also a flag to exclude fragments which are made of dummy atoms only
        """
        # If there is no selection we consider all atoms
        if not selection: selection = self.select_all()
        # Get/Find covalent bonds between atoms in a new object avoid further corruption (deletion) of the original list
        safe_bonds = atom_bonds if atom_bonds else self.bonds
        atom_indexed_covalent_bonds = {atom_index: [*safe_bonds[atom_index]] for atom_index in selection.atom_indices}
        # Ignore bonds from non-consecutive residues
        if coherent:
            for atom_index, bonded_atom_indices in atom_indexed_covalent_bonds.items():
                atom = self.atoms[atom_index]
                residue_index = atom.residue_index
                consecutive_residue_index = residue_index + 1
                self_bonded_atoms = []
                consecutive_bonded_atoms = []
                for bonded_atom_index in bonded_atom_indices:
                    bonded_atom = self.atoms[bonded_atom_index]
                    bonded_residue_index = bonded_atom.residue_index
                    if bonded_residue_index == residue_index:
                        self_bonded_atoms.append(bonded_atom_index)
                        continue
                    if bonded_residue_index == consecutive_residue_index:
                        consecutive_bonded_atoms.append(bonded_atom_index)
                        continue
                new_bonded_atoms = self_bonded_atoms + consecutive_bonded_atoms
                atom_indexed_covalent_bonds[atom_index] = new_bonded_atoms
        # Group the connected atoms in "fragments"
        while len(atom_indexed_covalent_bonds) > 0:
            start_atom_index, bonds = next(iter(atom_indexed_covalent_bonds.items()))
            del atom_indexed_covalent_bonds[start_atom_index]
            fragment_atom_indices = [start_atom_index]
            while len(bonds) > 0:
                # Get the next bond atom and remove it from the bonds list
                next_atom_index = bonds[0]
                bonds.remove(next_atom_index)
                next_bonds = atom_indexed_covalent_bonds.get(next_atom_index, None)
                # If this atom is out of the selection then skip it
                if next_bonds == None: continue
                next_new_bonds = [bond for bond in next_bonds if bond not in fragment_atom_indices + bonds]
                bonds += next_new_bonds
                fragment_atom_indices.append(next_atom_index)
                del atom_indexed_covalent_bonds[next_atom_index]
            # If dummy fragments are to be excluded then we must check if the whole fragment is made entirely of dummy atoms
            if exclude_dummy_fragments is True:
                if all(atom_index in self.dummy_atom_indices for atom_index in fragment_atom_indices): continue
            yield Selection(fragment_atom_indices)

    def find_whole_fragments(self, selection: 'Selection') -> Generator['Selection', None, None]:
        """Given a selection of atoms, find all whole structure fragments on them."""
        for fragment in self.fragments:
            if selection & fragment:
                yield fragment

    def name_selection(self, selection: 'Selection') -> str:
        """Name an atom selection depending on the chains it contains. This is used for debug purpouses."""
        if not selection: return 'empty selection'
        atoms = [self.atoms[index] for index in selection.atom_indices]
        if len(atoms) == 1: return atoms[0].label
        # Count atoms per chain
        atom_count_per_chain = {chain: 0 for chain in self.chains}
        for atom in atoms:
            atom_count_per_chain[atom.chain] += 1
        # Set labels accoridng to the coverage of every chain
        chain_labels = []
        for chain, atom_count in atom_count_per_chain.items():
            if atom_count == 0: continue
            coverage = atom_count / chain.atom_count
            label = f'chain {chain.name}'
            if coverage < 1:
                percent = round(coverage * 1000) / 10
                label += f' ({percent}%)'
            chain_labels.append(label)
        return ', '.join(chain_labels)

    def set_new_atom(self, atom: 'Atom'):
        """Set a new atom in the structure."""
        atom._structure = self
        new_atom_index = self.atom_count
        self.atoms.append(atom)
        atom._index = new_atom_index

    def set_new_residue(self, residue: 'Residue'):
        """Set a new residue in the structure.
        WARNING: Atoms must be set already before setting residues.
        """
        residue._structure = self
        new_residue_index = len(self.residues)
        self.residues.append(residue)
        residue._index = new_residue_index
        # In case the residue has atom indices, set relational indices on each atom
        for atom_index in residue.atom_indices:
            atom = self.atoms[atom_index]
            atom._residue_index = new_residue_index

    def purge_residue(self, residue: 'Residue'):
        """Purge residue from the structure and its chain.
        This can be done only when the residue has no atoms left in the structure.
        Renumerate all residue indices which have been offsetted as a result of the purge.
        """
        # Check the residue can be purged
        if residue not in self.residues:
            raise ValueError(f'{residue} is not in the structure already')
        if len(residue.atom_indices) > 0:
            raise ValueError(f'{residue} is still having atoms and thus it cannot be purged')
        # Remove the purged residue from its chain
        if residue.chain: residue.chain.remove_residue(residue)
        # Get the current index of the residue to be purged
        purged_index = residue.index
        # Removing the residue from the list implies having to resort some residues
        # Residues and their atoms below this index are not to be modified
        # Residues and their atoms over this index must be renumerated
        # DANI: This last step may be very unefficient for large structures
        # DANI: If you have to purge a few residues this is probably fine
        # DANI: However if you have to purge many residues you should think of a different approach
        # DANI: Probably it is better to instantiate a brand new structure with the correct residues
        for affected_residue in self.residues[purged_index+1:]:
            # Chaging the index automatically changes all residues atoms '_residue_index' values
            # Chaging the index automatically changes its corresponding index in residue chain '_residue_indices'
            affected_residue.index -= 1
        # Finally, remove the current residue from the list of residues in the structure
        del self.residues[purged_index]

    def set_new_chain(self, chain: 'Chain'):
        """Set a new chain in the structure.
        WARNING: Residues and atoms must be set already before setting chains.
        """
        chain._structure = self
        new_chain_index = len(self.chains)
        self.chains.append(chain)
        chain._index = new_chain_index
        # In case the chain has residue indices, set relational indices on each residue
        for residue_index in chain.residue_indices:
            residue = self.residues[residue_index]
            residue._chain_index = new_chain_index

    def purge_chain(self, chain: 'Chain'):
        """Purge chain from the structure.
        This can be done only when the chain has no residues left in the structure.
        Renumerate all chain indices which have been offsetted as a result of the purge.
        """
        # Check the chain can be purged
        if chain not in self.chains:
            raise ValueError(f'Chain {chain.name} is not in the structure already')
        if len(chain.residue_indices) > 0:
            raise ValueError(f'Chain {chain.name} is still having residues and thus it cannot be purged')
        # Get the current index of the chain to be purged
        purged_index = chain.index
        # Chains and their residues below this index are not to be modified
        # Chains and their residues over this index must be renumerated
        for affected_chain in self.chains[purged_index+1:]:
            # Chaging the index automatically changes all chain residues '_chain_index' values
            affected_chain.index -= 1
        # Finally, remove the current chain from the list of chains in the structure
        del self.chains[purged_index]

    @classmethod
    def from_pdb(cls, pdb_content: str, model: int = -1, flexible_numeration: bool = True):
        """Set the structure from a pdb file.
        You may filter the PDB content for a specific model.
        Some weird numeration systems are not supported and, when encountered, they are ignored.
        In these cases we set our own numeration system.
        Set the flexible numeration argument as false to avoid this behaviour, thus crashing instead.
        """
        # Filter the PDB content in case a model was passed
        filtered_pdb_content = filter_pdb_model(pdb_content, model) if model else pdb_content
        # Split the PDB content in lines and parse atoms only
        atom_lines = [line for line in filtered_pdb_content.split('\n') if line[0:6] in ('ATOM  ', 'HETATM')]
        # Before we start, we must guess the numeration system
        # To do so mine all residue numbers
        all_residue_numbers = {line[22:26].strip() for line in atom_lines}
        all_residue_number_characters = set(''.join(all_residue_numbers))
        # If we find a non-numerical and non-alphabetical character then we assume it has a weird numeration system
        # Since we can not support every scenario, in this cases we set the numeration totally ignoring the one in the PDB
        weird_character = next((character for character in all_residue_number_characters if not (character.isalnum() or character == '-')), None)
        if weird_character:
            if flexible_numeration == False: raise InputError(f'Not supported numeration system including "{weird_character}" characters')
            warn(f'Weird residue numeration including "{weird_character}" characters found in the PDB file. Ignoring it.')
            residue_numeration_base = None
        # Search among all resiude numbers any letters (non-numerical characters)
        elif all_residue_number_characters & alphanumerical_letters:
            residue_numeration_base = 36
        # Otherwise numbers are hexadecimal, or decimal which may switch to hexadecimal from 10000 on (as VMD writes them)
        # Read them in hexadecimal by now and tell which ones are decimal once all residues are read
        # Residues are compared by number while reading, and both bases tell the same numbers apart
        else:
            residue_numeration_base = 16
        # Read the pdb content line by line and set the parsed atoms, residues and chains
        parsed_atoms = []
        parsed_residues = []
        parsed_chains = []
        # Keep the residue numbers as they are written in the PDB, for every parsed residue
        parsed_residue_number_texts = []
        # Save residues also in a dictionary only to find them faster
        label_residues = {}
        # Keep track of the last issued atom and residue indices
        atom_index = -1
        residue_index = -1
        # Keep track of the atom names in the last issued residue
        current_residue_atom_names = set()
        for line in atom_lines:
            # Mine all atom data
            atom_name = line[11:16].strip()
            residue_name = line[17:21].strip()
            chain_name = line[21:22]
            residue_number = line[22:26]
            icode = line[26:27]
            if icode == ' ':
                icode = ''
            x_coord = float(line[30:38])
            y_coord = float(line[38:46])
            z_coord = float(line[46:54])
            element = line[76:78].strip()
            # Set the parsed atom
            parsed_atom = Atom(name=atom_name, element=element, coords=(x_coord, y_coord, z_coord))
            # Add the parsed atom to the list and update the current atom index
            parsed_atoms.append(parsed_atom)
            # Get the parsed chain
            # DANI: If we always check for an already existing chain there will never be repeated chains
            # DANI: However we may create chains with unconnected atoms silently (they were separated in the PDB)
            # DANI: For this reason we must only consider the last processed chain
            if parsed_chains and parsed_chains[-1].name == chain_name:
                parsed_chain = parsed_chains[-1]
            # If the parsed chain was not yet instantiated then do it now
            else:
                parsed_chain = Chain(name=chain_name)
                parsed_chains.append(parsed_chain)
            # Get the parsed residue
            residue_label = (chain_name, residue_number, icode)
            # DANI: If we always check for an already existing residue there will never be repeated residues
            # DANI: However we may create residues with unconnected atoms silently (they were separated in the PDB)
            # DANI: For this reason we must only consider the last processed residue
            # Compare by identity, since residue equality only compares numbers while parsing (chains are not set yet)
            parsed_residue = label_residues.get(residue_label, None)
            if parsed_residue and parsed_residue is not parsed_residues[-1]:
                parsed_residue = None
            # Some writers (e.g. VMD) write a placeholder such as '****' for every residue number which overflows
            # In this case consecutive residues share the same label, so we can not rely on it to split them
            # Start a new residue whenever the residue name changes or an atom name is repeated
            is_placeholder_number = is_residue_number_placeholder(residue_number)
            if parsed_residue and is_placeholder_number and (
                residue_name != parsed_residue.name or atom_name in current_residue_atom_names):
                parsed_residue = None
            # If the parsed residue was not yet instantiated then do it now
            if not parsed_residue:
                # Parse the residue number if it is to be parsed
                if residue_numeration_base and not is_placeholder_number:
                    parsed_residue_number = int(residue_number, residue_numeration_base)
                # If we decided to ignore the numeration system then we just issue a new residue number
                # Follow the last residue of the current chain, which is the last parsed residue if the chain has any
                else:
                    parsed_residue_number = parsed_residues[-1].number + 1 if parsed_chain.residue_indices else 1
                # Instantiate the new parsed residue
                parsed_residue = Residue(name=residue_name, number=parsed_residue_number, icode=icode)
                parsed_residues.append(parsed_residue)
                parsed_residue_number_texts.append(residue_number)
                label_residues[residue_label] = parsed_residue
                # Add current residue to the parsed chain
                residue_index += 1
                parsed_chain.residue_indices.append(residue_index)
                current_residue_atom_names = set()
            # Add current atom to the parsed residue
            atom_index += 1
            parsed_residue.atom_indices.append(atom_index)
            current_residue_atom_names.add(atom_name)
        # A number with hexadecimal letters below 10000 (e.g. 'a' or '270f') can only be from a fully hexadecimal numeration
        # Otherwise numbers are decimal, but they may switch to hexadecimal from 10000 on: set them chain by chain
        if residue_numeration_base == 16 and not any(has_hexadecimal_letters(number)
                and int(number, 16) < FIRST_HEXADECIMAL_RESIDUE_NUMBER for number in all_residue_numbers):
            residue_numeration_base = 10
            for parsed_chain in parsed_chains:
                residue_indices = parsed_chain.residue_indices
                numbers, chain_has_hexadecimal = parse_hybrid_residue_numbers(
                    [parsed_residue_number_texts[index] for index in residue_indices])
                for index, number in zip(residue_indices, numbers):
                    parsed_residues[index].number = number
                # If some numbers are hexadecimal then the numeration is not purely decimal
                if chain_has_hexadecimal: residue_numeration_base = 16
        return cls(atoms=parsed_atoms, residues=parsed_residues, chains=parsed_chains, residue_numeration_base=residue_numeration_base)

    @classmethod
    def from_pdb_file(cls, pdb_filepath: str, model: int = -1, flexible_numeration: bool = True):
        """Set the structure from a pdb file.
        You may filter the input PDB file for a specific model.
        Some weird numeration systems are not supported and, when encountered, they are ignored.
        In these cases we set our own numeration system.
        Set the flexible numeration argument as false to avoid this behaviour, thus crashing instead.
        """
        pdb_file = File(pdb_filepath)
        if not pdb_file.exists:
            raise InputError(f'File "{pdb_filepath}" not found')
        if not pdb_file.format == 'pdb':
            raise InputError(f'"{pdb_filepath}" is not a path for a pdb file')
        # Read the pdb file
        pdb_content = None
        with open(pdb_filepath, 'r') as file:
            pdb_content = file.read()
        return cls.from_pdb(pdb_content, model, flexible_numeration)

    # https://biopandas.github.io/biopandas/tutorials/Working_with_mmCIF_Structures_in_DataFrames/
    @classmethod
    def from_mmcif(cls, mmcif_content: str, model: int = -1, author_notation: bool = True):
        """Set the structure from mmcif.
        You may filter the content for a specific model. If the target model is -1 then the first model will be used.
        By default the author notation is used, which is the one used in the PDB format.
        Otherwise the standarized (label) notation is used.
        This may have an effect in atom names, residue names, residue numbers and chain names.
        Read the mmcif content line by line and set the parsed atoms, residues and chains.
        """
        # Find the position of every atom field in the atom lines
        field_indices = get_mmcif_atom_field_indices(mmcif_content)

        def get_field_index(label_field: str, author_field: str) -> int:
            """Get the index of the field to be read, which depends on the notation.

            If an author field is missing then the label field is used
            """
            if author_notation and author_field in field_indices: return field_indices[author_field]
            return field_indices[label_field]
        element_index = field_indices['type_symbol']
        atom_name_index = get_field_index('label_atom_id', 'auth_atom_id')
        residue_name_index = get_field_index('label_comp_id', 'auth_comp_id')
        residue_number_index = get_field_index('label_seq_id', 'auth_seq_id')
        chain_name_index = get_field_index('label_asym_id', 'auth_asym_id')
        icode_index = field_indices.get('pdbx_PDB_ins_code', None)
        x_index = field_indices['Cartn_x']
        y_index = field_indices['Cartn_y']
        z_index = field_indices['Cartn_z']
        # Filter the content of the desired model
        mmcif_filtered_content = filter_mmcif_model(mmcif_content, model, field_indices)
        # Store the parsed atoms, residue and chains to ensamble the final structure
        parsed_atoms = []
        parsed_residues = []
        parsed_chains = []
        # Save chains and residues also in dictionaries only to find them faster
        name_chains = {}
        label_residues = {}
        # Keep track of the last issued atom and residue indices
        atom_index = -1
        residue_index = -1
        # Iterate the content line by line
        lines = mmcif_filtered_content.split('\n')
        # Iterate content lines and mine atom data
        for line in lines:
            # Values are separated by spaces
            values = line.split()
            # Mine atom data
            # Missing elements are left empty so they are guessed later
            element = values[element_index]
            if element == MMCIF_MISSING_VALUE: element = ''
            atom_name = values[atom_name_index].replace('"', '')
            residue_name = values[residue_name_index]
            chain_name = values[chain_name_index]
            # In the label notation, the residue number is '.' for residues which are not in a polymer
            residue_number_string = values[residue_number_index]
            if residue_number_string == MMCIF_MISSING_VALUE:
                raise RuntimeError('Missing residue numeration in mmCIF file.')
            residue_number = 1 if residue_number_string == MMCIF_INAPPLICABLE_VALUE else int(residue_number_string)
            icode = '' if icode_index is None or values[icode_index] == MMCIF_MISSING_VALUE else values[icode_index]
            x_coord = float(values[x_index])
            y_coord = float(values[y_index])
            z_coord = float(values[z_index])
            # Blank chains are written as inapplicable values
            if chain_name == MMCIF_INAPPLICABLE_VALUE: chain_name = ' '
            # Set the parsed atom
            parsed_atom = Atom(name=atom_name, element=element, coords=(x_coord, y_coord, z_coord))
            # Add the parsed atom to the list and update the current atom index
            parsed_atoms.append(parsed_atom)
            # Get the parsed chain
            parsed_chain = name_chains.get(chain_name, None)
            # If the parsed chain was not yet instantiated then do it now
            if not parsed_chain:
                parsed_chain = Chain(name=chain_name)
                parsed_chains.append(parsed_chain)
                name_chains[chain_name] = parsed_chain
            # Get the parsed residue
            residue_label = (chain_name, residue_number, icode)
            # Only consider the last processed residue, since residue labels may be repeated in the same chain
            # e.g. coarse grained systems where every molecule block starts the numeration again
            parsed_residue = label_residues.get(residue_label, None)
            if parsed_residue and parsed_residue is not parsed_residues[-1]:
                parsed_residue = None
            # If the parsed residue was not yet instantiated then do it now
            if not parsed_residue:
                # Instantiate the new parsed residue
                parsed_residue = Residue(name=residue_name, number=residue_number, icode=icode)
                parsed_residues.append(parsed_residue)
                label_residues[residue_label] = parsed_residue
                # Add current residue to the parsed chain
                residue_index += 1
                parsed_chain.residue_indices.append(residue_index)
            # Add current atom to the parsed residue
            atom_index += 1
            parsed_residue.atom_indices.append(atom_index)
        # Make sure at least one atom was parsed
        if len(parsed_atoms) == 0:
            raise ValueError(f'No atoms were parsed with model {model} from mmCIF content.')
        return cls(atoms=parsed_atoms, residues=parsed_residues, chains=parsed_chains)

    @classmethod
    def from_mmcif_file(cls, mmcif_filepath: str, model: int = -1, author_notation: bool = True):
        """Set the structure from a mmcif file."""
        mmcif_file = File(mmcif_filepath)
        if not mmcif_file.exists:
            raise InputError(f'mmCIF file "{mmcif_filepath}" not found')
        if not mmcif_file.format == 'cif':
            raise InputError(f'"{mmcif_filepath}" is not a path for a mmcif file')
        # Read the mmcif file
        mmcif_content = None
        with open(mmcif_filepath, 'r') as file:
            mmcif_content = file.read()
        return cls.from_mmcif(mmcif_content, model, author_notation)

    @classmethod
    def from_pdb_id(cls, pdb_id: str, model: int = -1, author_notation: bool = True):
        """Download and parse the structure from a PDB entry."""
        # Download the structure
        # Download the mmcif instead of the PDB to avoid having problems
        # Some PDB entries may be not available in PDB format anymore
        auxiliar_mmcif_filepath = get_auxiliar_filepath(f'.{pdb_id}.cif')
        download_mmcif(pdb_id, auxiliar_mmcif_filepath)
        # Parse the mmCIF file
        structure = cls.from_mmcif_file(auxiliar_mmcif_filepath, model=model, author_notation=author_notation)
        # Cleanup the auxiliar file
        os.remove(auxiliar_mmcif_filepath)
        # Return the structure instance
        return structure

    @classmethod
    def from_mdanalysis(cls, mdanalysis_universe):
        """Set the structure from an MD analysis object."""
        # Set the final list of atoms to be included in the structure
        parsed_atoms = []
        parsed_residues = []
        parsed_chains = []
        # Setup atoms
        for atom in mdanalysis_universe.atoms:
            name = atom.name
            # WARNING: MDAnalysis cannot handle reading an element of an atom with no element
            element = atom.element if hasattr(atom, 'element') else '?'
            # coords = atom.position # DANI: Esto da error si no hay coordenadas
            parsed_atom = Atom(name=name, element=element)
            parsed_atoms.append(parsed_atom)
        # Setup residues
        for residue in mdanalysis_universe.residues:
            name = residue.resname
            number = residue.resnum
            icode = residue.icode if hasattr(residue, 'icode') else None  # DANI: No se ha provado
            parsed_residue = Residue(name=name, number=number, icode=icode)
            atom_indices = [atom.index for atom in residue.atoms]
            parsed_residue.atom_indices = atom_indices
            parsed_residues.append(parsed_residue)
        # Setup chains
        for segment in mdanalysis_universe.segments:
            name = segment.segid
            parsed_chain = Chain(name=name)
            residue_indices = [residue.resindex for residue in segment.residues]
            parsed_chain.residue_indices = residue_indices
            parsed_chains.append(parsed_chain)
        # Setup the structure
        structure = cls(atoms=parsed_atoms, residues=parsed_residues, chains=parsed_chains)
        # Add bonds which are also available in a topology
        atom_count = len(mdanalysis_universe.atoms)
        atom_bonds = [[] for i in range(atom_count)]
        for bond in mdanalysis_universe.bonds:
            a, b = bond.indices
            # Make sure atom indices are regular integers so they are JSON serializables
            atom_bonds[a].append(int(b))
            atom_bonds[b].append(int(a))
        structure.bonds = atom_bonds
        # DANI: Las cargas mejor que no estén en la estructura, sino que se obtengan del workflow
        # structure.charges = list(mdanalysis_universe._topology.charges.values)
        return structure

    @classmethod
    def from_prmtop_file(cls, prmtop_filepath: str):
        """Set the structure from a prmtop file."""
        # Make sure the input file exists and has the right format
        prmtop_file = File(prmtop_filepath)
        if not prmtop_file.exists:
            raise InputError(f'File "{prmtop_filepath}" not found')
        if not prmtop_file.format == 'prmtop':
            raise InputError(f'"{prmtop_filepath}" is not a name for a prmtop file')
        # In we do not have mdanalysis in our environment then we cannot proceed
        if not is_imported('MDAnalysis'):
            raise InputError('Missing dependency error: MDAnalysis')
        # Parse the topology using MDanalysis
        parser = MDAnalysis.topology.TOPParser.TOPParser(prmtop_filepath)
        mdanalysis_topology = parser.parse()
        mdanalysis_universe = MDAnalysis.Universe(mdanalysis_topology)
        return cls.from_mdanalysis(mdanalysis_universe)

    @classmethod
    def from_tpr_file(cls, tpr_filepath: str):
        """Set the structure from a tpr file."""
        # Make sure the input file exists and has the right format
        tpr_file = File(tpr_filepath)
        if not tpr_file.exists:
            raise InputError(f'File "{tpr_filepath}" not found')
        if not tpr_file.format == 'tpr':
            raise InputError(f'"{tpr_filepath}" is not a name for a tpr file')
        # In we do not have mdanalysis in our environment then we cannot proceed
        if not is_imported('MDAnalysis'):
            raise InputError('Missing dependency error: MDAnalysis')
        # Parse the topology using MDanalysis
        parser = MDAnalysis.topology.TPRParser.TPRParser(tpr_filepath)
        mdanalysis_topology = parser.parse()
        mdanalysis_universe = MDAnalysis.Universe(mdanalysis_topology)
        return cls.from_mdanalysis(mdanalysis_universe)

    @classmethod
    def from_file(cls, mysterious_filepath: str):
        """Set the structure from a file if the file format is supported."""
        mysterious_file = File(mysterious_filepath)
        if mysterious_file.format == 'pdb':
            return cls.from_pdb_file(mysterious_file.path)
        if mysterious_file.format == 'cif':
            return cls.from_mmcif_file(mysterious_file.path)
        if mysterious_file.format == 'prmtop':
            return cls.from_prmtop_file(mysterious_file.path)
        if mysterious_file.format == 'tpr':
            return cls.from_tpr_file(mysterious_file.path)
        raise InputError(f'Not supported format ({mysterious_file.format}) to setup a Structure')

    def get_atom_count(self) -> int:
        """Get the number of atoms in the structure."""
        return len(self.atoms)
    atom_count = property(get_atom_count, None, None, "The number of atoms in the structure (read only)")

    def get_residue_count(self) -> int:
        """Get the number of residues in the structure (read only)."""
        return len(self.residues)
    residue_count = property(get_residue_count, None, None, "Number of residues in the structure (read only)")

    def get_chain_count(self) -> int:
        """Get the number of chains in the structure."""
        return len(self.chains)
    chain_count = property(get_chain_count, None, None, "Number of chains in the structure (read only)")

    def fix_atom_elements(self, trust: bool = True, show_warnings: bool = True) -> bool:
        """Fix atom elements by guessing them when missing.
        Set all elements with the first letter upper and the second (if any) lower.
        Also check if atom elements are coherent with atom names.

        Args:
            trust (bool): If 'trust' is set as False then we impose elements according to what we can guess from the atom name.
            show_warnings (bool): Warn about suspicious, modified and added elements.

        Returns:
            bool:
                Return True if any element was modified or False if not.

        """
        # If elements were already fixed then skip this process
        if self._fixed_atom_elements: return False
        # Track if any elements were modified or added
        modified = False
        added = False
        # Save the wrong guesses for a final report
        # This way we do not crowd the terminal with logs when a lot of atoms are affected
        reports = {}
        for atom in self.atoms:
            # Make sure elements have the first letter cap and the second letter not cap
            if atom.element:
                new_element = first_cap_only(atom.element)
                if atom.element != new_element:
                    atom.element = new_element
                    modified = True
                # Check the element to match what we would guess from the atom name
                # In case it does not just warn the user
                guess = atom.guess_element()
                if atom.element != guess:
                    report = (atom.name, atom.element, guess)
                    report_count = reports.get(report, 0)
                    reports[report] = report_count + 1
                    if not trust:
                        atom.element = guess
                        modified = True
            # If elements are missing then guess them from atom names
            else:
                atom.element = atom.guess_element()
                added = True
        # Warn the user about anormalies
        for report, count in reports.items():
            atom_name, atom_element, guess = report
            if show_warnings:
                warn(f"Suspicious element for atom {atom_name}: {atom_element} -> shoudn't it be {guess}? ({count} occurrences)")
        # Warn the user that some elements were modified
        if show_warnings:
            if modified: warn('Atom elements have been modified')
            if added: warn('Atom elements were missing and have been added')
        # Set atom elements as fixed in order to avoid repeating this process
        self._fixed_atom_elements = True
        return modified or added

    def set_new_coordinates(self, new_coordinates: list[Coords]):
        """Set new coordinates."""
        # Make sure the list of coordinates is as long as the number of atoms
        if len(new_coordinates) != self.atom_count:
            raise ValueError(f'The number of coordinates ({len(new_coordinates)}) does not match the number of atoms ({self.atom_count})')
        # Overwrite current coordinates with the new coordinates
        for i, atom in enumerate(self.atoms):
            atom.coords = tuple(new_coordinates[i])
        # Unsafe bonds are guessed from coordinates so they must be guessed again
        # e.g. atoms split by the periodic boundary have no bonds until the structure is imaged
        self._unsafe_bonds = None

    def get_ion_atom_indices(self) -> set:
        """Get all supported ion atom indices together in a set."""
        # If we already did this then return the stored value
        if self._ion_atom_indices != None:
            return self._ion_atom_indices
        # Find ion atom indices
        indices = set()
        for atom in self.atoms:
            if atom.element in SUPPORTED_ION_ELEMENTS:
                indices.add(atom.index)
        self._ion_atom_indices = indices
        return self._ion_atom_indices
    ion_atom_indices = property(get_ion_atom_indices, None, None, "Atom indices for what we consider supported ions")

    def get_dummy_atom_indices(self) -> set:
        """Get all dummy atom indices together in a set."""
        # If we already did this then return the stored value
        if self._dummy_atom_indices != None:
            return self._dummy_atom_indices
        # Find ion atom indices
        indices = set()
        for atom in self.atoms:
            if atom.element == DUMMY_ATOM_ELEMENT:
                indices.add(atom.index)
        self._dummy_atom_indices = indices
        return self._dummy_atom_indices
    dummy_atom_indices = property(get_dummy_atom_indices, None, None, "Atom indices for what we consider dummy atoms")

    def get_pdb_chain_names_map(self, show_warnings: bool = True, accept_limitations: bool = False) -> dict[str, str]:
        """Get a map between current chain names and chain names which fit in the PDB format.
        Chain names in PDB format are limited to 1 character, so longer chain names are renamed to fit in.
        If there are more chains than letters in the alphabet then chains can not be renamed and an error is raised.
        If limitations are accepted then all chains are named 'X' instead.
        """
        # Get chain names in order of appearance, so renamed chains follow the same order
        chain_names = list(dict.fromkeys(chain.name for chain in self.chains))
        long_chain_names = [chain_name for chain_name in chain_names if len(chain_name) > 1]
        # Keep short chain names as they are
        chain_names_map = {chain_name: chain_name for chain_name in chain_names if len(chain_name) <= 1}
        if len(long_chain_names) == 0: return chain_names_map
        # If there are more chains than letters then we can not rename them
        if len(chain_names) > len(AVAILABLE_LETTERS):
            if not accept_limitations:
                raise InputError(f'There are {len(chain_names)} chains in the structure but the PDB format supports only' +
                    f' {len(AVAILABLE_LETTERS)} chains (one letter per chain).\n' +
                    '  Use the mmCIF format instead, or accept the PDB limitations and then all chains will be named "X".')
            return {chain_name: 'X' for chain_name in chain_names}
        used_chain_names = set(chain_names_map.values())
        # Issue new chain names for those which are too long
        # Try to make them coherent, but if it is not possible then just get the next available letter
        for chain_name in long_chain_names:
            # Atempt to use the first letter as chain name
            shorten_chain_name = chain_name[0]
            # If this is already in use then simply get the next available letter in the alphabet
            # Note that there are always available letters since there are less chains than letters
            if shorten_chain_name in used_chain_names:
                shorten_chain_name = next(name for name in AVAILABLE_LETTERS if name not in used_chain_names)
            # Add the shorten name to the map and set it as already used
            used_chain_names.add(shorten_chain_name)
            chain_names_map[chain_name] = shorten_chain_name
        # Warn the user about the chain renaming
        if show_warnings:
            warn(f'Chain names with more than 1 character (e.g. "{long_chain_names[0]}")' +
            ' are not supported in PDB format. Chains will be renamed to fit in.')
            for chain_name in long_chain_names:
                print(f' Chain {chain_name} will be renamed as {chain_names_map[chain_name]}')
        return chain_names_map

    def generate_pdb(self, show_warnings: bool = True, accept_limitations: bool = False):
        """Generate a pdb file content with the current structure.
        Chain names longer than 1 character are renamed to fit in the PDB format (see get_pdb_chain_names_map).
        """
        content = 'REMARK workflow generated pdb file\n'
        if len(self.residues) >= 65536:
            if show_warnings: warn('More than 65536 residues found. Cycling residue numeration to fit to PDB 4-character limit.')
        chain_names_map = self.get_pdb_chain_names_map(show_warnings=show_warnings, accept_limitations=accept_limitations)
        # Iterate atoms as we write them to the output content
        for a, atom in enumerate(self.atoms):
            residue = atom.residue
            index = str((a+1) % 100000).rjust(5)
            name = ' ' + atom.name.ljust(3) if len(atom.name) < 4 else atom.name
            residue_name = residue.name.ljust(4) if residue else 'XXX'.ljust(4)
            chain = atom.chain
            if chain is None: raise RuntimeError(f'Residue {residue.label} has no chain')
            chain_name = chain_names_map[chain.name]
            residue_number = str(residue.number).rjust(4) if residue else '0'.rjust(4)
            # If residue number is longer than 4 characters then we must parse to hexadecimal
            if len(residue_number) > 4:
                # If there is more than hex FFFF (16⁴, 65536) residues we have to cycle the numeration
                # to fit to PDB 4-character limit. This can happen with waters before filtering them out.
                residue_number = hex(residue.number % 65536)[2:].rjust(4)
            icode = residue.icode if residue.icode and len(residue.icode) else ' '
            # Make sure we have atom coordinates
            if atom.coords == None:
                raise InputError('Trying to write a PDB file from a structure with atoms without coordinates')
            x_coord, y_coord, z_coord = ["{:.3f}".format(coord).rjust(8) for coord in atom.coords]
            occupancy = '1.00'  # Just a placeholder
            temp_factor = '0.00'  # Just a placeholder
            element = atom.element.rjust(2)
            atom_line = ('ATOM  ' + index + ' ' + name + ' ' + residue_name
                + chain_name + residue_number + icode + '   ' + x_coord + y_coord + z_coord
                + '  ' + occupancy + '  ' + temp_factor + '          ' + element).ljust(80) + '\n'
            content += atom_line
        return content

    def generate_pdb_file(self, pdb_filepath: str, show_warnings: bool = True, accept_limitations: bool = False):
        """Generate a pdb file with current structure."""
        pdb_content = self.generate_pdb(show_warnings=show_warnings, accept_limitations=accept_limitations)
        with open(pdb_filepath, "w") as file:
            file.write(pdb_content)

    def generate_mmcif(self) -> str:
        """Generate a mmCIF file content with the current structure.
        Only the atom site table is written, which is enough for other tools to read the structure.
        Chain names are written both as label and author chains since some tools (e.g. VMD) read only the label chain.
        """
        lines = ['data_structure', '#', 'loop_']
        lines += [MMCIF_ATOM_FIELD_PREFIX + field for field in MMCIF_ATOM_FIELDS]
        for a, atom in enumerate(self.atoms):
            residue = atom.residue
            chain = atom.chain
            if chain is None: raise RuntimeError(f'Residue {residue.label} has no chain')
            # Make sure we have atom coordinates
            if atom.coords == None:
                raise InputError('Trying to write a mmCIF file from a structure with atoms without coordinates')
            name = mmcif_value(atom.name)
            residue_name = mmcif_value(residue.name)
            residue_number = str(residue.number)
            icode = mmcif_value(residue.icode)
            # Blank chains are written as inapplicable values since mmCIF values can not be blank
            chain_name = MMCIF_INAPPLICABLE_VALUE if chain.name == ' ' else mmcif_value(chain.name)
            x_coord, y_coord, z_coord = ["{:.3f}".format(coord) for coord in atom.coords]
            values = ['ATOM', str(a + 1), mmcif_value(atom.element), name, MMCIF_INAPPLICABLE_VALUE, residue_name,
                chain_name, MMCIF_MISSING_VALUE, residue_number, icode, x_coord, y_coord, z_coord, '1.00', '0.00',
                MMCIF_MISSING_VALUE, residue_number, residue_name, chain_name, name, '1']
            lines.append(' '.join(values))
        lines.append('#')
        return '\n'.join(lines) + '\n'

    def generate_mmcif_file(self, mmcif_filepath: str):
        """Generate a mmCIF file with current structure."""
        mmcif_content = self.generate_mmcif()
        with open(mmcif_filepath, "w") as file:
            file.write(mmcif_content)

    def generate_file(self, filepath: str, show_warnings: bool = True, accept_limitations: bool = False):
        """Generate a structure file in the format set by the file extension (pdb or cif)."""
        file_format = File(filepath).format
        if file_format == 'pdb':
            return self.generate_pdb_file(filepath, show_warnings=show_warnings, accept_limitations=accept_limitations)
        if file_format == 'cif':
            return self.generate_mmcif_file(filepath)
        raise InputError(f'Not supported format ({file_format}) to write a structure file')

    def get_vmd_format(self) -> str:
        """Get the format to write this structure for VMD to read it.
        VMD reads our chains from mmCIF, but it fails to load a mmCIF file with elements it does not know.
        In this case we use PDB, where chain names may be changed.
        """
        if all(atom.element in VMD_MMCIF_ELEMENTS for atom in self.atoms): return 'cif'
        return 'pdb'

    def get_pytraj_topology(self):
        """Get the structure equivalent pytraj topology."""
        # In we do not have pytraj in our environment then we cannot proceed
        if not is_imported('pytraj'):
            raise InputError('Missing dependency error: pytraj')
        # Generate a mmCIF file from the current structure to feed pytraj
        mmcif_filepath = get_auxiliar_filepath('.structure.cif')
        self.generate_mmcif_file(mmcif_filepath)
        pytraj_topology = pytraj.load_topology(filename=mmcif_filepath)
        os.remove(mmcif_filepath)
        return pytraj_topology

    SUPPORTED_SELECTION_SYNTAXES = {'vmd', 'pytraj', 'gmx'}
    def select(self, selection_string: str, syntax: str = 'vmd') -> 'Selection':
        """Select atoms from the structure thus generating an atom indices list.

        Different tools may be used to make the selection:
        - vmd (default)
        - pytraj
        """
        if syntax == 'vmd':
            vmd_format = self.get_vmd_format()
            # Chain names longer than 1 character are changed in the PDB so selections by chain could select the wrong atoms
            # If all chain names have 1 character then they are kept as they are and the selection is fine
            if vmd_format == 'pdb' and 'chain' in selection_string.lower() \
                and any(len(chain.name) > 1 for chain in self.chains):
                raise ToolError(f'Selection "{selection_string}" can not use chains with this structure.\n'
                    '  VMD can not read mmCIF files with non-standard elements (e.g. coarse grain) so it is given a PDB,\n'
                    '  where chain names with more than 1 character are changed. Please select atoms by other means (e.g. residue numbers).')
            # Generate a structure file for vmd to read it
            auxiliar_vmd_filepath = get_auxiliar_vmd_filepath(vmd_format)
            self.generate_file(auxiliar_vmd_filepath, show_warnings=False, accept_limitations=True)
            # Use vmd to find atom indices
            atom_indices = get_vmd_selection_atom_indices(auxiliar_vmd_filepath, selection_string)
            os.remove(auxiliar_vmd_filepath)
            if len(atom_indices) == 0:
                return Selection()
            return Selection(atom_indices)
        if syntax == 'pytraj':
            # In we do not have pytraj in our environment then we cannot proceed
            if not is_imported('pytraj'):
                raise InputError('Missing dependency error: pytraj')
            pytraj_topology = self.get_pytraj_topology()
            pytraj_selection = pytraj_topology[selection_string]
            atom_indices = [atom.index for atom in pytraj_selection.atoms]
            if len(atom_indices) == 0:
                return Selection()
            return Selection(atom_indices)
        if syntax == 'gmx':
            # Generate a pdb strucutre to feed gmx
            # Note that gmx can not read mmCIF files, but chains do not matter here
            auxiliar_pdb_filepath = get_auxiliar_pdb_filepath()
            self.generate_pdb_file(auxiliar_pdb_filepath, accept_limitations=True)
            auxiliar_pdb_file = File(auxiliar_pdb_filepath)
            # Create the index file with the current atom selection
            index_filepath = '.structure.ndx'
            index_file = File(index_filepath)
            selection_name, selection_exists = make_index(auxiliar_pdb_file, index_file, selection_string)
            if not selection_exists:
                available_selections = ', '.join(list(index_groups.keys()))
                raise InputError(f'Something was wrong with the selection. Available gromacs selections: {available_selections}')
            # Read the index file to capture the selection of atoms
            index_groups = read_ndx(index_file)
            indices = index_groups.get(selection_name, None)
            if indices == None: raise RuntimeError('Atom group must exist at this point')
            auxiliar_pdb_file.remove()
            index_file.remove()
            # Return the parsed selection
            return Selection(indices)

        options = ', '.join(self.SUPPORTED_SELECTION_SYNTAXES)
        raise InputError(f'Syntax "{syntax}" is not supported. Choose one of the following: {options}')

    def select_atom_indices(self, atom_indices: list[int]) -> 'Selection':
        """Set a function to make selections using atom indices."""
        # Check atom indices to be in the structure
        atom_count = self.atom_count
        for atom_index in atom_indices:
            if atom_index >= atom_count:
                raise InputError(f'Atom index {atom_index} is out of range ({atom_count})')
        return Selection(atom_indices)

    def select_residue_indices(self, residue_indices: list[int]) -> 'Selection':
        """Set a function to make selections using residue indices."""
        # WARNING: The following line gets stucked sometimes, idk why
        # atom_indices = sum([ self.residues[index].atom_indices for index in residue_indices ], [])
        atom_indices = []
        for index in residue_indices:
            atom_indices += self.residues[index].atom_indices
        return Selection(atom_indices)

    def select_chain_indices(self, chain_indices: list[int]) -> 'Selection':
        """Set a function to make selections using chain indices."""
        # WARNING: The following line gets stucked sometimes, idk why
        # atom_indices = sum([ self.residues[index].atom_indices for index in residue_indices ], [])
        atom_indices = []
        for index in chain_indices:
            atom_indices += self.chains[index].atom_indices
        return Selection(atom_indices)

    def select_all(self) -> 'Selection':
        """Get a selection with all atoms."""
        return Selection(list(range(self.atom_count)))

    def select_by_classification(self, classification: str) -> 'Selection':
        """Select atoms according to the classification of its residue."""
        atom_indices = []
        for residue in self.residues:
            if residue.classification == classification:
                atom_indices += residue.atom_indices
        return Selection(atom_indices)

    def select_water(self) -> 'Selection':
        """Select water atoms.
        WARNING: This logic is a bit guessy and it may fail for non-standard residue named structures.
        """
        return self.select_by_classification('solvent')

    def select_water_by_residue_name(self) -> 'Selection':
        """Select water atoms by residue name only.
        Use this when atom elements are not known yet (e.g. coarse grained atoms are not flagged yet).
        """
        atom_indices = []
        for residue in self.residues:
            if residue.name in STANDARD_SOLVENT_RESIDUE_NAMES:
                atom_indices += residue.atom_indices
        return Selection(atom_indices)

    def select_ions(self) -> 'Selection':
        """Select ions."""
        return self.select_by_classification('ion')

    def select_counter_ions(self, charge: Optional[str] = None) -> 'Selection':
        """Select counter ion atoms.
        WARNING: This logic is a bit guessy and it may fail for non-standard atom named structures.
        """
        counter_ion_indices = []
        # Set the accepted names accoridng to the charge
        if charge == None:
            accepted_names = STANDARD_COUNTER_ION_ATOM_NAMES
        elif charge == '+':
            accepted_names = STANDARD_COUNTER_CATION_ATOM_NAMES
        elif charge == '-':
            accepted_names = STANDARD_COUNTER_ANION_ATOM_NAMES
        else:
            raise ValueError('Not supported charge')
        # Iterate atoms
        for atom in self.atoms:
            # If the residue has not one single atom then it is not an ion
            if len(atom.residue.atoms) != 1: continue
            # Get a simplified version of the atom name
            # Set all letters upper and remove non-letter characters (e.g. '+' and '-' symbols)
            simple_atom_name = ''.join(filter(str.isalpha, atom.name.upper()))
            if simple_atom_name in accepted_names:
                counter_ion_indices.append(atom.index)
        return Selection(counter_ion_indices)

    def select_water_and_counter_ions(self) -> 'Selection':
        """Select both water and counter ions."""
        return self.select_water() + self.select_counter_ions()

    def select_heavy_atoms(self) -> 'Selection':
        """Select heavy atoms."""
        atom_indices = []
        for atom in self.atoms:
            # If the atom is not an hydrogen then add it to the list
            if atom.element != 'H':
                atom_indices.append(atom.index)
        return Selection(atom_indices)

    def select_protein(self) -> 'Selection':
        """Select protein atoms.
        WARNING: Note that there is a small difference between VMD protein and our protein.
        This function is improved to consider terminal residues as proteins.
        VMD considers protein any residue including N, C, CA and O while terminals may have OC1 and OC2 instead of O.
        """
        return self.select_by_classification('protein')

    def select_nucleic(self) -> 'Selection':
        """Select nucleic atoms."""
        return self.select_by_classification('dna') + self.select_by_classification('rna')

    def select_lipids(self) -> 'Selection':
        """Select lipids."""
        return self.select_by_classification('fatty') + self.select_by_classification('steroid')

    def count_molecules(self, selection: 'Selection', limit: Optional[int] = None) -> int:
        """Count the molecules with atoms in the selection, stopping at the limit if given.
        A molecule is a group of bonded residues of any classification, since a lipid may be split in several residues
        whose head is not a lipid (e.g. PA, PC and OL in AMBER). Residues missing bonds (e.g. ignored bonds) count alone.
        """
        visited_residue_indices = set()
        count = 0
        for residue_index in self.get_selection_residue_indices(selection):
            if residue_index in visited_residue_indices: continue
            count += 1
            if count == limit: break
            # Visit every residue bonded to this one, directly or through others
            pending_residue_indices = [residue_index]
            while pending_residue_indices:
                current_residue_index = pending_residue_indices.pop()
                if current_residue_index in visited_residue_indices: continue
                visited_residue_indices.add(current_residue_index)
                residue = self.residues[current_residue_index]
                if residue.is_missing_any_bonds(): continue
                pending_residue_indices += residue.get_bonded_residue_indices()
        return count

    def select_carbohydrates(self) -> 'Selection':
        """Select carbohydrates."""
        return self.select_by_classification('carbohydrate')

    def select_ligands(self, inchikey_map: list[dict]) -> 'Selection':
        """Get a selection of all the ligand residues in the system based on the inchikey map."""
        ligands_selection = Selection()
        for inchikey_data in inchikey_map:
            if inchikey_data['is_ligand']:
                ligands_selection += self.select_residue_indices(inchikey_data['residue_indices'])
        return ligands_selection

    def select_pbc_guess(self) -> 'Selection':
        """Return a selection of the typical PBC atoms: solvent, counter ions and membrane lipids.
        Lipids are guessed as PBC only with enough lipid molecules for a membrane leaflet (MIN_LEAFLET_LIPIDS).
        Fewer lipids are ligands or cofactors (e.g. a fatty acid or a steroid hormone bound to a protein).
        Unbound ones are found later by the cross-PBC escape test, which adds them to an automatic PBC selection.
        WARNING: This is just a guess.
        """
        pbc_selection = self.select_water() + self.select_counter_ions()
        lipids_selection = self.select_lipids()
        if self.count_molecules(lipids_selection, limit=MIN_LEAFLET_LIPIDS) >= MIN_LEAFLET_LIPIDS:
            pbc_selection += lipids_selection
        return pbc_selection

    def select_cg(self) -> 'Selection':
        """Select coarse grain atoms."""
        return Selection([atom.index for atom in self.atoms if atom.element == CG_ATOM_ELEMENT])

    def select_dummy(self) -> 'Selection':
        """Select dummy atoms."""
        return Selection([atom.index for atom in self.atoms if atom.element == DUMMY_ATOM_ELEMENT])

    def select_missing_bonds(self) -> 'Selection':
        """Select the atoms with missing bonds."""
        return Selection([index for index, bonds in enumerate(self.bonds) if bonds == MISSING_BONDS])

    def select_cartoon(self, include_terminals: bool = False) -> 'Selection':
        """Select cartoon representable regions for VMD.

        Rules are:
          1. Residues must be protein (i.e. must contain C, CA, N and O atoms) or nucleic (P, OP1, OP2, O3', C3', C4', C5', O5')
          2. There must be at least 3 covalently bonded residues

        It does not matter their chain, numeration or even index order as long as they are bonded.
        * Note that we can represent cartoon while we display one residue alone, but it must be connected anyway.
        Also, we have the option to include terminals in the cartoon selection although they are not representable.
        This is helpful for the screenshot: terminals are better hidden than represented as ligands.
        """
        # Set fragments which are candidate to be cartoon representable
        fragments = []
        # Get protein fragments according to VMD
        protein_selection = self.select_protein() - self.select_cg() if include_terminals else self.select('protein', syntax='vmd')
        if protein_selection:
            fragments += list(self.find_fragments(protein_selection))
        # Get nucleic fragments according to VMD
        nucleic_selection = self.select_nucleic() - self.select_cg()
        if nucleic_selection:
            fragments += list(self.find_fragments(nucleic_selection))
        # Set the final selection including all valid fragments
        cartoon_selection = Selection()
        # Iterate over every fragment
        for fragment in fragments:
            # Make sure the fragment has at least 3 residues before adding it to the cartoon selection
            fragment_residue_indices = self.get_selection_residue_indices(fragment)
            if len(fragment_residue_indices) >= 3:
                cartoon_selection += fragment
        return cartoon_selection

    def invert_selection(self, selection: 'Selection') -> 'Selection':
        """Invert a selection."""
        atom_indices = list(range(self.atom_count))
        for atom_index in selection.atom_indices:
            atom_indices[atom_index] = None
        return Selection([atom_index for atom_index in atom_indices if atom_index != None])

    def get_selection_residue_indices(self, selection: 'Selection') -> list[int]:
        """Given an atom selection, get a list of residue indices for residues implicated.
        Note that if a single atom from the residue is in the selection then the residue index is returned.
        """
        return list(set([self.atoms[atom_index].residue_index for atom_index in selection.atom_indices]))

    def get_selection_residues(self, selection: 'Selection') -> list['Residue']:
        """Given an atom selection, get a list of residues implicated.
        Note that if a single atom from the residue is in the selection then the residue is returned.
        """
        residue_indices = self.get_selection_residue_indices(selection)
        return [self.residues[index] for index in residue_indices]

    def get_selection_chain_indices(self, selection: 'Selection') -> list[int]:
        """Given an atom selection, get a list of chain indices for chains implicated.
        Note that if a single atom from the chain is in the selection then the chain index is returned.
        """
        return list(set([self.atoms[atom_index].chain_index for atom_index in selection.atom_indices]))

    def get_selection_chains(self, selection: 'Selection') -> list['Chain']:
        """Given an atom selection, get a list of chains implicated.
        Note that if a single atom from the chain is in the selection then the chain is returned.
        """
        chain_indices = self.get_selection_chain_indices(selection)
        return [self.chains[index] for index in chain_indices]

    def get_selection_classification(self, selection: 'Selection') -> str:
        """Get type of the chain."""
        # Get selection residues
        selection_residue_indices = self.get_selection_residue_indices(selection)

        # Inicializar contadores para cada tipo de residuo
        residue_counts = {}

        # Count the residues of each type
        for residue_index in selection_residue_indices:
            residue = self.residues[residue_index]
            res_class = residue.classification
            if res_class in residue_counts:
                residue_counts[res_class] += 1
            else:
                # If the classification is not recognized, count it as "other"
                residue_counts[res_class] = 1

        # Some nucleic residue names are used for both DNA and RNA so they are classified just as 'nucleic'
        # If the rest of nucleic residues are only DNA or only RNA then count these residues as such
        has_dna, has_rna = 'dna' in residue_counts, 'rna' in residue_counts
        if 'nucleic' in residue_counts and has_dna != has_rna:
            nucleic_type = 'dna' if has_dna else 'rna'
            residue_counts[nucleic_type] += residue_counts.pop('nucleic')

        # Count the total number of residues in the selection
        total_residues = sum(residue_counts.values())
        if total_residues == 0: raise ValueError('Should have residues at this point')

        # Calculate the proportion of each type of residue
        proportions = {k: v / total_residues for k, v in residue_counts.items()}

        # If one type of residue dominates, return it
        primary_type = max(proportions, key=proportions.get)
        # We establish a threshold of 80% to consider a chain as a single type
        if proportions[primary_type] >= 0.8:
            return primary_type

        # Special cases
        relevant_threshold = 0.3
        if proportions.get("dna", 0) > relevant_threshold and proportions.get("rna", 0) > relevant_threshold:
            return "nucleic"
        if proportions.get("carbohydrate", 0) > relevant_threshold and proportions.get("protein", 0) > relevant_threshold:
            return "glycoprotein"
        if proportions.get("fatty", 0) > relevant_threshold and proportions.get("steroid", 0) > relevant_threshold:
            return "lipid"

        # Any other combinations of different main proportions
        main_proportions = {k: v for k, v in proportions.items() if v > relevant_threshold}
        # Nothing is above the threshold
        if len(main_proportions) == 0:
            return "mix"
        # There is only one thing above threshold
        elif len(main_proportions) == 1:
            return f"{primary_type}/mix"
        # There are two things above threshold
        elif len(main_proportions) == 2:
            other_type = next(key for key in main_proportions.keys() if key != primary_type)
            return f"{primary_type}/{other_type}"
        # There are three things above the threshold (more is not possible)
        else:
            return "mix"

    def filter(self, selection: Union['Selection', str], selection_syntax: str = 'vmd') -> 'Structure':
        """Create a new structure from the current using a selection to filter the atoms we want to keep."""
        if not selection: raise RuntimeError('No selection was passed')
        # In case the selection is not an actual Selection, but a string, parse the string into a Selection
        if type(selection) == str:
            selection = self.select(selection, selection_syntax)
        new_atoms = []
        new_residues = []
        new_chains = []
        # Get the selected atoms
        # Generate dictionaries with new indexes as keys and previous indexes as values for atoms, residues and chains
        # This is done with this structure for the residues and chains further to find the new indices fast
        new_atom_indices = {}
        # Collect also original indices to related atom residues and chains
        original_atom_residue_indices = []
        for new_index, original_index in enumerate(selection.atom_indices):
            # Make a copy of the selected atom in order to not modify the original one
            original_atom = self.atoms[original_index]
            new_atom = original_atom.clone()
            new_atoms.append(new_atom)
            # Save old and new indices in order to reconfigure all indices later
            new_atom_indices[original_index] = new_index
            original_atom_residue_indices.append(original_atom.residue_index)
        # Find the selected residues
        selected_residue_indices = list(set(original_atom_residue_indices))
        # Repeat the original/new indices backup we did before
        new_residue_indices = {}
        original_residue_atom_indices = []
        original_residue_chain_indices = []
        for new_index, original_index in enumerate(selected_residue_indices):
            # Make a copy of the selected residue in order to not modify the original one
            original_residue = self.residues[original_index]
            new_residue = original_residue.clone()
            new_residues.append(new_residue)
            # Save old and new indices in order to reconfigure all indices later
            new_residue_indices[original_index] = new_index
            original_residue_atom_indices.append(original_residue.atom_indices)
            original_residue_chain_indices.append(original_residue.chain_index)
        # Find the selected chains
        selected_chain_indices = list(set(original_residue_chain_indices))
        # Repeat the original/new indices backup we did before
        new_chain_indices = {}
        original_chain_residue_indices = []
        for new_index, original_index in enumerate(selected_chain_indices):
            # Make a copy of the selected chain in order to not modify the original one
            original_chain = self.chains[original_index]
            new_chain = original_chain.clone()
            new_chains.append(new_chain)
            # Save old and new indices in order to reconfigure all indices later
            new_chain_indices[original_index] = new_index
            original_chain_residue_indices.append(original_chain.residue_indices)
        # Finally, reset indices in all instances
        for a, atom in enumerate(new_atoms):
            atom.residue_index = new_residue_indices[original_atom_residue_indices[a]]
        for r, residue in enumerate(new_residues):
            atom_indices = []
            for original_index in original_residue_atom_indices[r]:
                new_index = new_atom_indices.get(original_index, None)
                if new_index != None:
                    atom_indices.append(new_index)
            residue.atom_indices = atom_indices
            residue.chain_index = new_chain_indices[original_residue_chain_indices[r]]
        for c, chain in enumerate(new_chains):
            residue_indices = []
            for original_index in original_chain_residue_indices[c]:
                new_index = new_residue_indices.get(original_index, None)
                if new_index != None:
                    residue_indices.append(new_index)
            chain.residue_indices = residue_indices
        # DANI: Faltan los bonds
        return Structure(atoms=new_atoms, residues=new_residues, chains=new_chains)

    def filter_away(self, selection: Union['Selection', str], selection_syntax: str = 'vmd') -> 'Structure':
        """Create a new structure from the current using a selection to filter the atoms we want to remove."""
        inverted_selection = self.invert_selection(selection)
        return self.filter(inverted_selection, selection_syntax)

    def chainer(self,
                 selection: Optional['Selection'] = None,
                 letter: Optional[str] = None,
                 whole_fragments: bool = False):
        """Set chains on demand.
        If no selection is passed then the whole structure will be affected.
        If no chain is passed then a "chain by fragment" logic will be applied.
        """
        # If there is no selection we consider all atoms
        if selection == None:
            selection = self.select_all()
        # If the selection is empty then there is nothing to do here
        if len(selection) == 0: return
        # If a letter is specified then the logic is way simpler
        if letter and not whole_fragments:
            self.set_selection_chain_name(selection, letter)
            return
        # If a letter is not specified we run the "fragments" logic
        fragment_getter = self.find_whole_fragments if whole_fragments else self.find_fragments
        for fragment in fragment_getter(selection):
            chain_name = letter if letter else self.get_available_chain_name()
            self.set_selection_chain_name(fragment, chain_name)

    def auto_chainer(self, verbose: bool = False, keep_author_names: bool = False):
        """Smart function to set chains automatically.
        Original chains will be overwritten.
        If keep_author_names is True then every new chain with exactly the same residues
        as an original chain takes the original chain name.
        """
        if verbose: print('Running auto-chainer')
        # Save the residues of every original chain with a name
        author_chain_names = {frozenset(chain.residue_indices): chain.name
            for chain in self.chains if chain.name.strip()}
        # Set all chains to X
        self.chainer(letter='X')
        # Set solvent and ions as a unique chain
        ion_selection = self.select_ions()
        if verbose: print(f' Ion atoms: {len(ion_selection)}')
        solvent_selection = self.select_water()
        if verbose: print(f' Solvent atoms: {len(solvent_selection)}')
        ion_and_indices_selection = ion_selection + solvent_selection
        self.chainer(selection=ion_and_indices_selection, letter='S')
        # Set fatty acids and steroids as a unique chain
        # RUBEN: con whole_fragments algunos carbohidratos se sobreescriben como glucolípidos
        # DANI: Se podrían descartarían residuos que no pertenezcan a la membrana por proximidad
        membrane_selection = self.select_lipids()
        if verbose: print(f' Membrane atoms: {len(membrane_selection)}')
        self.chainer(selection=membrane_selection, letter='M', whole_fragments=True)
        # Set carbohydrates as a unique chain as well, just in case we have glycans
        # Note that in case glycan atoms are mixed with protein atoms glycan chains will be overwritten
        # However this is not a problem. It is indeed the best solution if we don't want ro resort atoms
        carbohydrate_selection = self.select_carbohydrates()
        if verbose: print(f' Carbohydrate atoms: {len(carbohydrate_selection)}')
        self.chainer(selection=carbohydrate_selection, letter='H')
        # Add a chain per fragment for both proteins and nucleic acids
        protein_selection = self.select_protein()
        if verbose: print(f' Protein atoms: {len(protein_selection)}')
        nucleic_selection = self.select_nucleic()
        if verbose: print(f' Nucleic acid atoms: {len(nucleic_selection)}')
        protein_and_nucleic_selection = protein_selection + nucleic_selection
        self.chainer(selection=protein_and_nucleic_selection)
        # At this point we should have covered most of the molecules in the structure
        # However, in case there are more molecules, we have already set them all as a single chain ('X')
        # Here we do not apply the chain per fragment logic since it may be dangerous
        # Note that we may have a lot of independent residues (and thus a los of small fragments)
        # This would make a huge number of meaningless chains
        # As the last step, fix repeated chains
        # RUBEN: sacar esta parte ya que se hace luego en el structure_corrector?
        self.check_repeated_chains(fix_chains=True)
        # If at the very end of the process we still have only one chain X then set it as chain A
        # Otherwise it will look like it is still missing chains
        # This means the whole system is a single ligand or "other"
        if self.chain_count == 1 and self.chains[0].name == 'X':
            self.chainer(letter='A')
        if keep_author_names:
            self.restore_author_chain_names(author_chain_names)

    def restore_author_chain_names(self, author_chain_names: dict[frozenset, str]):
        """Rename chains with the original name of the chain having exactly the same residues.
        Other chains keep their names unless the name is now used by a renamed chain.
        In this case they get the first available name.
        """
        # Rename the chains which match an original chain
        # If two original chains had the same name then only the first match takes the name
        kept_names = set()
        renamed_chain_indices = set()
        for chain_index, chain in enumerate(self.chains):
            author_name = author_chain_names.get(frozenset(chain.residue_indices), None)
            if author_name is None or author_name in kept_names: continue
            chain.name = author_name
            kept_names.add(author_name)
            renamed_chain_indices.add(chain_index)
        # Rename the rest of chains if their name is now used by a renamed chain
        new_names = []
        for chain_index, chain in enumerate(self.chains):
            if chain_index in renamed_chain_indices: continue
            used_names = [other.name for other_index, other in enumerate(self.chains) if other_index != chain_index]
            if chain.name in used_names:
                chain.name = self.get_available_chain_name()
            new_names.append(chain.name)
        print(f' Author chains kept: {", ".join(sorted(kept_names)) or "none"}')
        print(f' New chains: {", ".join(new_names) or "none"}')

    def raw_protein_chainer(self):
        """Find protein chains with an alternative system (anything else is chained as 'X').
        This system does not depend on VMD.
        It totally overrides previous chains since it is expected to be used only when chains are missing.
        """
        current_chain = self.get_available_chain_name()
        previous_alpha_carbon = None
        for residue in self.residues:
            alpha_carbon = next((atom for atom in residue.atoms if atom.name == 'CA'), None)
            if not alpha_carbon:
                residue.set_chain('X')
                continue
            # Connected aminoacids have their alpha carbons at a distance of around 3.8 Ångstroms
            residues_are_connected = previous_alpha_carbon and calculate_distance(previous_alpha_carbon, alpha_carbon) < 4
            if not residues_are_connected:
                current_chain = self.get_available_chain_name()
            residue.set_chain(current_chain)
            previous_alpha_carbon = alpha_carbon

    def set_selection_chain_name(self, selection: 'Selection', chain_name: str):
        """Given an atom selection, set the chain for all these atoms.
        Note that the chain is changed in every whole residue, no
        matter if only one atom was selected.
        """
        # Get the chain with this name or create it if does not exist yet
        chain = self.find_or_create_chain(chain_name)
        # Get the selection residue indices
        selection_residue_indices = self.get_selection_residue_indices(selection)
        # Set the chain index of every residue to the new chain
        # WARNING:
        #   This may have to be done atom by atom but we forgot why so we change
        #   it so see what was the problem. Doing it atom by atom is not efficient
        #   and was causing a bug where residues with same number could change their name
        #   to that of the first residue found with that number.
        for residue_index in selection_residue_indices:
            # WARNING: Chain index has to be read every iteration since it may change. Do not save it
            residue = self.residues[residue_index]
            residue.set_chain_index(chain.index)

    def get_available_chain_name(self) -> str:
        """Get an available chain name.
        Find the first name in the A, B, ..., Z, AA, AB, ... sequence which is not yet used as a chain name.
        """
        current_chain_names = set(chain.name for chain in self.chains)
        index = 0
        while get_chain_name(index) in current_chain_names: index += 1
        return get_chain_name(index)

    def get_next_available_chain_name(self, anterior: str) -> str:
        """Get the next available chain name after the anterior in the A, B, ..., Z, AA, AB, ... sequence.
        If the anterior is not part of the sequence (e.g. a lower case letter) then the first available name is returned.

        Args:
            anterior (str): The last chain name used

        """
        current_chain_names = set(chain.name for chain in self.chains)
        anterior_index = get_chain_name_index(anterior)
        index = 0 if anterior_index is None else anterior_index + 1
        while get_chain_name(index) in current_chain_names: index += 1
        return get_chain_name(index)

    def check_suspicious_chains(self):
        """Warn if chains look wrongly assigned.
        This happens for instance when every lipid in a membrane has its own chain.
        Note that this is just a warning and the chains are not modified.
        """
        # Count chains with a single residue by residue name
        single_residue_chains_count = {}
        for chain in self.chains:
            if len(chain.residue_indices) != 1: continue
            residue_name = self.residues[chain.residue_indices[0]].name
            single_residue_chains_count[residue_name] = single_residue_chains_count.get(residue_name, 0) + 1
        for residue_name, count in single_residue_chains_count.items():
            if count < SUSPICIOUS_SINGLE_RESIDUE_CHAINS: continue
            warn(f'There are {count} chains made of a single {residue_name} residue. Chains may be wrongly assigned.')
        # Check the number of chains is not too high compared to the number of residues
        chains_per_residue = self.chain_count / self.residue_count
        if self.chain_count > len(AVAILABLE_CAPS) and chains_per_residue > SUSPICIOUS_CHAINS_PER_RESIDUE:
            warn(f'There are {self.chain_count} chains for {self.residue_count} residues. Chains may be wrongly assigned.')

    def find_chain(self, name: str) -> Optional['Chain']:
        """Get a chain by its name."""
        return next((c for c in self.chains if c.name == name), None)

    def find_or_create_chain(self, name: str) -> 'Chain':
        """Get a chain by its name or create it if not exists."""
        # Find if the letter belongs to an already existing chain
        chain = self.find_chain(name)
        if chain is not None: return chain
        # If the chain does not exist yet then create it
        new_chain = Chain(name)
        self.set_new_chain(new_chain)
        return new_chain

    def find_residue(self, chain_name: str, number: int, icode: str = '') -> Optional['Residue']:
        """Find a residue by its chain, number and insertion code."""
        # Get the corresponding chain
        target_chain = self.find_chain(chain_name)
        if not target_chain: return None
        # Find the residue in the target chain
        target_chain.find_residue(number, icode)

    def get_sequences(self, polymer_type: str | None = None) -> list[str]:
        """Get list of protein sequences in the structure."""
        sequences = []
        # Iterate structure chains
        for chain in self.chains:
            # If there is a polymer type filter then apply it here
            if polymer_type and chain.get_classification() != polymer_type: continue
            # Get the current chain sequence and add it to the list
            sequence = chain.get_sequence()
            sequences.append(sequence)
        return sequences

    def display_summary(self):
        """Get a summary of the structure."""
        print(f'Atoms: {self.atom_count}')
        print(f'Residues: {len(self.residues)}')
        print(f'Chains: {len(self.chains)}')
        for chain in self.chains:
            print(f'Chain {chain.name} ({len(chain.residue_indices)} residues)')
            print(' -> ' + chain.get_sequence())

    def check_repeated_chains(self, fix_chains: bool = False, display_summary: bool = False) -> bool:
        """There may be chains which are equal in the structure (i.e. same chain name).
        This means we have a duplicated/splitted chain.
        Repeated chains are usual and they are usually supported but with some problems.
        Also, repeated chains usually come with repeated residues, which means more problems (see explanation below).

        In the context of this structure class we may have 2 different problems with a different solution each:
          1. There is more than one chain with the same letter (repeated chain) -> rename the duplicated chains
          2. There is a chain with atom indices which are not consecutive (splitted chain) -> create new chains

        Rename repeated chains or create new chains if the fix_chains argument is True.

        Check splitted chains (a chains with non consecutive residues) and try to fix them if requested.
        Check repeated chains (two chains with the same name) and return True if there were any repeats.
        """
        # Order chains according to their names
        # Save also those chains which have a previous duplicate
        name_chains = {}
        repeated_chains = []
        for chain in self.chains:
            chain_name = chain.name
            current_name_chains = name_chains.get(chain_name, None)
            if not current_name_chains:
                name_chains[chain_name] = [chain]
            else:
                name_chains[chain_name].append(chain)
                repeated_chains.append(chain)
        # Display the summary of repeated chains if requested
        if display_summary:
            if len(repeated_chains) > 0:
                warn('There are repeated chains:')
                for chain_name, chains in name_chains.items():
                    chains_count = len(chains)
                    if chains_count > 1:
                        print(f'- Chain {chain_name} has {chains_count} repeats')
        # Rename repeated chains if requested
        if len(repeated_chains) > 0 and fix_chains:
            for repeated_chain in repeated_chains:
                repeated_chain.name = self.get_next_available_chain_name(repeated_chain.name)
        # Check if there are splitted chains
        # RUBEN: sacar esta parte ya que esta self.check_splitted_chains
        for chain in self.chains:
            residue_indices = sorted(chain.residue_indices)
            # Check if residue indices are consecutive
            if residue_indices[-1] - residue_indices[0] + 1 == len(residue_indices):
                continue
            warn(f'Splitted chain {chain.name}')
            # If indices are not consecutive then we must find ranges of consecutive residues and create new chains for them
            previous_residue_index = residue_indices[0]
            consecutive_residues = [previous_residue_index]
            overall_consecutive_residues = []
            for residue_index in residue_indices[1:]:
                # If next residue is consecutive
                if residue_index == previous_residue_index + 1:
                    consecutive_residues.append(residue_index)
                # If next residue is NOT consecutive
                else:
                    overall_consecutive_residues.append(consecutive_residues)
                    consecutive_residues = [residue_index]
                # Update the previous index
                previous_residue_index = residue_index
            # Add the last split
            overall_consecutive_residues.append(consecutive_residues)
            # Now create new chains and reasign residues
            # Skip the first set of consecutive residues since they will stay in the original chain
            for residues_indices in overall_consecutive_residues[1:]:
                chain_name = self.get_available_chain_name()
                residues_selection = self.select_residue_indices(residues_indices)
                self.set_selection_chain_name(residues_selection, chain_name)

        # Fix repeated chains if requested
        return len(repeated_chains) > 0

    def check_splitted_chains(self, fix_chains: bool = False, display_summary: bool = False) -> bool:
        """Check if non-consecutive atoms belong to the same chain.
        If so, separate pieces of non-consecuite atoms in different chains.
        Note that the new chains will be duplicated, so you will need to run check_repeated_chains after.

        Args:
            fix_chains (bool): If True then the splitted chains will be fixed.
            display_summary (bool): If True then a summary of the splitted chains will be displayed.

        Returns:
            bool:
                True if we encountered splitted chains and false otherwise.

        """
        splitted_fragments: list[tuple[str, list[int]]] = []
        # Keep track of already checked chains
        checked_chains = set()
        last_chain = None
        last_fragment_start = None
        for atom_index, atom in enumerate(self.atoms):
            # Get the chain name
            chain_name = atom.chain.name
            # Skip the atom if it belong to the previous chain
            if chain_name == last_chain: continue
            # If we were in a splitted fragment then end it here
            if last_fragment_start != None:
                new_fragment_indices = list(range(last_fragment_start, atom_index))
                new_fragment = (last_chain, new_fragment_indices)
                splitted_fragments.append(new_fragment)
                last_fragment_start = None
            # Check if the chain was already found
            if chain_name in checked_chains:
                # Start a new fragment
                last_fragment_start = atom_index
            # Update last chain
            last_chain = chain_name
            # Add the new chain to the set of already checked chains
            checked_chains.add(chain_name)

        # Make a summary of the splitted chains if requested
        if display_summary and len(splitted_fragments) > 0:
            warn(f'Found {len(splitted_fragments)} splitted fragments')
            affected_chains = sorted(list(set([fragment[0] for fragment in splitted_fragments])))
            print(f'  We are having splits in chains {", ".join(affected_chains)}')

        # Fix chains if requested
        if fix_chains:
            for chain_name, fragment_atom_indices in splitted_fragments:
                # Create a new chain
                new_chain = Chain(name=chain_name)
                self.set_new_chain(new_chain)
                # Ge the selection residue indices for the fragment
                fragment_selection = self.select_atom_indices(fragment_atom_indices)
                fragment_residue_indices = self.get_selection_residue_indices(fragment_selection)
                # Move atoms in the fragment to the new chain
                for residue_index in fragment_residue_indices:
                    residue = self.residues[residue_index]
                    residue.set_chain_index(new_chain.index)
        return len(splitted_fragments) > 0

    def get_parsed_chains(self, only_protein: bool = False) -> list:
        """Get each chain name and aminoacids sequence in a topology."""
        parsed_chains = []
        chains = self.chains
        for chain in chains:
            name = chain.name
            sequence = ''
            residue_indices = []
            for residue in chain.residues:
                # Check that residue is protein?
                letter = protein_residue_name_to_letter(residue.name)
                sequence += letter
                residue_indices.append(residue.index)
            # If all residues are 'X' then it means this is not a protein
            if only_protein and all(letter == 'X' for letter in sequence):
                continue
            sequence_object = {'name': name, 'sequence': sequence, 'residue_indices': residue_indices}
            parsed_chains.append(sequence_object)
        return parsed_chains

    def sort_residues(self):
        """Coherently sort residues according to the indices of the atoms they hold."""
        def by_first_atom_index(residue):
            """Get the first atom index of a residue, to sort residues by index."""
            return min(residue.atom_indices)
        # Sort residues according to their first atom index
        sorted_residues = sorted(self.residues, key=by_first_atom_index)
        # Iterate sorted residues letting them know their new index
        for r, residue in enumerate(sorted_residues):
            residue.index = r
        # Finally update the structure's residues list
        self.residues = sorted_residues

    def check_merged_residues(self, fix_residues: bool = False, display_summary: bool = False) -> bool:
        """There may be residues which contain unconnected (unbonded) atoms. They are not allowed.
        They may come from a wrong parsing and be indeed duplicated residues.

        Search for merged residues.
        Create new residues for every group of connected atoms if the fix_residues argument is True.
        Note that the new residues will be repeated, so you will need to run check_repeated_residues after.
        Return True if there were any merged residues.
        """
        # Get the list of merged residues we encounter
        merged_residues = []
        # Iterate residues
        for residue in self.residues:
            residue_selection = residue.get_selection()
            residue_fragments = list(self.find_fragments(residue_selection))
            if len(residue_fragments) <= 1: continue
            # If current residue has more than 1 fragment then it is a merged residue
            merged_residues.append(residue)
            if not fix_residues: continue
            # If the residue is to be fixed then let the first fragment as the current residue
            # Then create a new residue for every other fragment
            for extra_fragment in residue_fragments[1:]:
                # Set a new residue identical to the current one
                new_residue = Residue(residue.name, residue.number, residue.icode)
                self.set_new_residue(new_residue)
                # Add it to the same chain
                residue.chain.add_residue(new_residue)
                # Add atoms to it
                for atom_index in extra_fragment.atom_indices:
                    atom = self.atoms[atom_index]
                    new_residue.add_atom(atom)
            # Now that we have new resiudes, sort all residues to keep them coherent
            self.sort_residues()
        # Count how many merged residues we encountered
        merged_residues_count = len(merged_residues)
        # Log some details if the summary is requested
        if display_summary and merged_residues_count > 0:
            print(f'Found {merged_residues_count} merged residues')
            print(f' e.g. {merged_residues[0]}')
        # Return if we found merged residues
        return merged_residues_count > 0

    def check_repeated_residues(self, fix_residues: bool = False, display_summary: bool = False) -> bool:
        """There may be residues which are equal in the structure (i.e. same chain, number and icode).
        In case 2 residues in the structure are equal we must check distance between their atoms.
        If atoms are far it means they are different residues with the same notation (duplicated residues).
        If atoms are close it means they are indeed the same residue (splitted residue).

        Splitted residues are found in some pdbs and they are supported by some tools.
        These tools consider all atoms with the same 'record' as the same residue.
        However, there are other tools which would consider the splitted residue as two different residues.
        This causes inconsistency along different tools besides a long list of problems.
        The only possible is fix is changing the order of atoms in the topology.
        Note that this is a breaking change for associated trajectories, which must change the order of coordinates.
        However here we provide tools to fix associates trajectories as well.

        Duplicated residues are usual and they are usually supported but with some problems.
        For example, pytraj analysis outputs use to sort results by residues and each residue is tagged.
        If there are duplicated residues with the same tag it may be not possible to know which result belongs to each residue.
        Another example are NGL selections once in the web client.
        If you select residue ':A and 1' and there are multiple residues 1 in chain A all of them will be displayed.

        Check residues to search for duplicated and splitted residues.
        Renumerate repeated residues if the fix_residues argument is True.
        Return True if there were any repeats.
        """
        # Track if residues have to be changed or not
        modified = False
        # Group all residues in the structure according to their chain, number and icode
        grouped_residues = {}
        # Check repeated residues which are one after the other
        # Note that these residues MUST have a different name
        # Otherwise they would have not been considered different residues
        # For these rare cases we use icodes to solve the problem
        non_icoded_residues = []
        last_residue = None
        for residue in self.residues:
            # Check residue to be equal than the previous residue
            if residue == last_residue:
                non_icoded_residues.append(residue)
                last_residue = residue
                continue
            last_residue = residue
            # Add residue to the groups of repeated residues
            current_residue_repeats = grouped_residues.get(residue, None)
            if not current_residue_repeats:
                grouped_residues[residue] = [residue]
            else:
                current_residue_repeats.append(residue)
        # In case we have non icoded residues
        if len(non_icoded_residues) > 0:
            if display_summary:
                print(f'There are non-icoded residues ({len(non_icoded_residues)})')
            # Set new icodes for non icoded residues
            if fix_residues:
                print('    Non icoded residues will recieve an icode')
                for residue in non_icoded_residues:
                    repeated_residues_group = grouped_residues[residue]
                    current_icodes = [residue.icode for residue in repeated_residues_group if residue.icode]
                    next_icode = next((cap for cap in AVAILABLE_CAPS if cap not in current_icodes), None)
                    if not next_icode:
                        raise ValueError('There are no more icodes available')
                    # print('Setting icode ' + next_icode + ' to residue ' + str(residue))
                    residue.icode = next_icode
                modified = True
        # Grouped residues with more than 1 result are considered as repeated
        repeated_residues = [residues for residues in grouped_residues.values() if len(residues) > 1]
        if len(repeated_residues) == 0:
            return modified
        # In case we have repeated residues...
        if display_summary:
            warn(f'There are {len(repeated_residues)} different groups of repeated residues')
            print(f'    e.g. {repeated_residues[0][0]}')
            if len(repeated_residues) == 9999 or len(repeated_residues) == 10000:
                print('    Probably you have more residues than the PDB numeration limit (1-9999)')
        # Now for each repeated residue, find out which are splitted and which are duplicated
        covalent_bonds = self.bonds
        overall_splitted_residues = []
        overall_duplicated_residues = []
        for residues in repeated_residues:
            # Iterate over repeated residues and check if residues are covalently bonded
            # If any pair of residues are bonded add them both to the splitted residues list
            # At the end, all non-splitted residues will be considered duplicated residues
            # WARNING: Using a set here is not possible since repeated residues have the same hash
            # WARNING: Also comparing residues themselves is not advisable, so we use indices at this point
            splitted_residue_indices = set()
            for residue, other_residues in otherwise(residues):
                if residue.index in splitted_residue_indices:
                    continue
                # Get atom indices for all atoms connected to the current residue
                residue_bonds = sum([covalent_bonds[index] for index in residue.atom_indices], [])
                for other_residue in other_residues:
                    # Get all atom indices for each other residue and collate with the current residue bonds
                    if any(index in residue_bonds for index in other_residue.atom_indices):
                        splitted_residue_indices.add(residue.index)
                        splitted_residue_indices.add(other_residue.index)
            # Finally obtain the splitted residues from its indices
            splitted_residues = [self.residues[index] for index in splitted_residue_indices]
            # Repeated residues which are not splitted are thus duplicated
            duplicated_residues = [residue for residue in residues if residue.index not in splitted_residue_indices]
            # Update the overall lists
            if len(splitted_residues) > 0:
                overall_splitted_residues.append(splitted_residues)
            if len(duplicated_residues) > 0:
                overall_duplicated_residues.append(duplicated_residues)
        # In case we have splitted residues
        if len(overall_splitted_residues) > 0:
            if display_summary:
                print(f'    There are splitted residues ({len(overall_splitted_residues)})')
            # Fix splitted residues
            if fix_residues:
                print('        Splitted residues will be merged')

                def by_index(v):
                    """Get the index to sort atoms and residues by."""
                    return v._index
                # Merge splitted residues
                # WARNING: Merging residues without sorting atoms is possible, but this would be lost after exporting to pdb
                for splitted_residues in overall_splitted_residues:
                    # The first residue (i.e. the residue with the lower index) will be the one which remains
                    # It will absorb other residue atom indices
                    splitted_residues.sort(key=by_index)  # Residues are not sorted by default, this is mandatory
                    first_residue = splitted_residues[0]
                    other_residues = splitted_residues[1:]
                    for residue in other_residues:
                        for atom in residue.atoms:
                            atom.residue = first_residue
                print('        Atoms will be sorted to be together by residues')
                print('        NEVER FORGET: This will break any associated trajectory if coordinates are not sorted as well')
                # Sort atoms to group residue atoms together
                # Note that each atom index must be updated
                new_atom_indices = [index for residue in self.residues for index in residue.atom_indices]
                for i, new_atom_index in enumerate(new_atom_indices):
                    atom = self.atoms[new_atom_index]
                    atom._index = i
                self.atoms.sort(key=by_index)
                # Also residue 'atom_indices' must be updated
                for residue in self.residues:
                    residue._atom_indices = [new_atom_indices.index(atom_index) for atom_index in residue._atom_indices]
                # Bonds must be reset since atom indices have changes
                del self.bonds

                def trajectory_atom_sorter(
                    input_structure_file: 'File',
                    input_trajectory_file: 'File',
                    output_trajectory_file: 'File'
                ):
                    """Sort the atoms of a trajectory with the new atom indices.

                    This sorter must be returned
                    Include atom indices already so the user has to provide only the structure and trajectory filepaths
                    """
                    sort_trajectory_atoms(
                        input_structure_file,
                        input_trajectory_file,
                        output_trajectory_file,
                        new_atom_indices
                    )
                self.trajectory_atom_sorter = trajectory_atom_sorter
                self.new_atom_order = new_atom_indices
                modified = True
        # In case we have duplicated residues
        duplicated_residues_count = len(overall_duplicated_residues)
        if duplicated_residues_count > 0:
            if display_summary:
                warn(f'There are {duplicated_residues_count} different groups of duplicated residues')
                print(f'    e.g. {overall_duplicated_residues[0][0]}')
            # Renumerate duplicated residues if requested
            if fix_residues:
                # First of all, from each group of repeated residues, discard the first residue
                # The first residue will remain as it is and the rest will be renumerated
                # Join all residues to be renumerated in a single list
                residue_to_renumerate = []
                for residues in overall_duplicated_residues:
                    residue_to_renumerate += residues[1:]
                # Now group residues per chain since the renumeration is done by chains
                chain_residues = {}
                for residue in residue_to_renumerate:
                    chain = residue.chain
                    current_chain_residues = chain_residues.get(chain, None)
                    if current_chain_residues: current_chain_residues.append(residue)
                    else: chain_residues[chain] = [residue]
                # Iterate residue chain groups
                for chain, residues in chain_residues.items():
                    # Find the last residue number in the current chain
                    maximum_chain_number = max([residue.number for residue in chain.residues])
                    # Sort residues by index
                    residues.sort(key=lambda x: x.index, reverse=True)
                    for residue in residues:
                        # Set the number of the residue as the next available number
                        residue.number = maximum_chain_number + 1
                        # Update the maximum number
                        maximum_chain_number = residue.number
                modified = True
        return modified

    # DANI: No recuerdo los problemas que daba tener átomos repetidos
    def check_repeated_atoms(self, fix_atoms: bool = False, display_summary: bool = False) -> bool:
        """Check atoms to search for repeated atoms.
        Atoms with identical chain, residue and name are considered repeated atoms.

        Args:
            fix_atoms (bool): If True, rename repeated atoms.
            display_summary (bool): If True, display a summary of repeated atoms.

        Returns:
            bool: True if there were any repeated atoms, False otherwise.

        """
        # Set two trackers for display
        repeated_atoms_count = 0
        example = None
        for residue in self.residues:
            # Iterate over the residue atoms counting how many repeated names we have
            current_names = []
            for atom in residue.atoms:
                # We check if the atom name already exists. If not, go to the next atom
                name = atom.name
                if name not in current_names:
                    current_names.append(name)
                    continue
                # When atom is repeated
                repeated_atoms_count += 1
                # If the fix was not requested we stop here
                if not fix_atoms:
                    continue
                # We set the name of the atom as the element letter + the count of this element
                # If element is missing take the first character of the atom name
                initial = atom.element
                if not initial or initial == ' ':
                    initial = name[0]
                number = 1
                new_name = initial + str(number)
                while new_name in current_names:
                    number += 1
                    if number > 999:
                        raise ValueError('There are more than 999 atoms with the same name in the residue')
                    new_name = initial + str(number)
                # Save an example for the logs if there is none yet
                if not example:
                    example = f'{atom.name} renamed as {new_name} in residue {residue}'
                atom.name = new_name
                current_names.append(new_name)
        # Display the summary of repeated atoms if requested
        if display_summary:
            if repeated_atoms_count > 0:
                warn(f'There are repeated atoms ({repeated_atoms_count})')
                print(f'    e.g. {example}')
        return repeated_atoms_count > 0

    def is_missing_any_bonds(self) -> bool:
        """Check if any atom has missing bonds."""
        return any(bond == MISSING_BONDS for bond in self.bonds)

    def select_missing_any_bonds(self) -> 'Selection':
        """Select all atoms in the structure which are explicitly missing bonds."""
        return Selection([atom_index for atom_index, bonds in enumerate(self.bonds) if bonds == MISSING_BONDS])

    def check_incoherent_bonds(self, ua_selection: Optional['Selection'] = None) -> list[int]:
        """Check bonds to be incoherent i.e. check atoms not to have more or less
        bonds than expected according to their element.
        Atoms in the united atom selection may have their hydrogens absorbed, so they may have less bonds.
        Return the indices of atoms with incoherent bonds, so an empty list means bonds are fine.
        Only the first atom is detailed in the logs.
        """
        # Find out if there are hydrogens in the structure
        # It may happen that we encounter an structure without hydrogens
        has_hydrogen = next((True for atom in self.atoms if atom.element == 'H'), False)
        default_coherent_bonds = coherent_bonds_with_hydrogen if has_hydrogen else coherent_bonds_without_hydrogen
        # Note that a structure with united atoms may still have explicit hydrogens (e.g. water, polar hydrogens)
        # Thus the united atom limits are set per atom, no matter the rest of the structure
        ua_atom_indices = set(ua_selection.atom_indices) if ua_selection else set()
        incoherent_atom_indices = []
        # Check coherent bonds atom by atom
        for atom in self.atoms:
            # Do not check this atom bonds if this may be an ion
            # Most authors "force" dummy bonds in these atoms to make them stable
            if atom.element in SUPPORTED_ION_ELEMENTS: continue
            # Ignore dummy atoms as well
            if atom.element == DUMMY_ATOM_ELEMENT: continue
            # Ignore coarse grain atoms as well
            if atom.element == CG_ATOM_ELEMENT: continue
            # Get actual number of bonds in the current atom both with and without ion bonds
            # LORE: This was a problem since some ions are force-bonded but bonds are actually not real
            # LORE: When an ion is forced we may end up with hyrogens with 2 bonds or carbons with 5 bonds
            # LORE: When an ions is really bonded we can not discard it or we may end up with orphan carbons (e.g. ligands)
            min_nbonds = len(atom.get_bonds(skip_ions=True, skip_dummies=True))
            max_nbonds = len(atom.get_bonds(skip_ions=False, skip_dummies=True))
            # Get the accepted range of number of bonds for the current atom according to its element
            element = atom.element
            coherent_bonds = coherent_bonds_united_atom if atom.index in ua_atom_indices else default_coherent_bonds
            element_coherent_bonds = coherent_bonds.get(element, None)
            # If there are no specficiations for the current atom element then skip it
            if not element_coherent_bonds:
                continue
            # Get the range of accepted number of bonds
            min_allowed_bonds = element_coherent_bonds['min']
            max_allowed_bonds = element_coherent_bonds['max']
            # Check the actual number of bonds is insdie the accepted range
            if max_nbonds < min_allowed_bonds or min_nbonds > max_allowed_bonds:
                incoherent_atom_indices.append(atom.index)
                if len(incoherent_atom_indices) > 1: continue
                if min_nbonds == max_nbonds:
                    print(f' An atom with element {element} has {min_nbonds} bonds')
                else:
                    print(f' An atom with element {element} has between {min_nbonds} bonds (withou ions) and {max_nbonds} bonds (with ions)')
                if min_allowed_bonds == max_allowed_bonds:
                    plural_sufix = '' if min_allowed_bonds == 1 else 's'
                    print(f' It should have {min_allowed_bonds} bond{plural_sufix}')
                else:
                    print(f' It should have between {min_allowed_bonds} and {max_allowed_bonds} bonds')
                print(f' -> Atom {atom.label}')
                bond_label = ', '.join([self.atoms[atom].label for atom in atom.get_bonds(skip_ions=False)])
                print(f' -> Bonds {bond_label}')
        if len(incoherent_atom_indices) > 1:
            print(f' There are {len(incoherent_atom_indices)} atoms with incoherent bonds')
        return incoherent_atom_indices

    def find_covalent_bonds(self,
        selection: Optional['Selection'] = None,
        safe_elements: bool = True,
        ) -> list[list[int]]:
        """Get all atomic covalent (strong) bonds.
        Bonds are defined as a list of atom indices for each atom in the structure.
        Rely on VMD logic to do so.
        """
        # It is important to fix elements before trying to fix bonds, since elements have an impact on bonds
        # VMD logic to find bonds relies in the atom element to set the covalent bond distance cutoff
        if safe_elements: self.fix_atom_elements(show_warnings=False)
        # Generate a structure file to feed vmd
        # Atoms are selected by their index so chains do not matter
        auxiliar_vmd_filepath = get_auxiliar_vmd_filepath(self.get_vmd_format())
        self.generate_file(auxiliar_vmd_filepath, show_warnings=False, accept_limitations=True)
        # Get covalent bonds between both residue atoms
        covalent_bonds = get_covalent_bonds(auxiliar_vmd_filepath, selection)
        # For every atom in CG, replace its bonds with a class which will raise and error when read
        # Thus we make sure using these wrong bonds anywhere further will result in failure
        for atom_index in self.select_cg().atom_indices:
            covalent_bonds[atom_index] = MISSING_BONDS
        # Remove the auxiliar structure file
        os.remove(auxiliar_vmd_filepath)
        return covalent_bonds

    def copy_bonds(self) -> list[list[int]]:
        """Make a copy of the bonds list."""
        new_bonds = []
        for atom_bonds in self.bonds:
            # Missing bonds coming from CG atoms are forwarded
            if atom_bonds == MISSING_BONDS:
                new_bonds.append(MISSING_BONDS)
                continue
            # Copy also the inner lists to avoid further mutation of the original structure
            new_bonds.append([atom_index for atom_index in atom_bonds])
        return new_bonds

    def copy(self) -> 'Structure':
        """Make a copy of the current structure."""
        atom_copies = [atom.copy() for atom in self.atoms]
        residue_copies = [residue.copy() for residue in self.residues]
        chain_copies = [chain.copy() for chain in self.chains]
        structure_copy = Structure(atom_copies, residue_copies, chain_copies)
        structure_copy.bonds = self.copy_bonds()
        return structure_copy

    def get_rechained_structure(self, atom_chain_map: list) -> 'Structure':
        """Given a chain map, copy this structure but applying the new chain map."""
        # Make sure the atom chain map has the proper length
        if len(atom_chain_map) != self.atom_count:
            raise ValueError(f'Atom chain map has {len(atom_chain_map)} values while the structure has {self.atom_count} atoms')
        # Remake the structure atom by atom using the new chains
        rechained_atoms = []
        rechained_residues = []
        new_chains = []
        # Save new chains and residues also in dictionaries only to find them faster
        name_chains = {}
        label_residues = {}
        # Keep track of the last issued residue index
        residue_index = 0
        # Ierate atoms
        for atom_index, atom in enumerate(self.atoms):
            # Clone the atom
            new_atom = atom.clone()
            rechained_atoms.append(new_atom)
            # Get the corresponding new chain
            new_chain_name = atom_chain_map[atom_index]
            new_chain = name_chains.get(new_chain_name, None)
            # DANI: If we always check for an already existing chain there will never be repeated chains
            # DANI: However we may create chains with unconnected atoms silently (they were separated in the PDB)
            # DANI: For this reason we must only consider the last processed chain
            if new_chain and new_chain != new_chains[-1]:
                new_chain = None
            # If the parsed chain was not yet instantiated then do it now
            if not new_chain:
                new_chain = Chain(name=new_chain_name)
                new_chains.append(new_chain)
                name_chains[new_chain_name] = new_chain
            # Set the new rechained residue
            old_residue = atom.residue
            new_residue_label = (new_chain_name, old_residue.number, old_residue.icode)
            # DANI: If we always check for an already existing residue there will never be repeated residues
            # DANI: However we may create residues with unconnected atoms silently (they were separated in the PDB)
            # DANI: For this reason we must only consider the last processed residue
            new_residue = label_residues.get(new_residue_label, None)
            if new_residue and new_residue != rechained_residues[-1]:
                new_residue = None
            # If the parsed residue was not yet instantiated then do it now
            if not new_residue:
                # Instantiate the new parsed residue
                new_residue = old_residue.clone()
                rechained_residues.append(new_residue)
                label_residues[new_residue_label] = new_residue
                # Add current residue to the parsed chain
                new_chain.residue_indices.append(residue_index)
                residue_index += 1
            # Add the current atom index to the residue
            new_residue.atom_indices.append(atom_index)
        rechained_structure = Structure(rechained_atoms, rechained_residues, new_chains)
        rechained_structure.bonds = self.copy_bonds()
        return rechained_structure

    # DANI: No lo he testeado en profundidad
    def merge(self, other: 'Structure') -> 'Structure':
        """Merge current structure with another structure."""
        # Copy self atoms, residues and chains
        self_atom_copies = [atom.copy() for atom in self.atoms]
        self_residue_copies = [residue.copy() for residue in self.residues]
        self_chain_copies = [chain.copy() for chain in self.chains]
        # Copy other atoms, residues and chains
        other_atom_copies = [atom.copy() for atom in other.atoms]
        other_residue_copies = [residue.copy() for residue in other.residues]
        other_chain_copies = [chain.copy() for chain in other.chains]
        # Adapt indices in other atoms, residues and chains
        atom_index_offset = len(self_atom_copies)
        residue_index_offset = len(self_residue_copies)
        chain_index_offset = len(self_chain_copies)
        for atom in other_atom_copies:
            atom._index += atom_index_offset
            atom._residue_index += residue_index_offset
        for residue in other_residue_copies:
            residue._index += residue_index_offset
            residue._atom_indices = [i + atom_index_offset for i in residue._atom_indices]
            residue._chain_index += chain_index_offset
        for chain in other_chain_copies:
            chain._index += chain_index_offset
            chain._residue_indices = [i + residue_index_offset for i in chain._residue_indices]
        # Merge self with other atoms, residues and chains and build the new structure
        merged_atoms = self_atom_copies + other_atom_copies
        merged_residues = self_residue_copies + other_residue_copies
        merged_chains = self_chain_copies + other_chain_copies
        # DANI: Faltan los bonds
        return Structure(merged_atoms, merged_residues, merged_chains)

    def find_rings(self, max_ring_size: int, selection: Optional[Selection] = None) -> list[list[Atom]]:
        """Find rings with a maximum specific size or less in the structure and yield them as they are found."""
        # Make sure the selection does not include regions without bonds
        if selection & self.select_missing_bonds():
            raise RuntimeError('The find rings logic can not be used when we are missing bonds')

    def get_selection_outer_bonds(self, selection: Selection) -> list[int]:
        """Given an atom selection, get all bonds between these atoms and any other atom in the structure.
        Note that inner bonds between atoms in the selection are discarded.
        """
        # Get bonds from all atoms in the selection
        bonds = set()
        for atom_index in selection.atom_indices:
            atom_bonds = set(self.bonds[atom_index])
            bonds = bonds.union(atom_bonds)
        # Discard selection atoms from the bonds list to discard inner bonds
        bonds -= set(selection.atom_indices)
        return list(bonds)

    # Set the type of PTM according to the classification of the bonded residue
    ptm_options = {
        'protein': ValueError('A PTM residue must never be protein'),
        'dna': 'DNA linkage',  # DANI: Esto es posible aunque muy raro y no se como se llama
        'rna': 'RNA linkage',  # DANI: Esto es posible aunque muy raro y no se como se llama
        'carbohydrate': 'Glycosilation',
        'fatty': 'Lipidation',
        'steroid': 'Steroid linkage',  # DANI: Esto es posible aunque muy raro y no se como se llama
        'ion': Warning('Ion is covalently bonded to protein'),  # DANI: esto no es "correcto" pero si habitual
        'solvent': Warning('Solvent is covalently bonded to protein'),  # DANI: probablemente sea un error
        'acetyl': 'Acetylation',  # Typical N-capping terminals
        'amide': 'Amidation',     # Typical C-capping terminals
        'other': Warning('Unknow type of PTM'),  # Something not supported
    }

    def find_ptms(self) -> Generator[dict, None, None]:
        """Find Post Translational Modifications (PTM) in the structure."""
        # Find bonds between protein and non-protein atoms
        # First get all protein atoms with bonds
        protein_selection = self.select_protein() - self.select_missing_bonds()
        if not protein_selection: return
        protein_atom_indices = set(protein_selection.atom_indices)  # This is used later
        protein_outer_bonds = set(self.get_selection_outer_bonds(protein_selection))
        non_protein_selection = self.invert_selection(protein_selection)
        if not non_protein_selection: return
        non_protein_atom_indices = set(non_protein_selection.atom_indices)
        non_protein_atom_indices_bonded_to_protein = protein_outer_bonds.intersection(non_protein_atom_indices)
        # Get each residue bonded to the protein and based on its 'classification' set the name of the PTM
        for atom_index in non_protein_atom_indices_bonded_to_protein:
            atom = self.atoms[atom_index]
            residue = atom.residue
            residue_classification = residue.get_classification()
            ptm_classification = self.ptm_options[residue_classification]
            # If we found something impossible then raise the error
            if type(ptm_classification) == ValueError:
                print(f'Problematic residue: {residue}')
                raise ptm_classification
            # If we do not know what it is then do tag it as a PTM but print a warning
            if type(ptm_classification) == Warning:
                warn(f'{ptm_classification} -> {residue}')
                continue
            # At this point we have found a valid PTM
            # Find the protein residue linked to this PTM
            atom_bonds = self.bonds[atom_index]
            protein_bond = next((bond for bond in atom_bonds if bond in protein_atom_indices), None)
            if protein_bond == None:
                raise ValueError('There must be at least one protein bond to the current atom')
            protein_residue_index = self.atoms[protein_bond].residue_index
            # Set the PTM
            yield {'name': ptm_classification, 'residue_index': protein_residue_index}

    def has_cg(self) -> bool:
        """Ask if the structure has at least one coarse grain atom/residue."""
        return any(atom.element == CG_ATOM_ELEMENT for atom in self.atoms)

    def force_classifications(self, classifications: dict[str, 'Selection']):
        """Apply a set of forced residue classifications."""
        for classification, selection in classifications.items():
            selection_residues = self.get_selection_residues(selection)
            for residue in selection_residues:
                residue._classification = classification


# =========================
#     Related functions
# =========================

def calculate_distance(atom_1: Atom, atom_2: Atom) -> float:
    """Calculate the distance between two atoms."""
    squared_distances_sum = 0
    for i in {'x': 0, 'y': 1, 'z': 2}.values():
        squared_distances_sum += (atom_1.coords[i] - atom_2.coords[i])**2
    return math.sqrt(squared_distances_sum)


def calculate_angle(atom_1: Atom, atom_2: Atom, atom_3: Atom) -> float:
    """Calculate the angle between 3 atoms."""
    # From: https://stackoverflow.com/questions/35176451/python-code-to-calculate-angle-between-three-point-using-their-3d-coordinates
    # Get coordinates in numpy arrays, which allows to easily calculate the difference
    a = np.array(atom_1.coords)
    b = np.array(atom_2.coords)
    c = np.array(atom_3.coords)
    # Set the two vectors which make the angle
    ba = a - b
    bc = c - b
    # Calculate the angle between these 2 vectors
    cosine_angle = np.dot(ba, bc) / (np.linalg.norm(ba) * np.linalg.norm(bc))
    angle = np.arccos(cosine_angle)
    return np.degrees(angle)


def calculate_torsion(atom_1: Atom, atom_2: Atom, atom_3: Atom, atom_4: Atom) -> float:
    """Calculate the torsion between 4 atoms."""
    # From: https://stackoverflow.com/questions/20305272/dihedral-torsion-angle-from-four-points-in-cartesian-coordinates-in-python
    p0 = np.array(atom_1.coords)
    p1 = np.array(atom_2.coords)
    p2 = np.array(atom_3.coords)
    p3 = np.array(atom_4.coords)
    # Get some vectors
    b0 = -1.0*(p1 - p0)
    b1 = p2 - p1
    b2 = p3 - p2
    # normalize b1 so that it does not influence magnitude of vector
    # rejections that come next
    b1 /= np.linalg.norm(b1)
    # vector rejections
    # v = projection of b0 onto plane perpendicular to b1
    #   = b0 minus component that aligns with b1
    # w = projection of b2 onto plane perpendicular to b1
    #   = b2 minus component that aligns with b1
    v = b0 - np.dot(b0, b1)*b1
    w = b2 - np.dot(b2, b1)*b1
    # angle between v and w in a plane is the torsion angle
    # v and w may not be normalized but that's fine since tan is y/x
    x = np.dot(v, w)
    y = np.dot(np.cross(b1, v), w)
    return float(np.degrees(np.arctan2(y, x)))

# =========================
#    Auxiliar functions
# =========================


def get_chain_name(index: int) -> str:
    """Get the chain name in a given position of the PDB style sequence: A, B, ..., Z, AA, AB, ..., ZZ, AAA, ..."""
    name = ''
    index += 1
    while index > 0:
        index, remainder = divmod(index - 1, len(AVAILABLE_CAPS))
        name = AVAILABLE_CAPS[remainder] + name
    return name


def get_chain_name_index(name: str) -> Optional[int]:
    """Get the position of a chain name in the PDB style sequence: A, B, ..., Z, AA, AB, ...
    Return None if the name is not part of the sequence (e.g. lower case letters or numbers).
    """
    if not name or not all(character in AVAILABLE_CAPS for character in name): return None
    index = 0
    for character in name:
        index = index * len(AVAILABLE_CAPS) + AVAILABLE_CAPS.index(character) + 1
    return index - 1


def get_next_letter(letter: str) -> Optional[str]:
    """Set a function to get the next letter from an input letter in alphabetic order."""
    if not letter: return 'A'
    if letter == 'z' or letter == 'Z': return None
    next_letter = chr(ord(letter) + 1)
    return next_letter


def get_nucleic_classification_by_names(residue_names: set[str]) -> str:
    """Get 'dna' or 'rna' if the residue names include only DNA or only RNA names, and 'nucleic' otherwise."""
    has_dna = any(name in DNA_RESIDUE_NAME_LETTERS for name in residue_names)
    has_rna = any(name in RNA_RESIDUE_NAME_LETTERS for name in residue_names)
    if has_dna == has_rna: return 'nucleic'
    return 'dna' if has_dna else 'rna'


def first_cap_only(name: str) -> str:
    """Given a string with 1 or 2 characters, return a new string with
    the first letter cap and the second letter not cap (if any).
    """
    if len(name) == 1:
        return name.upper()
    first_character = name[0].upper()
    second_character = name[1].lower()
    return first_character + second_character


lower_numbers = {
    '0': '₀',
    '1': '₁',
    '2': '₂',
    '3': '₃',
    '4': '₄',
    '5': '₅',
    '6': '₆',
    '7': '₇',
    '8': '₈',
    '9': '₉',
}


def get_lower_numbers(numbers_text: str) -> str:
    """Convert numbers to lower text characters (chr 8020-8029)."""
    return ''.join([lower_numbers[c] for c in numbers_text])


def is_residue_number_placeholder(residue_number: str) -> bool:
    """Check if a PDB residue number is a placeholder with no numerical meaning (e.g. '****').
    VMD writes this placeholder for every residue number which overflows the 4 PDB characters.
    """
    return residue_number.strip() != '' and not any(character.isalnum() for character in residue_number)


def has_hexadecimal_letters(residue_number: str) -> bool:
    """Check if a PDB residue number includes hexadecimal letters (a-f, A-F)."""
    return any(character in hexadecimal_letters for character in residue_number)


def parse_hybrid_residue_numbers(residue_numbers: list[str]) -> tuple[list[int], bool]:
    """Parse the PDB residue numbers of one chain, in the order of the PDB, when they are written in decimal
    up to 9999 and in hexadecimal from 10000 ('2710') on, as VMD and generate_pdb write them.
    A number with hexadecimal letters (e.g. '271a') is hexadecimal.
    A number without them (e.g. '2719') is decimal, unless read in hexadecimal it is 10000 or more and:
      - it follows a hexadecimal number, within HEXADECIMAL_RUN_MAX_GAP after it (e.g. '271f' -> '2720');
      - it precedes a hexadecimal number, within HEXADECIMAL_RUN_MAX_GAP before it (e.g. '2719' -> '271a'),
        which covers chains starting above 9999 and gaps in the numeration;
      - it is '2710' right after 9999 (e.g. a chain of 10005 residues, with no letters in its numbers).
    A placeholder with no numerical meaning (e.g. '-') follows the previous residue, as when the numeration is ignored.
    Return the numbers and whether any of them is hexadecimal.
    """
    texts = [residue_number.strip() for residue_number in residue_numbers]
    is_placeholder = [is_residue_number_placeholder(text) for text in texts]
    is_hexadecimal = [has_hexadecimal_letters(text) for text in texts]
    numbers = [None if placeholder else int(text, 16 if hexadecimal else 10)
        for text, placeholder, hexadecimal in zip(texts, is_placeholder, is_hexadecimal)]

    def in_run(lower: int, upper: int) -> bool:
        return lower < upper <= lower + HEXADECIMAL_RUN_MAX_GAP

    def hexadecimal_value(index: int) -> Optional[int]:
        """Value of a number without hexadecimal letters read in hexadecimal, if it is high enough to be one."""
        if is_placeholder[index]: return None
        value = int(texts[index], 16)
        return value if value >= FIRST_HEXADECIMAL_RESIDUE_NUMBER else None

    # Forwards: continue hexadecimal runs, and start them where the numeration goes from 9999 to '2710'
    for index in range(1, len(texts)):
        if is_hexadecimal[index]: continue
        value = hexadecimal_value(index)
        if value is None: continue
        previous = numbers[index - 1]
        if (is_hexadecimal[index - 1] and in_run(previous, value)) or \
            (previous == FIRST_HEXADECIMAL_RESIDUE_NUMBER - 1 and value == FIRST_HEXADECIMAL_RESIDUE_NUMBER):
            is_hexadecimal[index] = True
            numbers[index] = value
    # Backwards: extend hexadecimal runs to the numbers without letters just before them
    for index in range(len(texts) - 2, -1, -1):
        if is_hexadecimal[index] or not is_hexadecimal[index + 1]: continue
        value = hexadecimal_value(index)
        if value is not None and in_run(value, numbers[index + 1]):
            is_hexadecimal[index] = True
            numbers[index] = value
    # Number placeholders after the previous residue
    for index, placeholder in enumerate(is_placeholder):
        if placeholder: numbers[index] = numbers[index - 1] + 1 if index > 0 else 1
    return numbers, any(is_hexadecimal)


def filter_pdb_model(pdb_content: str, model: int) -> str:
    """Set a function to filter lines in PDB content for a specific model.
    If the model is -1 then simply return the first model we find.
    """
    # If there are no multiple models then return the whole PDB content
    model_header_regex = r'^MODEL\s*([0-9]*)\s*$'
    # Keep track of the models found, for the logs
    found_models = set()
    # If a model was passed then it means we must filter the PDB content
    filtered_pdb_content = ''
    # Search PDB lines until we find our model's header
    pdb_lines = iter(pdb_content.split('\n'))
    for line in pdb_lines:
        # Skip any line which is not a model line
        model_line = re.match(model_header_regex, line)
        if not model_line: continue
        # If the model is not the model we aim for then skip, but record the number for the logs
        model_number = int(model_line[1])
        found_models.add(model_number)
        if model_number != model and model != -1:
            continue
        # If we just found the header
        filtered_pdb_content = line
        break
    # If there are no models then return the whole PDB content
    if len(found_models) == 0:
        return pdb_content
    # If we did not find the header then stop here
    if not filtered_pdb_content:
        raise RuntimeError(f'Could not find model "{model}" header. '
            f'Available models: {", ".join(found_models)}')
    # Add every line to the filtered content until we find the tail
    model_footer_regex = r'^ENDMDL'
    for line in pdb_lines:
        filtered_pdb_content += '\n' + line
        if re.match(model_footer_regex, line): return filtered_pdb_content
    # If we did not find the footer then stop here
    raise RuntimeError(f'Could not find model "{model}" footer')


def mmcif_value(value: str) -> str:
    """Format a value to be written in a mmCIF file.
    Empty values are written as missing and values with quotes or spaces are quoted.
    """
    if not value: return MMCIF_MISSING_VALUE
    if "'" in value: return f'"{value}"'
    if ' ' in value or '"' in value: return f"'{value}'"
    return value


def get_mmcif_atom_field_indices(mmcif_content: str) -> dict[str, int]:
    """Get the position of every atom field in the atom lines of mmCIF content.
    Fields are listed in the header of the atom table (e.g. '_atom_site.Cartn_x').
    """
    field_indices = {}
    for line in mmcif_content.split('\n'):
        if line.startswith(MMCIF_ATOM_FIELD_PREFIX):
            field_name = line.split()[0][len(MMCIF_ATOM_FIELD_PREFIX):]
            field_indices[field_name] = len(field_indices)
        # Fields are all together so we are done once we find something else after them
        elif len(field_indices) > 0: break
    if len(field_indices) == 0:
        raise RuntimeError('No atom table found. Is this mmCIF empty?')
    return field_indices


def filter_mmcif_model(mmcif_content: str, model: int, field_indices: dict[str, int]) -> str:
    """Set a function to filter lines in mmCIF content for a specific model.
    If the model is -1 then simply return the first model we find.
    If there is no model field then all atoms are considered to belong to model 1.
    """
    field_count = len(field_indices)
    atom_number_index = field_indices['id']
    model_index = field_indices.get('pdbx_PDB_model_num', None)

    def is_atom_line(values: list[str]) -> bool:
        """Check if a line has atom data."""
        if len(values) != field_count or values[0] not in MMCIF_ATOM_HEADERS: return False
        # WARNING: The atom header is not safe enought
        # Some other header data are free texts which may include these words
        # To make it a bit safer we check that the atom number is present as well, although we don't need it
        return values[atom_number_index].isnumeric()

    def get_model_number(values: list[str]) -> int:
        """Get the model number of an atom line."""
        if model_index is None: return 1
        # In a few rare cases the model may be '?' (e.g. 1DOW, 1DQJ)
        model_string = values[model_index]
        if model_string == MMCIF_MISSING_VALUE:
            raise RuntimeError('Missing model number in mmCIF')
        return int(model_string)
    # Keep track of the models found, for the logs
    found_models = set()
    # If a model was passed then it means we must filter the content
    filtered_content = ''
    # Iterate the content line by line
    lines = iter(mmcif_content.split('\n'))
    for line in lines:
        # Values are separated by spaces
        values = line.split()
        # If this is not atom line then skip it
        if not is_atom_line(values): continue
        model_number = get_model_number(values)
        found_models.add(str(model_number))
        # If the model is -1 then the model is the frist encountered model
        if model == -1: model = model_number
        # If the model number does not match then skip it
        if model != model_number: continue
        # If we just found the first line of our model then start mining the content
        filtered_content = line
        break
    # If there are no models then something is very wrong
    # In mmCIF the model is stated in every atom line, so it means there are no atom lines
    if len(found_models) == 0:
        raise RuntimeError('No models found. Is this mmCIF empty?')
    # If we did not find any line belonging to the requested model then stop here
    if not filtered_content:
        raise RuntimeError(f'Could not find model "{model}" atoms. '
            f'Available models: {", ".join(found_models)}')
    # Add every line to the filtered content until we find an atom which belongs to a different model
    for line in lines:
        # Values are separated by spaces
        values = line.split()
        # If this is not atom line then we are done
        if not is_atom_line(values): break
        # If the model has changed then we are done
        if get_model_number(values) != model: break
        # If we are still in the same model then keep adding the content
        filtered_content += '\n' + line
    # Return the mined content
    return filtered_content
