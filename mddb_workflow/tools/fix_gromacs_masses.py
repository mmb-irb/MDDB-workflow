from mddb_workflow.utils.auxiliar import get_auxiliar_filepath
from mddb_workflow.utils.constants import GROMACS_MASSES_FILENAME, GROMACS_CUSTOM_MASSES_FILEPATH
from mddb_workflow.utils.constants import GLOBALS
from mddb_workflow.utils.file import File
from typing import TYPE_CHECKING
if TYPE_CHECKING:
    from mddb_workflow.utils.structures import Structure
    from mddb_workflow.utils.selections import Selection


# Replace the default GROMACS masses file (atommass.dat) by our custom masses file
# This file includes relevant atoms also in all caps letters
# e.g. Zn and ZN
# This way we avoid GROMACS not finding atoms because names are in caps

# LORE: This was done with a symlink before
# In the GROMACS data directory from the conda enviornment we created a relative symlink to the workflow atommass.dat
# This worked fine until we had a very specific issue with a cluster (gpucluster at IRB Barcelona)
# In this cluster there was two different paths to reach the home directory: /home/username and /orozco/homes/username
# The python __file__ values were using the /orozco/homes/username root despite we were calling it from /home/username
# Thus relative paths were all passing through the root and the different number of jumps was breaking the paths
# I spent half a day trying to get __file__ values using the /home/username root and I did not succeed
# Then we decided to just write the masses file in the conda enviornment every time

# LORE: This was done by modifying the conda enviornment before
# However this lead to problems when containerizing the environment
# In one hand, there was no CONDA_PREFIX environmental variable
# But the real problem was that writting in the enviornment was not allowed
# Otherwise the container could not be shared between different user in a cluster

def fix_gromacs_masses():
    """Make a copy of our custom masses file wherever GROMACS is to be run."""
    # Get the path where we must have the fixed masses
    # Note that this path may change further
    working_directory = GLOBALS["working_directory"]
    # If masses were already fixed in this directory then don't do it again
    if working_directory in GLOBALS['updated_gromacs_masses']: return

    # Set the source file
    # WARNING: Note that this must be done here, not outside the function
    # Otherwise a workflow called with a '-dir' parameter would have a wrong relative path
    source_custom_masses_file = File(GROMACS_CUSTOM_MASSES_FILEPATH)

    # Set the path to a local copy of the workflow custom masses file
    # LORE:
    # According to Justin Lemkul:
    # "All GROMACS programs will read relevant database files from the working directory
    # before referencing them from $GMXLIB."
    # However we can not write the file in the local directory where the workflow is run
    # We may have no write permissions in the current directory
    # Note that the workflow may include a --dir argument
    # To solve this, we change the GMXLIB environmental variable later
    local_custom_masses_filepath = get_auxiliar_filepath(GROMACS_MASSES_FILENAME)
    local_custom_masses_file = File(local_custom_masses_filepath)

    # This was a symlink before
    # Make sure any reamining symlinks are removed
    if local_custom_masses_file.is_symlink(): local_custom_masses_file.remove()

    # Copy the reference masses
    # Overwrite the previous masses file since it may be outdated
    source_custom_masses_file.copy_to(local_custom_masses_file)

    # Set the masses as updated
    GLOBALS['updated_gromacs_masses'].add(working_directory)


# Set the symbol in the atommass file representing 'any residue name'
ANY_RESIDUE_NAME = '???'
# Set a header for MWF extended masses
MWF_HEADER = '; MWF extension\n'


def extend_gromacs_masses(new_masses: set[tuple]):
    """Extend masses in the gromacs file.

    New masses is a list of tuples with 3 values: residue name (optional), atom name, mass
    The function is smart enough to not repeat values
    """
    # Get the local custom masses file
    local_custom_masses_filepath = get_auxiliar_filepath(GROMACS_MASSES_FILENAME)
    local_custom_masses_file = File(local_custom_masses_filepath)
    # If the file does not exist yet then create it
    fix_gromacs_masses()

    # Read masses already listed in the file
    already_modified = False
    current_masses = {}
    with open(local_custom_masses_file.path, 'r') as file:
        for line in file.readlines():
            if line == MWF_HEADER: already_modified = True
            # Skip comment lines
            if line[0] == ';': continue
            # Skip empty lines
            if line == '\n': continue
            # Mine the mass
            residue_name, atom_name, mass = line.split()
            if residue_name == ANY_RESIDUE_NAME:
                residue_name = None
            current_masses[(residue_name, atom_name)] = mass

    # Add the new masses
    with open(local_custom_masses_file.path, 'a') as file:
        # Add a header for our own masses
        # DANI: Si alguien más modifica el atommass.dat esta sección se mezclará
        if not already_modified: file.write('; MWF extension\n')
        # Iterate new masses
        for new_mass in new_masses:
            # Get the new mass values
            residue_name, atom_name, mass = new_mass
            if not residue_name: residue_name = None
            # If we already have a mass value for this residue/atom combination then skip it
            atom_config = (residue_name, atom_name)
            if atom_config in current_masses: continue
            # Add the new mass
            if residue_name is None: residue_name = ANY_RESIDUE_NAME
            file.write(f'{residue_name} {atom_name} {mass}\n')


def add_fake_gromacs_masses(structure: 'Structure', selection: 'Selection', mass: float, verbose: bool = False):
    """Add a fake mass for every residue and atom name in a selection.

    This is meant for atoms which are not real atoms, so gromacs can not guess their masses (e.g. coarse grain beads, dummy atoms)
    """
    if not selection: return
    fake_masses = set()
    for atom_index in selection.atom_indices:
        atom = structure.atoms[atom_index]
        fake_masses.add((atom.residue.name, atom.name, mass))
    if verbose: print(f' {len(fake_masses)} residue and atom names may be added to the gromacs masses file with mass = {mass}')
    extend_gromacs_masses(fake_masses)
