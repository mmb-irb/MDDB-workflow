import pytraj as pt

from json import load

from mddb_workflow.utils.auxiliar import MISSING_TOPOLOGY, is_standard_topology, MISSING_CHARGES, load_json
from mddb_workflow.utils.constants import RAW_CHARGES_FILENAME
from mddb_workflow.utils.gmx_spells import get_tpr_charges as get_tpr_charges_gromacs
from mddb_workflow.utils.type_hints import *

from MDAnalysis.topology.TPRParser import TPRParser
from MDAnalysis.topology.TOPParser import TOPParser


def get_charges(topology_file: Union['File', Exception],
    resorted_charges_file: Optional['File'] = None) -> list[float]:
    """Extract charges from a source file.

    Returns:
    list[float]: A list of atomic charges if extraction is successful,
                 otherwise None if the file does not exist.

    """
    # If we have a resorted file then use it
    # Note that this is very excepcional
    if resorted_charges_file and resorted_charges_file.exists:
        print(' Using resorted atom charges')
        return load_json(resorted_charges_file.path)
    # If there is no topology at all
    if topology_file == MISSING_TOPOLOGY or not topology_file.exists:
        print(' No charges source file available')
        return MISSING_CHARGES
    print(f' Charges in the "{topology_file.path}" file will be used')
    charges = None
    # If we have the standard topology then get charges from it
    if is_standard_topology(topology_file):
        with open(topology_file.path, 'r') as file:
            standard_topology = load(file)
            charges = standard_topology['atom_charges']
    # In some ocasions, charges may come inside a raw charges file
    elif topology_file.filename == RAW_CHARGES_FILENAME:
        charges = get_raw_charges(topology_file.path)
    # In some ocasions, charges may come inside a topology which can be parsed through pytraj
    elif topology_file.is_pytraj_supported():
        charges = get_topology_charges(topology_file.path)
        # DANI: De momento ya no generaré más charges.txt ahora que las cargas estan en la topologia json
        # generate_raw_energies_file(charges)
    elif topology_file.format == 'tpr':
        charges = get_tpr_charges(topology_file.path)
    else:
        raise ValueError(f'Charges source file ({topology_file.path}) is in a non supported format')
    return charges


def get_topology_charges(topology_filename: str) -> list:
    """Extract the charges of a topology which includes charges and return them in a list.

    Use different tools, since ones may fail where others success
    Note that this not a matter of the format only, but also of the format version
    There are different versions of .top files, for instance
    """
    try:
        topology_charges = get_topology_charges_pytraj(topology_filename)
    except Exception as err:
        print(err)
        print('The canonical charges mining (pytraj) failed. Retrying with alternative mining (mdanalysis)')
        topology_charges = get_topology_charges_mdanalysis(topology_filename)
    return topology_charges


def get_topology_charges_pytraj(topology_filename: str) -> list:
    """Get topology charges using pytraj.

    Supported formats (tested): prmtop, top, psf (standard psf, not from DESRES)
    Supported formats (not tested): mol2, cif, sdf
    Non supported formats: mae, tpr, pdb (has no charges)
    """
    topology = pt.load_topology(filename=topology_filename)
    # WARNING: We must convert this numpy ndarray to a normal list
    # Otherwise the search by index is extremly ineficient
    topology_charges = list(topology.charge)
    return topology_charges


def get_topology_charges_mdanalysis(topology_filename: str) -> list:
    """Get topology charges using mdanalysis."""
    parser = TOPParser(topology_filename)
    topology = parser.parse()
    charges = list(topology.charges.values)
    return charges


def generate_raw_energies_file(charges: list, filename: str = RAW_CHARGES_FILENAME):
    """Write the raw charges file from a list of charges."""
    with open(filename, 'w') as file:
        for charge in charges:
            file.write("{:.6f}".format(charge) + '\n')


def get_raw_charges(topology_filename: str) -> list:
    """Extract the charges listed in a raw file and return them in a list."""
    charges = []
    with open(topology_filename, 'r') as file:
        lines = file.readlines()
        for line in lines:
            charges.append(float(line))
    return charges


def get_tpr_charges(topology_filename: str) -> list:
    """Extract the charges of a tpr file in a list.

    Try 2 different methods and 1 of them should work
    """
    try:
        charges = get_tpr_charges_mdanalysis(topology_filename)
    except Exception as err:
        print(f' MDAnalysis failed to extract charges: {err}. Using manual extraction...')
        charges = get_tpr_charges_gromacs(topology_filename)
    return charges


def get_tpr_charges_mdanalysis(topology_filename: str) -> list:
    """Get tpr charges using mdanalysis.

    This works for the old tpr format (tested in 112)
    """
    parser = TPRParser(topology_filename)
    topology = parser.parse()
    charges = [float(charge) for charge in topology.charges.values]
    return charges
