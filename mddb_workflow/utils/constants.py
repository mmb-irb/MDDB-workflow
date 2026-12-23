from os import environ
from pathlib import Path
from shutil import which

# CONSTANTS ---------------------------------------------------------------------------

# Set a custom globals dict
# This way we can edit the value of a constant on runtime
GLOBALS = {
    # Set if symlinks are allowed
    'no_symlinks': False,
    # Set if colors are disabled for logging
    'no_colors': False,
    # Keep a set with the paths of every directory where we already fixed gromacs masses
    'updated_gromacs_masses': set(),
    # Set if we are to skip the SSL authentication when requesting the API
    'no_ssl': False,
    # Keep the working directory
    'working_directory': '.',

}

# Set the possible gromacs calls tried to find the gromacs executable in case it is not froced by the user
GROMACS_EXECUTABLE_COMMON_NAMES = ['gmx_mddb', 'gmx', 'gmx_mpi']
# Set the name of the environmental variable which is read by the workflow to know the gromacs path
GROMACS_ENV = 'MWF_GMX'
# Set the gromacs executable path
# This may be forced by the user thorugh an enviornment variable
GROMACS_EXECUTABLE = environ.get(GROMACS_ENV, None)
# Otherwise we try with the known common gromacs executable names until we find an existing one
if not GROMACS_EXECUTABLE:
    for common_name in GROMACS_EXECUTABLE_COMMON_NAMES:
        if which(common_name):
            GROMACS_EXECUTABLE = common_name
            break
# If we do not find it then complain
if not GROMACS_EXECUTABLE:
    raise RuntimeError(f'Cannot find gromacs. Is gromacs installed? Set the env variable {GROMACS_ENV} as the gromacs executable path')

# List typical text editor and their commands
TEXT_EDITORS = {
    'VIM': 'vim',
    'GNU nano': 'nano',
    'GNOME text editor': 'gedit',
    'VScode': 'code',
}
# Keep only those editor which are already installed
AVAILABLE_TEXT_EDITORS = {name: command for name, command in TEXT_EDITORS.items() if which(command)}

# Set dates format
DATE_STYLE = '%d-%m-%Y %H:%M:%S'

# Database
DEFAULT_API_URL = 'https://irb-dev.mddbr.eu/api/'

# Selections
# Set a standard selection for protein and nucleic acid backbones in vmd syntax
ALL_ATOMS = 'all'
PROTEIN_AND_NUCLEIC = 'protein or nucleic'
PROTEIN_AND_NUCLEIC_BACKBONE = "(protein and name N CA C) or (nucleic and name P O5' O3' C5' C4' C3')"

# Inputs file
DEFAULT_INPUTS_FILENAME = 'inputs.yaml'
ACCEPTED_INPUT_FILENAMES = [
    DEFAULT_INPUTS_FILENAME,  # The default
    'inputs.yml',  # Another extension of yaml files
    'inputs.json'  # Legacy inputs file
]

# Set a flag to ask for automatic guessing in the inputs
AUTOMATIC_FLAG = 'auto'

# Default input values used when the value is not specified
# If an input field has no default value then it will be set as None
DEFAULT_INPUT_VALUES = {
    'license': 'This trajectory dataset is released under a Creative Commons Attribution 4.0 International Public License',
    'linkcense': 'https://creativecommons.org/licenses/by/4.0/',
    # Reference MD, the first MD is the reference MD by default
    'mdref': 0,
    # Important selections
    # Return the automatic flag when we intend to guess the selection
    'pbc_selection': AUTOMATIC_FLAG,
    'cg_selection': None,
    'dummy_selection': AUTOMATIC_FLAG,
}

# An additional message to be displayed when inputs are set by default
DEFAULT_INPUT_VALUE_WARNINGS = {
    'mdref': 'No reference MD was specified. The first MD will be used as reference.',
    'pbc_selection': 'Guessing atoms under Periodic Boundary Conditions (PBC) in the system',
    'cg_selection': 'Assuming there are no Coarse Grain (CG) beads in the system but it is full atomistic',
    'dummy_selection': 'Guessing "dummy" atoms in the system',
}

# Resource files which are always part of the workflow
WORKFLOW_DIRECTORY_PATH = str(Path(__file__).parent.parent)
RESOURCES_DIRECTORY_PATH = f'{WORKFLOW_DIRECTORY_PATH}/resources'
INPUTS_TEMPLATE_FILEPATH = f'{RESOURCES_DIRECTORY_PATH}/inputs_file_template.yml'
NASSA_TEMPLATE_FILEPATH = f'{RESOURCES_DIRECTORY_PATH}/nassa_template.yml'
GROMACS_MASSES_FILENAME = 'atommass.dat'
GROMACS_CUSTOM_MASSES_FILEPATH = f'{RESOURCES_DIRECTORY_PATH}/{GROMACS_MASSES_FILENAME}'
CMIP_INPUTS_CHECKONLY_SOURCE = f'{RESOURCES_DIRECTORY_PATH}/cmip_check.in'
CMIP_INPUTS_SOURCE = f'{RESOURCES_DIRECTORY_PATH}/cmip.in'
CMIP_VDW_SOURCE = f'{RESOURCES_DIRECTORY_PATH}/vdwprm'
ENERGIES_DEBUG_SCRIPT_SOURCE = f'{RESOURCES_DIRECTORY_PATH}/get_energies_sum.py'
REPOSITORY_DIRECTORY_PATH = str(Path(__file__).parent.parent.parent)
LOADER_NODES_CONFIG_FILEPATH = f'{REPOSITORY_DIRECTORY_PATH}/loader_nodes.yaml'

# Expected MD inputs
MD_NAME = 'name'
MD_DIRECTORY = 'mdir'
MD_REMOVED_FLAG = 'removed'
MD_INPUT_TOPOLOGY_FILEPATH = 'input_topology_filepath'
MD_INPUT_STRUCTURE_FILEPATH = 'input_structure_filepath'
MD_INPUT_TRAJECTORY_FILEPATHS = 'input_trajectory_filepaths'

# Input config file for the NASSA analysis
DEFAULT_NASSA_CONFIG_FILENAME = 'nassa.json'

# Markov State Model input filenames
DEFAULT_POPULATIONS_FILENAME = 'populations.json'
DEFAULT_TRANSITIONS_FILENAME = 'transitions.json'
DEFAULT_PROVENANCE_DIRECTORY = 'provenance'

# An old system for when original topology is very wrong and charges must be provided manually
RAW_CHARGES_FILENAME = 'charges.txt'

# Input files processing intermediate steps
# We name differenlty every intermediate file and we never rename/overwrite any input or intermediate file
# This allows us to know where we were in case the process was interrupted and not repeat steps on reset
# Intermediate files are removed at the end of the process if it was successful

INCOMPLETE_PREFIX = 'incomplete_'

CONVERTED = 'converted'
CONVERTED_STRUCTURE = 'converted.cif'
CONVERTED_TRAJECTORY = 'converted.xtc'

SKIPPED_TRAJECTORY = 'skipped.xtc'

FILTERED = 'filtered'
FILTERED_STRUCTURE = 'filtered.cif'
FILTERED_TRAJECTORY = 'filtered.xtc'

IMAGED = 'imaged'
# Value of the automatic image, saved in the cache
AUTO_IMAGE_FLAG = 'auto_image'
# Translation used in the imaging, which is found in the imaging when it is automatic
IMAGED_TRANSLATION_FLAG = 'imaged_translation'
IMAGED_STRUCTURE = 'imaged.cif'
IMAGED_TRAJECTORY = 'imaged.xtc'

CORRECTED = 'corrected'
CORRECTED_STRUCTURE = 'corrected.cif'
CORRECTED_TRAJECTORY = 'corrected.xtc'

# Output core files
STANDARD_TOPOLOGY_FILENAME = 'topology.json'
# Processed topology when the input topology is a standard topology (e.g. downloaded from a remote project)
# It must not be named as the standard topology, which is loaded in the database (see generate_topology)
PROCESSED_STANDARD_TOPOLOGY_FILENAME = 'processed_topology.json'
STRUCTURE_FILENAME = 'structure.cif'
# Output structure filename in older versions of the workflow
LEGACY_STRUCTURE_FILENAME = 'structure.pdb'
TRAJECTORY_FILENAME = 'trajectory.xtc'

# Set a different name for the main trajectory when we use the 'smp' argument
# CRITICAL WARNING: This prevents the loader from overwritting the complete trajectory by accident
# CRITICAL WARNING: This has happened already and there is no way to recover the remote trajectory
TRAJECTORY_SAMPLE_FILENAME = 'trajectory_SAMPLE.xtc'

# Auxiliar files
REGISTER_FILENAME = '.register.json'
CACHE_FILENAME = '.mwf_cache.json'
# VMD script to see cross-PBC contacts, written when the cross-PBC test fails
CROSS_PBC_VIEW_FILENAME = '.cross_pbc_contacts.tcl'
# VMD script to see the biggest RMSD jump, written when the trajectory integrity test fails
TRAJECTORY_INTEGRITY_VIEW_FILENAME = '.trajectory_integrity_jump.tcl'
# VMD script to see the wrong bonds, written when the stable bonds test fails
STABLE_BONDS_VIEW_FILENAME = '.stable_bonds.tcl'
# VMD script to see the atoms with a wrong number of bonds, written when the coherent bonds test fails
COHERENT_BONDS_VIEW_FILENAME = '.coherent_bonds.tcl'
# VMD script to see the missing disulfide bonds, written when the disulfide bonds test fails
DISULFIDE_BONDS_VIEW_FILENAME = '.disulfide_bonds.tcl'
# VMD script to see the molecule whose InChI could not be found
INCHI_FAILURE_VIEW_FILENAME = '.inchi_failure.tcl'

# Files saving resorted bonds and charges when we have to resort atoms
# Note that these files have priority when loading both bonds and charges
RESORTED_CHARGES_FILENAME = 'resorted_charges.json'
RESORTED_BONDS_FILENAME = 'resorted_bonds.json'

# Set generated file names
FIRST_FRAME_FILENAME = 'first_frame.pdb'
AVERAGE_STRUCTURE_FILENAME = 'average.pdb'

# Set the reference labels according to the reference file used
REFERENCE_LABELS = {
    FIRST_FRAME_FILENAME: 'firstframe',
    AVERAGE_STRUCTURE_FILENAME: 'average'
}

# Set output files generated to be uploaded to the database

# Set the PDB (Protein Data Bank) references filename
PDB_REFERENCES_FILENAME = 'pdb_references.json'
# Set the protein references filename
PROTEIN_REFERENCES_FILENAME = 'protein_references.json'
# Set the InChIKey references filename
INCHIKEY_REFERENCES_FILENAME = 'inchikey_references.json'

# Set the chains filename
OUTPUT_CHAINS_FILENAME = 'chains.json'

# Set the metadata filename
OUTPUT_METADATA_FILENAME = 'metadata.json'

# Set the screenshot filename
OUTPUT_SCREENSHOT_FILENAME = 'mdf.screenshot.webp'

# Quality of the WebP images (screenshots and reference images), from 0 to 100
# The transparency is always saved without losses
WEBP_QUALITY = 90

# Additional screenshot filenames
OUTPUT_CLUSTER_SCREENSHOT_FILENAMES = 'mdf.clusters_*_screenshot_??.webp'

# Set analyses files to be generated
OUTPUT_INTERACTIONS_FILENAME = 'mda.interactions.json'
OUTPUT_RMSDS_FILENAME = 'mda.rmsds.json'
# Maximum number of protein (or nucleic acid) chains to analyze one by one in the RMSDs analysis
# With more chains they are analyzed all together, so the analysis does not become too heavy
RMSDS_MAX_CHAINS = 20
OUTPUT_TMSCORES_FILENAME = 'mda.tmscores.json'
OUTPUT_RMSF_FILENAME = 'mda.fluctuation.json'
OUTPUT_RGYR_FILENAME = 'mda.rgyr.json'
OUTPUT_PCA_FILENAME = 'mda.pca.json'
OUTPUT_PCA_PROJECTION_PREFIX = 'mdt.pca_trajectory'
OUTPUT_PCA_CONTACTS_FILENAME = 'mda.pca_contacts.json'
OUTPUT_RMSD_PERRES_FILENAME = 'mda.rmsd_perres.json'
OUTPUT_RMSD_PAIRWISE_FILENAME = 'mda.rmsd_pairwise.json'
OUTPUT_CLUSTERS_FILENAME = 'mda.clusters.json'
OUTPUT_DIST_PERRES_FILENAME = 'mda.dist_perres.json'
OUTPUT_DSSP_FILENAME = 'mda.dssp.json'
OUTPUT_HBONDS_FILENAME = 'mda.hbonds.json'
OUTPUT_SASA_FILENAME = 'mda.sasa.json'
OUTPUT_ENERGIES_FILENAME = 'mda.energies.json'
OUTPUT_DIHEDRAL_ENERGIES_FILENAME = 'mda.dihenergies.json'
OUTPUT_POCKETS_FILENAME = 'mda.pockets.json'
OUTPUT_POCKET_STRUCTURES_PREFIX = 'mdf.pocket'  # WARNING: If this is changed then the pockets function must be updated as well
OUTPUT_HELICAL_PARAMETERS_FILENAME = 'mda.helical.json'
OUTPUT_MARKOV_FILENAME = 'mda.markov.json'
MEMBRANE_MAPPING_FILENAME = 'mda.mem_map.json'
OUTPUT_DENSITY_FILENAME = 'mda.density.json'
OUTPUT_THICKNESS_FILENAME = 'mda.thickness.json'
OUTPUT_APL_FILENAME = 'mda.apl.json'
OUTPUT_LIPID_ORDER_FILENAME = 'mda.lipid_order.json'
OUTPUT_LIPID_INTERACTIONS_FILENAME = 'mda.lipid_inter.json'
OUTPUT_CHANNELS_FILENAME = 'mda.channels.json'
OUTPUT_ALLOSTERY_FILENAME = 'mda.allostery.json'
OUTPUT_CHEMICAL_SHIFTS_FILENAME = 'mda.chemshifts.json'

# Set the maximum size of an output JSON file to be loaded in the database as a document
# MongoDB has a hard limit of 16Mb per document (BSON encoded)
# We leave 1Kb of margin for the fields added by the loader (e.g. name, project, md, _id)
# Note that if a document is anywhere near this size then we should probably rethink its format
# Otherwise, even if it fits in the database, the service will be slow when serving it
DATABASE_DOCUMENT_SIZE_LIMIT = 16 * 1024 * 1024 - 1024  # Bytes
# Set the patterns of output JSON filenames which are loaded in the database as a single document
# Note that metadata.json is not checked although it is merged in the project document
DATABASE_DOCUMENT_PATTERNS = [r'^topology\.json$', r'^mda\..*\.json$']
# Set the patterns of output JSON filenames which are loaded in the database as a list of documents
# i.e. every element in the list becomes a separated document
DATABASE_DOCUMENT_LIST_PATTERNS = [
    r'^(protein_references|references)\.json$',
    r'^inchikey_references\.json$',
    r'^pdb_references\.json$',
    r'^chains\.json$',
]

# Set problematic signs for directory/folder names
# º is forbidden since paths including this characters are not readable by MDtraj
FORBIDDEN_DIRECTORY_CHARACTERS = ['.', ',', ';', ':', 'º', '/']

# Precision (nm) of the coordinates in xtc files
XTC_PRECISION = 0.001

# Default parameters
# Maximum z-score of RMSD jumps for the trajectory integrity test to pass
# This is for the reference framestep (ns), and it increases by 1 with every order of magnitude of the framestep
# e.g. 9 for 10 ps, 10 for 100 ps, 11 for 1 ns
DEFAULT_RMSD_CUTOFF = 9
RMSD_CUTOFF_FRAMESTEP = 0.01
# How much (nm) a single bond must change between two frames for the trajectory integrity test to fail
# The z-score only tells if a jump is rare in its trajectory, not if it is big
# Among many frames some thermal changes stand out from the rest although there is nothing wrong
# e.g. a bond of a strained base changes 0.05 nm once in a RNA simulation with 370,000 frames, and Zn-S bonds reach 0.06 nm
# In a true artifact some atom is far from its place, so some bond changes much more than bonds ever do in a simulation
# The limit is for a single bond and not for the RMSD of all bonds, which would hide a single broken bond in a big molecule
# DANI: Este límite hardcodeado no me gusta nada, pero posponemos el problema
MIN_BOND_JUMP = 0.1
# The trajectory integrity test always fails when a single bond changes more than this (nm) between two frames
# With many jumps the z-score gets low, since the average and the standard deviation get bigger (e.g. below 9 if 5% of frames jump)
# In 86 simulations from the database, from 1 ps to 10 ns between frames, bonds change up to 0.06 nm (0.33 nm in coarse grain)
# while they change more than 4 nm when part of the molecule jumps a box
# Bonds fluctuate much faster than the time between frames, so this does not depend on the framestep
# It does not depend on the number of atoms either, since it is not an average
MAX_BOND_JUMP = 1
# How much (nm) the distance between the centers of two molecules may change between two frames when there is no box
# This is for the reference framestep, and it increases by the same amount with every order of magnitude of the framestep
# e.g. 1 nm for 10 ps, 2 nm for 100 ps, 3 nm for 1 ns
# RNA strands in contact change up to 0.2 nm in 10 ps and 1.2 nm in 1 ns, and a free ligand 0.7 nm in 10 ps and 1.9 nm in 100 ps
# while strands jumping a box change more than 5 nm
MOLECULE_JUMP_CUTOFF = 1
# The same when the framestep is missing in the inputs file
UNKNOWN_FRAMESTEP_MOLECULE_JUMP_CUTOFF = 3
# How many times more than usual a molecule must move from another when it jumps across the box boundaries
# Molecules which usually move around half box between frames (e.g. a free ligand) can not be told apart from box jumps
BOX_JUMP_RATIO = 4
DEFAULT_INTERACTION_CUTOFF = 0.1

# Set register cache flags
SNAPSHOTS_FLAG = 'snapshots'
BROKEN_PBC_FLAG = 'broken_pbc'
# Set when the structure corrector changed the chain of any atom
CHAINS_CHANGED_FLAG = 'chains_changed'
PDB_TO_PUBCHEM = 'pdb2pubchem'

# Set the different test and warning flags
MISSING_BONDS_FLAG = 'nobonds'
STABLE_BONDS_FLAG = 'stabonds'
COHERENT_BONDS_FLAG = 'cohbonds'
TRAJECTORY_INTEGRITY_FLAG = 'intrajrity'
CROSS_PBC_FLAG = 'pbcontacts'
CORRECT_ELEMENTS = 'elements'
REFERENCE_SEQUENCE_FLAG = 'refseq'
STABLE_INTERACTIONS_FLAG = 'interact'
LIGANDS_MATCH_FLAG = 'ligands'
LIPIDS_MATCH_FLAG = 'lipids'
CHAINS_ANALYSIS = 'chains'
FAITH_BYPASS = 'faith'
LARGE_AMINOACID_FLAG = 'largeaa'
DISULFIDE_BONDS_FLAG = 'disulfide'

# State all the available checkings, which may be trusted
AVAILABLE_CHECKINGS = [STABLE_BONDS_FLAG, COHERENT_BONDS_FLAG, TRAJECTORY_INTEGRITY_FLAG, CROSS_PBC_FLAG]
# State all critical process failures, which are to be lethal for the workflow unless mercy is given
AVAILABLE_FAILURES = AVAILABLE_CHECKINGS + [CORRECT_ELEMENTS, REFERENCE_SEQUENCE_FLAG, STABLE_INTERACTIONS_FLAG, LIGANDS_MATCH_FLAG, LIPIDS_MATCH_FLAG, CHAINS_ANALYSIS, LARGE_AMINOACID_FLAG, DISULFIDE_BONDS_FLAG]

# Set which tests are to be run when some input files are modified
STRUCTURE_TESTS = [STABLE_BONDS_FLAG, COHERENT_BONDS_FLAG]
TRAJECTORY_TESTS = [STABLE_BONDS_FLAG, TRAJECTORY_INTEGRITY_FLAG, CROSS_PBC_FLAG]
TOPOLOGY_TESTS = [STABLE_BONDS_FLAG, COHERENT_BONDS_FLAG]

# Terminal colors
# https://stackoverflow.com/questions/287871/how-do-i-print-colored-text-to-the-terminal
if not GLOBALS['no_colors']:
    GREEN_HEADER = '\033[92m'
    CYAN_HEADER = '\033[96m'
    BLUE_HEADER = '\033[94m'
    YELLOW_HEADER = '\033[93m'
    RED_HEADER = '\033[91m'
    GREY_HEADER = '\033[90m'
    COLOR_END = '\033[0m'
else:
    GREEN_HEADER = ''
    CYAN_HEADER = ''
    BLUE_HEADER = ''
    YELLOW_HEADER = ''
    RED_HEADER = ''
    GREY_HEADER = ''
    COLOR_END = ''

# Set a dictionary to parse an internal raw name to a pretty human firendly name
NICE_NAMES = {
    STABLE_BONDS_FLAG: 'Stable bonds test',
    COHERENT_BONDS_FLAG: 'Coherent bonds test',
    TRAJECTORY_INTEGRITY_FLAG: 'Trajectory integrity test',
    CROSS_PBC_FLAG: 'Cross-PBC contacts test',
    CORRECT_ELEMENTS: 'Correct elements',
    REFERENCE_SEQUENCE_FLAG: 'Reference sequence match',
    STABLE_INTERACTIONS_FLAG: 'Interactions are stable',
    LIGANDS_MATCH_FLAG: 'Ligands matched residues',
    LIPIDS_MATCH_FLAG: 'Fatty residues matched to lipids',
    CHAINS_ANALYSIS: 'Chains analysis',
    LARGE_AMINOACID_FLAG: 'Aminoacid number of atoms check',
    DISULFIDE_BONDS_FLAG: 'Disulfide bonds test',
}

# List supported formats
TOPOLOGY_SUPPORTED_FORMATS = {'tpr', 'top', 'prmtop', 'psf'}
TRAJECTORY_SUPPORTED_FORMATS = {'xtc', 'trr', 'nc', 'dcd', 'crd', 'pdb', 'rst7'}
STRUCTURE_SUPPORTED_FORMATS = {*TOPOLOGY_SUPPORTED_FORMATS, 'pdb', 'cif', 'gro'}
GROMACS_TRAJECTORY_SUPPORTED_FORMATS = {'xtc', 'trr'}

# Set the "standard" file format of every possible file extension
# Note that some formats have different possible extension (e.g. nc, cdf, netcdf)
EXTENSION_FORMATS = {
    # Topologies
    'tpr': 'tpr',
    'top': 'top',
    'psf': 'psf',
    'prmtop': 'prmtop',
    'parm7': 'prmtop',
    'prm7': 'prmtop',
    'txt': 'txt',  # charges.txt
    # Structures
    'pdb': 'pdb',
    'gro': 'gro',
    'cif': 'cif',
    # Trajectories
    'xtc': 'xtc',
    'trr': 'trr',
    'dcd': 'dcd',
    'nc': 'nc',
    'cdf': 'nc',
    'netcdf': 'nc',
    'crd': 'crd',
    'mdcrd': 'crd',
    'trj': 'crd',
    # Restart files (may be used as single frame trajectories)
    'rst7': 'rst7',
    # Other
    'json': 'json',
    'yaml': 'yaml',
    'yml': 'yaml',
    'npy': 'npy',
    'in': 'txt',
    'h5': 'h5',
    'jpg': 'jpg',
    'jpeg': 'jpg',
    'webp': 'webp',
}

# Topology and trajectory file formats supported by PyTraj
PYTRAJ_SUPPORTED_FORMATS = set([
    # Topologies
    'prmtop', 'top', 'psf', 'pdb', 'cif',
    # Trajectories
    'nc', 'crd', 'dcd', 'trr', 'xtc'
])

# From GitHub:
# ParmFormatDict = {
#     "AMBERPARM": AMBERPARM,
#     "PDBFILE": PDBFILEPARM,
#     "MOL2FILE": MOL2FILEPARM,
#     "CHARMMPSF": CHARMMPSF,
#     "CIFFILE": CIFFILE,
#     "GMXTOP": GMXTOP,
#     "SDFFILE": SDFFILE,
#     "TINKER": TINKERPARM,
#     "UNKNOWN_PARM": UNKNOWN_PARM,
# }

# Set some flags requeired to write files with pytraj
PYTRAJ_PARM_FORMAT = {
    'prmtop': 'AMBERPARM',
    'psf': 'CHARMMPSF',
    'top': 'GMXTOP',
    'pdb': 'PDBFILE',
    'cif': 'CIFFILE'
}

# Set letters in the alphabet
AVAILABLE_CAPS = list('ABCDEFGHIJKLMNOPQRSTUVWXYZ')
AVAILABLE_LOWS = list('abcdefghijklmnopqrstuvwxyz')
AVAILABLE_LETTERS = AVAILABLE_CAPS + AVAILABLE_LOWS

# Elements supported while correcting atom elements
# DANI: Ba was found in PDB 1J6S
# DANI: Lu was found in PDB 1DUH
# DANI: U was found in PDB 2GIC
# DANI: V was found in PDB 2P7E
# DANI: Tb was found in PDB 359D
# DANI: Ag was found in PDB 5AY2
# DANI: Rb was found in PDB 3GGK
# Y was found in PDB 5G46 (PLAS-20K)

# Set elements which are always "bonded"
SUPPORTED_POLYMER_ELEMENTS = set(['C', 'N', 'O', 'H', 'P', 'S', 'D'])
# Set elements which may be found both "bonded" or "alone"
# Transition elements should always be coordinated
SUPPORTED_COORDINATED_ELEMENTS = set([
    'Zn', 'Fe', 'Ni', 'Mn', 'Co', 'Lu', 'U', 'Cu',
    'V', 'Al', 'Ba', 'Be', 'F', 'Te', 'Hg', 'Cd', 'W', 'Ta'
])
# Set elements which are always "alone"
SUPPORTED_ION_ELEMENTS = set(['K', 'Cl', 'Na', 'Mg', 'Br', 'I', 'Ca', 'Tb', 'Ag', 'Tl', 'Rb', 'Cs', 'Y'])
SUPPORTED_ELEMENTS = {
    *SUPPORTED_POLYMER_ELEMENTS,
    *SUPPORTED_COORDINATED_ELEMENTS,
    *SUPPORTED_ION_ELEMENTS
}

# SIRAH coarse grained force field residue names (SIRAH 2.4, March 2026)
# Names were mined on 2026-12-10 from the SIRAH residue libraries (.lib) and CGCONV maps shipped in AmberTools 26 (dat/SIRAH)
# The documentation (https://sirahff.github.io/documentation/FAQ.html) has no full list of residue names
# Some SIRAH residues are left out on purpose:
# - Free nucleotides (ATX, ADX, AMX, GTX, GDX, GMX, CMX for ATP, ADP, AMP, GTP, GDP, cGMP and cAMP) are not nucleic acids
# - Glycans (Af0, AM0, BL0, BM0, BY0...) since there is no list of carbohydrate names yet
#   Note that AMX is both a glycan and AMP
# Amino acid names are a prefix plus a code: 's' (in the chain), 'n' (N-terminal), 'c' (C-terminal),
# 'a' (acetylated N-terminal) and 'm' (amidated C-terminal)
# Codes are the one letter code with some variants: Dh and Eh (neutral ASP and GLU), X (CYS in a disulfide bond),
# Z (CYS thiolate), Hd, He and Hp (HIS protonation states), and post-translational modifications:
# Cp (palmitoylated CYS), Ka (acetylated LYS), Km (methylated LYS), Mo (oxidized MET),
# Sp, Tp and Yp (phosphorylated SER, THR and TYR) and Yo (oxidized TYR)
SIRAH_PROTEIN_RESIDUE_PREFIXES = ['s', 'n', 'c', 'a', 'm']
SIRAH_PROTEIN_RESIDUE_CODE_LETTERS = {
    'A': 'A', 'R': 'R', 'N': 'N', 'D': 'D', 'Dh': 'D', 'C': 'C', 'X': 'C', 'Z': 'C', 'Cp': 'C',
    'Q': 'Q', 'E': 'E', 'Eh': 'E', 'G': 'G', 'Hd': 'H', 'He': 'H', 'Hp': 'H', 'I': 'I', 'L': 'L',
    'K': 'K', 'Ka': 'K', 'Km': 'K', 'M': 'M', 'Mo': 'M', 'F': 'F', 'P': 'P', 'S': 'S', 'Sp': 'S',
    'T': 'T', 'Tp': 'T', 'W': 'W', 'Y': 'Y', 'Yp': 'Y', 'Yo': 'Y', 'V': 'V',
}
SIRAH_PROTEIN_RESIDUE_NAME_LETTERS = {
    prefix + code: letter
    for prefix in SIRAH_PROTEIN_RESIDUE_PREFIXES
    for code, letter in SIRAH_PROTEIN_RESIDUE_CODE_LETTERS.items()
}
# DNA names are the base plus X (or W in the ccdna library), and 3 or 5 for terminal residues
# Note that SIRAH has no RNA
SIRAH_DNA_RESIDUE_NAME_LETTERS = {
    'DAX': 'A', 'AX3': 'A', 'AX5': 'A', 'AW3': 'A', 'AW5': 'A',
    'DTX': 'T', 'TX3': 'T', 'TX5': 'T', 'TW3': 'T', 'TW5': 'T',
    'DGX': 'G', 'GX3': 'G', 'GX5': 'G', 'GW3': 'G', 'GW5': 'G',
    'DCX': 'C', 'CX3': 'C', 'CX5': 'C', 'CW3': 'C', 'CW5': 'C',
}
# Whole lipids (fatty lipids, sphingomyelins and ceramides)
# Lipids split in head and tail residues (xPC, xPE, xPS, xPA, xMY, xOL) are not included,
# since every piece would be counted as a whole lipid in the membrane analyses
# Note that head and tail beads of SIRAH lipids are not recognised (see cg_lipids), since they do not follow Martini names
SIRAH_FATTY_RESIDUE_NAMES = {'CMM', 'CPP', 'CPO', 'EPO', 'SPO', 'GPO', 'CSL', 'CZP', 'CZS', 'HZS'}
# Cholesterol
SIRAH_STEROID_RESIDUE_NAMES = {'KK'}
# WT4 is the coarse grained water and WLS the supra coarse grained solvent
SIRAH_SOLVENT_RESIDUE_NAMES = {'WT4', 'WLS'}
# Ions are single bead residues with the same residue and bead name
# Counter ion names are upper case, as they are compared after setting all letters upper
SIRAH_COUNTER_CATION_ATOM_NAMES = {'KW', 'NAW'}
SIRAH_COUNTER_ANION_ATOM_NAMES = {'CLW'}
SIRAH_ION_RESIDUE_NAMES = {'KW', 'NaW', 'ClW', 'CaX', 'MgX', 'ZnX'}

# Set a dictionaries with all residue names and their equivalent letters
# Amino acids
PROTEIN_RESIDUE_NAME_LETTERS = {
    'ALA': 'A',
    'ALAN': 'A',
    'ALAC': 'A',
    'ARG': 'R',
    'ARGN': 'R',
    'ARGC': 'R',
    'ASN': 'N',
    'ASNN': 'N',
    'ASNC': 'N',
    'ASP': 'D',
    'ASPN': 'D',
    'ASPC': 'D',
    'CYS': 'C',
    'CYSN': 'C',
    'CYSC': 'C',
    'CYH': 'C',
    'CSH': 'C',
    'CSS': 'C',
    'CYX': 'C',
    'CYP': 'C',
    'GLN': 'Q',
    'GLNN': 'Q',
    'GLNC': 'Q',
    'GLU': 'E',
    'GLUN': 'E',
    'GLUC': 'E',
    'GLUP': 'E',
    'GLY': 'G',
    'GLYN': 'G',
    'GLYC': 'G',
    'HIS': 'H',
    'HISN': 'H',
    'HISC': 'H',
    'HID': 'H',
    'HIE': 'H',
    'HIP': 'H',
    'HSD': 'H',
    'HSE': 'H',
    'ILE': 'I',
    'ILEN': 'I',
    'ILEC': 'I',
    'ILU': 'I',
    'LEU': 'L',
    'LEUN': 'L',
    'LEUC': 'L',
    'LYS': 'K',
    'LYSN': 'K',
    'LYSC': 'K',
    'MET': 'M',
    'METN': 'M',
    'METC': 'M',
    'PHE': 'F',
    'PHEN': 'F',
    'PHEC': 'F',
    'PRO': 'P',
    'PRON': 'P',
    'PROC': 'P',
    'PRØ': 'P',
    'PR0': 'P',
    'PRZ': 'P',
    'SER': 'S',
    'SERN': 'S',
    'SERC': 'S',
    'THR': 'T',
    'THRN': 'T',
    'THRC': 'T',
    'TRP': 'W',
    'TRPN': 'W',
    'TRPC': 'W',
    'TRY': 'W',
    'TYR': 'Y',
    'TYRN': 'Y',
    'TYRC': 'Y',
    'VAL': 'V',
    'VALN': 'V',
    'VALC': 'V',
    **SIRAH_PROTEIN_RESIDUE_NAME_LETTERS,
}
# Get all aminoacid possible letters together
PROTEIN_RESIDUE_LETTERS = set([*PROTEIN_RESIDUE_NAME_LETTERS.values(), 'X'])
# Nucleotides
DNA_RESIDUE_NAME_LETTERS = {
    'DA': 'A',
    'T': 'T',
    'T3': 'T',
    'T5': 'T',
    'DT': 'T',
    'DC': 'C',
    'DG': 'G',
    'DA3': 'A',
    'DA5': 'A',
    'DT3': 'T',
    'DT5': 'T',
    'DC3': 'C',
    'DC5': 'C',
    'DG3': 'G',
    'DG5': 'G',
    'THY': 'T',
    # Residue names from Amber
    'D3A': 'A',
    'D3AE': 'A',
    'D3C': 'C',
    'D3CE': 'C',
    'D3G': 'G',
    'D3GE': 'G',
    'D3T': 'T',
    'D3TE': 'T',
    'D5A': 'A',
    'D5AE': 'A',
    'D5C': 'C',
    'D5CE': 'C',
    'D5G': 'G',
    'D5GE': 'G',
    'D5T': 'T',
    'D5TE': 'T',
    'DAE': 'A',
    'DAP': 'A',
    'DCE': 'C',
    'DCP': 'C',
    'DGD': 'G',
    'DGE': 'G',
    'DTD': 'T',
    'DTE': 'T',
    **SIRAH_DNA_RESIDUE_NAME_LETTERS,
}
RNA_RESIDUE_NAME_LETTERS = {
    'RA': 'A',
    'U': 'U',
    'U3': 'U',
    'U5': 'U',
    'RU': 'U',
    'RC': 'C',
    'RG': 'G',
    'RA3': 'A',
    'RA5': 'A',
    'RU3': 'U',
    'RU5': 'U',
    'RC3': 'C',
    'RC5': 'C',
    'RG3': 'G',
    'RG5': 'G',
    'URA': 'U',
    # Residue names from Amber
    'U3D': 'U',
    'U3E': 'U',
    'U5D': 'U',
    'U5E': 'U',
    'UD': 'U',
    'UE': 'U',
}
NUCLEIC_RESIDUE_NAME_LETTERS = {
    **DNA_RESIDUE_NAME_LETTERS,
    **RNA_RESIDUE_NAME_LETTERS,
    'A': 'A',
    'A3': 'A',
    'A5': 'A',
    'C': 'C',
    'C3': 'C',
    'C5': 'C',
    'G': 'G',
    'G3': 'G',
    'G5': 'G',
    'ADE': 'A',
    'CYT': 'C',
    'GUA': 'G',
    # Residue names from Amber
    'A3E': 'A',
    'A3P': 'A',
    'A5E': 'A',
    'A5P': 'A',
    'AE': 'A',
    'AP': 'A',
    'C3E': 'C',
    'C3P': 'C',
    'C5E': 'C',
    'C5P': 'C',
    'CE': 'C',
    'CP': 'C',
    'G3D': 'G',
    'G3E': 'G',
    'G5D': 'G',
    'G5E': 'G',
    'GD': 'G',
    'GE': 'G',
}
# All of them together
RESIDUE_NAME_LETTERS = {**PROTEIN_RESIDUE_NAME_LETTERS, **NUCLEIC_RESIDUE_NAME_LETTERS}

# Lipid common residue names
# Source: https://github.com/NMRLipids/Databank/blob/main/Scripts/DatabankLib/settings/molecules.py#L10
# Meanings: https://github.com/NMRLipids/Databank/blob/48fdf2c4149d0db8900ce08b0e74dc1836dcfab3/Scripts/BuildDatabank/docs/source/moleculesAndMapping.md?plain=1#L50
FATTY_RESIDUE_NAMES = {
    "POPC", "POPG", "POPS", "POPE", "PYPC", "PAzePCprot", "PAzePCdeprot", "DMPC",
    "DPPC", "DPPE", "DPPG", "DEPC", "DRPC", "DYPC", "DLPC", "DLIPC", "DOG", "DOPC",
    "DOPE", "DDOPC", "DOPS", "DSPC", "DAPC", "DMTAP", "SDG", "SDPE", "SOPC", "POPI",
    "SAPI", "SAPI24", "SAPI25", "SLPI", "CER", "CER180", "DHMDMAB", "SLiPC", "SM16",
    "SM18", "TOCL", "TLCL_0H", "TMCL", "GM1", "DPPGK", "GB3", "BOG",
    # Martini 3 lipids of the LNP-endosome systems
    "SAPC", "SDPC", "PLPC", "PLPE", "PDPE", "SAPE", "SDPI", "XSM", "OSM",
    # Ionizable lipid DLin-MC3-DMA, neutral and protonated
    "MC3", "MC3H",
    *SIRAH_FATTY_RESIDUE_NAMES
}
STEROID_RESIDUE_NAMES = {"CHL", "CHL1", "CHOL", "DCHOL", *SIRAH_STEROID_RESIDUE_NAMES}
LIPIDS_RESIDUE_NAMES = FATTY_RESIDUE_NAMES.union(STEROID_RESIDUE_NAMES)
# Minimum number of lipids in a membrane leaflet, 24 lipids like in FATSLiM
# Systems with fewer lipid molecules have no membranes, so their lipids are ligands or cofactors
MIN_LEAFLET_LIPIDS = 24

# Set typical residue names to guess what residues are
STANDARD_SOLVENT_RESIDUE_NAMES = {'SOL', 'WAT', 'HOH', 'TIP', 'TP3', 'SWM4', 'W', *SIRAH_SOLVENT_RESIDUE_NAMES}
# WARNING: Note that standard names also include + and - symbols
# Use functions such as Structure.select_counter_ions instead of checking if the set includes a name
STANDARD_COUNTER_CATION_ATOM_NAMES = {'K', 'NA', 'SOD', 'POT', *SIRAH_COUNTER_CATION_ATOM_NAMES}
STANDARD_COUNTER_ANION_ATOM_NAMES = {'CL', 'CLA', *SIRAH_COUNTER_ANION_ATOM_NAMES}
STANDARD_COUNTER_ION_ATOM_NAMES = STANDARD_COUNTER_CATION_ATOM_NAMES.union(STANDARD_COUNTER_ANION_ATOM_NAMES)
# Patterns which must match the whole atom name (re.fullmatch), so 'DM.*' matches DM1, DM2...
# WARNING: 'DM*' with re.match would match any name starting with D (e.g. the D2A beads of Martini unsaturated tails)
STANDARD_DUMMY_ATOM_NAMES = {'MW', 'LP1', 'DM.*', 'EPW'}
DUMMY_ATOM_ELEMENT = 'Dm'
CG_ATOM_ELEMENT = 'Cg'

# Topology flags

# Set a flag to represent a protein which is not referable (e.g. antibodies, synthetic constructs)
NO_REFERABLE_FLAG = 'noref'

# Set a flag to represent a not found reference
NOT_FOUND_FLAG = 'notfound'

# Reference id formats
PDB_ID_FORMAT = r'^[1-9]{1}[a-zA-Z0-9]{3}$'
# Extended PDB ids (e.g. pdb_00001abc), the 4 last characters are the classic id when it starts with pdb_0000
EXTENDED_PDB_ID_FORMAT = r'^(?i:pdb_)[a-zA-Z0-9]{8}$'

# Available analysis for NASSA
NASSA_ANALYSES_LIST = ['bconf', 'coordist', 'bpcorr', 'crdcorr', 'stiff']

# Set the correponding canals archives (.ser) for each NASSA analysis
NASSA_ANALYSES_CANALS = {
    # 'bconf': ['epsilC', 'epsilW', 'zetaC', 'zetaW'],
    'coordist': ['shift', 'slide', 'rise', 'tilt', 'roll', 'twist', 'chiW', 'chiC'],
    'bpcorr': ['shift', 'slide', 'rise', 'tilt', 'roll', 'twist'],
    # 'crdcorr': ['shift', 'slide', 'rise', 'tilt', 'roll', 'twist'],
    'stiff': ['stretch', 'shear', 'buckle', 'stagger', 'propel', 'opening', 'chiW', 'chiC']
}


# Versions
def _add_versions(version1: str, version2: str) -> int:
    """Combine two version strings into a single integer version."""
    # Split the version strings into lists of integers
    v1_parts = list(map(int, version1.split('.')))
    v2_parts = list(map(int, version2.split('.')))
    v3_parts = [str(p1+p2) for p1, p2 in zip(v1_parts, v2_parts)]
    v3 = '.'.join(v3_parts)
    return v3


# Reference versions
PROTEIN_REFERENCE_VERSION = '0.0.1'
LIPID_REFERENCE_VERSION = '0.1.0'
LIGAND_REFERENCE_VERSION = '0.0.1'
INCHI_REFERENCE_VERSION = _add_versions(LIPID_REFERENCE_VERSION, LIGAND_REFERENCE_VERSION)
# Version of references made while a remote service they need was not available, so they are remade later
INCOMPLETE_REFERENCE_VERSION = '0.0.0'
PDB_REFERENCE_VERSION = '0.0.8'

# Project metadata version
PROJECT_METADATA_VERSION = '0.0.9'

# Topology version
TOPOLOGY_VERSION = '0.2.1'

# Analysis versions
APL_ANALYSIS_VERSION = '0.2.0'
CHANNELS_ANALYSIS_VERSION = '0.1.1'
CLUSTERS_ANALYSIS_VERSION = '0.2.0'
DENSITY_ANALYSIS_VERSION = '0.0.2'
DSSP_ANALYSIS_VERSION = '0.0.1'
ENERGIES_ANALYSIS_VERSION = '1.2.0'
HBONDS_ANALYSIS_VERSION = '1.0.0'
INTERACTIONS_ANALYSIS_VERSION = '3.0.0'
LIPID_INTERACTIONS_ANALYSIS_VERSION = '0.2.1'
LIPID_ORDER_ANALYSIS_VERSION = '0.1.2'
POCKETS_ANALYSIS_VERSION = '0.0.2'
RGYR_ANALYSIS_VERSION = '0.0.1'
RMSDS_ANALYSIS_VERSION = '1.1.0'
RMSF_ANALYSIS_VERSION = '0.1.0'
SASA_ANALYSIS_VERSION = '0.0.1'
THICKNESS_ANALYSIS_VERSION = '0.1.2'
TMSCORES_ANALYSIS_VERSION = '0.1.0'
