import os
from os.path import exists
import json
import urllib.request

from mddb_workflow.utils.auxiliar import RemoteServiceError, load_json, save_json, get_auxiliar_filepath
from mddb_workflow.utils.auxiliar import request_pdb_data, round_to_thousandths, warn, reprint
from mddb_workflow.utils.constants import PROTEIN_RESIDUE_NAME_LETTERS, PDB_REFERENCE_VERSION
from mddb_workflow.utils.structures import Structure
from mddb_workflow.utils.gmx_spells import run_gromacs
from mddb_workflow.utils.reference_images import save_pdb_image
from mddb_workflow.utils.type_hints import *

from mddb_workflow.tools.generate_map import get_protein_reference, align, normalize_protein_sequence
from mddb_workflow.tools.xvg_parse import xvg_parse

# Set a flag for chains which are made entirley of alpha carbons only
CA_ONLY = 'alpha carbons only'


def prepare_pdb_references(
    pdb_ids: list[str],
    pdb_references_file: 'File',
    cache: 'Cache',
    database: Optional['Database'] = None,
) -> list[dict]:
    """Prepare the PDB references json file to be uploaded to the database."""
    # If we already have PDB references then load them
    previous_pdb_references = {}
    if pdb_references_file.exists:
        previous_content = load_json(pdb_references_file.path)
        for pdb_reference in previous_content:
            pdb_id = pdb_reference['id']
            previous_pdb_references[pdb_id] = pdb_reference
    # Mine PDB data for every PDB id
    pdb_references = []
    pdb_count = len(pdb_ids)
    for p, pdb_id in enumerate(pdb_ids, 1):
        print(f'Processing PDB {pdb_id} ({p}/{pdb_count})')
        # Find if we already have this PDB id among the previous references
        # References made with an older version of the workflow are made again
        pdb_reference = previous_pdb_references.get(pdb_id, None)
        if pdb_reference and pdb_reference.get('version') == PDB_REFERENCE_VERSION \
            and pdb_reference.get('image') \
            and exists(f'{pdb_references_file.basepath}/{pdb_reference["image"][5:]}'):
            pdb_references.append(pdb_reference)
            continue
        # Otherwise download and mine the PDB data
        pdb_reference = get_pdb_reference(pdb_id, cache, pdb_references_file.basepath, database)
        if pdb_reference is not None:
            pdb_references.append(pdb_reference)
    # Write references to a json file
    save_json(pdb_references, pdb_references_file.path, indent=4)
    return pdb_references


def get_pdb_reference(
    pdb_id: str,
    cache: 'Cache',
    references_directory: str,
    database: Optional['Database'] = None,
) -> dict | None:
    """Download PDB data from the PDB API.
    The PDB image is saved in the references directory, to be uploaded with the reference.
    """
    # Set the request query
    query = '''query ($id: String!) {
        entry(entry_id: $id) {
            rcsb_id
            struct { title }
            struct_keywords { pdbx_keywords }
            refine { pdbx_refine_id ls_d_res_high }
            rcsb_accession_info { initial_release_date }
            audit_author { name }
            polymer_entities {
                rcsb_polymer_entity_container_identifiers { asym_ids uniprot_ids }
                rcsb_entity_source_organism { scientific_name }
            }
            exptl { method }
        }
    }'''
    # Request PDB data
    parsed_response = request_pdb_data(pdb_id, query)
    if parsed_response is None:
        return None
    # Note that the PDB id of the result may be different since obsolete PDBs are automatically replaced
    final_pdb_id = parsed_response['rcsb_id']
    # Mine data
    pdb_data = {}
    pdb_data['id'] = final_pdb_id
    pdb_data['title'] = parsed_response['struct']['title']
    pdb_data['class'] = parsed_response['struct_keywords']['pdbx_keywords']
    pdb_data['authors'] = [author['name'] for author in parsed_response['audit_author']]
    pdb_data['date'] = parsed_response['rcsb_accession_info']['initial_release_date']
    # pdbx_refine_id not on every PDB like in 1FI3
    # pdb_data['method'] = parsed_response['refine'][0]['pdbx_refine_id']
    pdb_data['method'] = parsed_response['exptl'][0]['method']
    # ls_d_res_high not on every PDB like in 1FI3
    # pdb_data['resolution'] = parsed_response['refine'][0]['ls_d_res_high']
    chain_uniprots = {}
    organisms = []
    for polymer in parsed_response['polymer_entities']:
        identifier = polymer['rcsb_polymer_entity_container_identifiers']
        # Get all chains with this configuration
        chains = identifier['asym_ids']
        # Get the organisms
        organism_entries = polymer['rcsb_entity_source_organism']
        if organism_entries != None:
            organisms += [organism['scientific_name'] for organism in organism_entries]
        # Get the uniprot
        uniprots = identifier.get('uniprot_ids', None)
        if not uniprots: continue
        if len(uniprots) > 1:
            warn(f'In PDB {final_pdb_id}, chain(s) {", ".join(chains)} assigned to multiple uniprots: {", ".join(uniprots)}. Using only the first one')
        uniprot_id = uniprots[0]
        # Get all chains with this configuration
        chains = identifier['asym_ids']
        for chain in chains:
            chain_uniprots[chain] = uniprot_id
    pdb_data['organisms'] = list(set(organisms))
    pdb_data['chain_uniprots'] = chain_uniprots
    # Download and parse the structure with the PDB (author) and
    structure = Structure.from_pdb_id(final_pdb_id, author_notation=True)
    structure._fixed_atom_elements = True
    # Calculate the metrics needed for integration with the PDBe knowledge base
    pdb_data['knowledge'] = calculate_knowledge_data(final_pdb_id, structure)
    # Make a uniprot to PDB map
    uniprot_ids = set(chain_uniprots.values())
    pdb_data['uni2pdb'] = make_uniprot_to_pdb_map(structure, uniprot_ids, cache, database)
    # Sort all dictionaries
    # Otherwise the loader will complain about a change every time since the order may change
    for key, value in pdb_data.items():
        if type(value) == dict:
            pdb_data[key] = dict(sorted(value.items()))
    # Save the PDB image to be uploaded together with the reference
    # The image is optional, references made without it (e.g. no internet) are made again next time
    image = save_pdb_image(final_pdb_id, references_directory)
    if image:
        pdb_data['image'] = image
    # Set a version number so new references can replace old references
    pdb_data['version'] = PDB_REFERENCE_VERSION
    return pdb_data


# Set service URLs to be requested
pdb_data_services = {
    'IRB': 'https://mmb.irbbarcelona.org',
    'BSC': 'https://mdb-login.bsc.es'
}


def DEPRECATED_download_pdb_data(pdb_id: str, service='IRB') -> dict | None:
    """Download PDB data from a remote service.
    DEPRECATED: our custom PDB API may return UniProt ids not matching the ones in the PDB.
    e.g. 1AK4 and 4Z80.
    """
    # Set the request URL
    service_url = pdb_data_services[service]
    request_url = f'{service_url}/api/pdb/{pdb_id}/entry'
    # Send the request and save the response
    print(f'Requesting {request_url} (...)', end='\r')
    parsed_response = None
    try:
        with urllib.request.urlopen(request_url) as response:
            parsed_response = json.loads(response.read().decode("utf-8"))
    # Handle HTTP errors
    except urllib.error.HTTPError as error:
        print(f'There was a problem when requesting {request_url}')
        print(f'  Error code: {error.code}')
        # If the PDB id is not found then we can stop here
        if error.code == 404:
            print(f'  PDB id {pdb_id} not found')
            return None
        # If the API is not responding try another service
        elif error.code == 500 or error.code == 502 or error.code == 503:
            print(f'  {service} API to retrieve PDB data may be out of service')
            # Before we surrender we try with the other available service
            if service == 'IRB':
                print('  Retrying with a different service')
                return DEPRECATED_download_pdb_data(pdb_id, service='BSC')
            # If we already tried with the other service then surrender
            raise RemoteServiceError('All APIs to retrieve PDB data may be out of service')
        # If the error is not known then stop here
        else:
            raise RemoteServiceError('Something went wrong with the PDB data request')
    # Handle URL errors
    except urllib.error.URLError as error:
        print(f'There was a problem when requesting {request_url}')
        print(f'  Error reason: {error.reason}')
        # These errors are not our fault, but the service is unsatable
        print(f'  {service} API to retrieve PDB data may be out of service')
        # Try with a different service
        if service == 'IRB':
            print('  Retrying with a different service')
            return DEPRECATED_download_pdb_data(pdb_id, service='BSC')
        raise RemoteServiceError('Something went wrong with the PDB data request')
    # Return the response
    print(f'Successfully requested {request_url}')
    return parsed_response


# Set a residual output filepath
RESIDUAL_AREA_FILENAME = '.residual_area.xvg'


def calculate_knowledge_data(pdb_id: str, structure: 'Structure') -> dict:
    """Calculate the solvent accessible surface in the PDB structure as reference."""
    # Export the structure to PDB so gromacs can read it
    # Note that gromacs does not care about chains, since chains are selected using an index file
    auxiliar_pdb_filepath = get_auxiliar_filepath(f'.{pdb_id}.pdb')
    structure.generate_pdb_file(auxiliar_pdb_filepath, show_warnings=False, accept_limitations=True)
    # Target only protein chains
    protein_selection = structure.select_protein()
    protein_chains = structure.get_selection_chains(protein_selection)
    chain_count = len(protein_chains)
    # Metrics are stored per chain
    # Chain names, as well as resiude numbers, are according to author (auth) names/numbers
    knowledge_data = {}
    # We have encountered some PDB entries with alpha carbons only (e.g. 2AKH, 2AKI)
    # The structure will not identify these chains as proteins although they are annotated as such in the PDB
    # We can not calculate SAS over these chains anyway but we must identify them to further handle them
    for chain in structure.chains:
        if chain.classification == 'protein': continue
        if all([atom.name == 'CA' for atom in chain.atoms]) and all([residue.name in PROTEIN_RESIDUE_NAME_LETTERS for residue in chain.residues]):
            knowledge_data[chain.name] = CA_ONLY
    # Set the residual area filepath
    residual_area_filepath = get_auxiliar_filepath(RESIDUAL_AREA_FILENAME)
    print()
    # Iterate PDB chains
    for c, chain in enumerate(protein_chains, 1):
        reprint(f' Calculating SAS for protein in chain {chain.name} ({c}/{chain_count})')
        # Run a SAS analysis only for protein in this specific chain
        # Convert the chain selection to a ndx file
        chain_selection = chain.get_selection()
        chain_protein_selection = chain_selection & protein_selection
        sasa_selection_name = f'chain_{chain.name}'
        sasa_ndx_selection = chain_protein_selection.to_ndx(sasa_selection_name)
        ndx_filename = get_auxiliar_filepath('.indices.ndx')
        with open(ndx_filename, 'w') as file:
            file.write(sasa_ndx_selection)
        # Set the main output filepath
        current_chain_sasa = get_auxiliar_filepath(f'.sasa_{pdb_id}_{chain.name}.xvg')
        # If not defined, then by default it creates a 'area.xvg' file where we are running the workflow
        run_gromacs(f'sasa -s {auxiliar_pdb_filepath} -oa {current_chain_sasa} -o {residual_area_filepath}\
            -n {ndx_filename} -surface {sasa_selection_name}', expected_output_filepath=current_chain_sasa)
        # Mine the sasa results (.xvg file)
        # Areas from excluded atoms are not recorded in the xvg file
        sasa = xvg_parse(current_chain_sasa, ['n', 'area', 'sd'])
        # Get the values we are interested in and make sure the number of values is as expected
        atom_numbers = sasa['n']
        atom_areas = sasa['area']
        if not len(atom_numbers) == len(atom_areas) == len(chain_protein_selection):
            raise ValueError(f'Protein selection in chain {chain.name} has {len(chain_protein_selection)} atoms but {len(atom_areas)} values were mined')
        # Restructure data by adding all atoms sas per residue
        protein_residues = structure.get_selection_residues(chain_protein_selection)
        sas_per_residues = {residue.index: 0.0 for residue in protein_residues}
        for atom_number, atom_area in zip(atom_numbers, atom_areas):
            atom_index = atom_number - 1
            atom = structure.atoms[atom_index]
            residue_index = atom.residue_index
            sas_per_residues[residue_index] += atom_area
        # Set the final knowledge data for this chain
        chain_knowledge_data = []
        # Set it residue-wise and only for protein residues
        for protein_residue in protein_residues:
            sas = sas_per_residues[protein_residue.index]
            chain_knowledge_data.append({
                'num': f'{protein_residue.number}{protein_residue.icode}',
                'type': protein_residue.name,
                # To make is standard with the rest of analyses we pass the results from nm² to A²
                # We also round the final values to thousands
                'sas': round_to_thousandths(sas * 100),
            })
        # Add the chain knowledge data to the overall knowledge data
        knowledge_data[chain.name] = chain_knowledge_data
        # Remove files which are no longer required
        os.remove(ndx_filename)
        os.remove(current_chain_sasa)
        os.remove(residual_area_filepath)
    # Remove the auxiliar file
    os.remove(auxiliar_pdb_filepath)
    return knowledge_data


def make_uniprot_to_pdb_map(
    pdb_structure: 'Structure',
    uniprots_ids: set[str],
    cache: 'Cache',
    database: Optional['Database'] = None,
) -> dict[str, list]:
    """Make a map from UniProt to PDB for the PDBe knowledge base integration."""
    uniprot_to_pdb_map = {}
    # Get all uniprot references
    uniprot_references = {}
    for uniprot_id in uniprots_ids:
        uniprot_reference = get_protein_reference(uniprot_id, cache, database)
        if uniprot_reference:
            uniprot_references[uniprot_id] = uniprot_reference
    # Find which uniprot id belongs to which chain in the original PDB id
    # Note that we have this information regarding the official PDB notation, but no the author notation
    # Iterate structure protein chains
    protein_selection = pdb_structure.select_protein()
    protein_chains = pdb_structure.get_selection_chains(protein_selection)
    for chain in protein_chains:
        pdb_sequence = normalize_protein_sequence(chain.get_sequence())
        # Find the best alignment match for this sequence
        matching_uniprot_id = None
        residue_numeration = None
        highest_score = 0
        # Iterate uniprot references
        for uniprot_id, uniprot_reference in uniprot_references.items():
            uniprot_sequence = normalize_protein_sequence(uniprot_reference['sequence'])
            # Compare sequences
            align_match = align(uniprot_sequence, pdb_sequence)
            # If there is no match then skip to the next uniprot reference
            if not align_match: continue
            sequence_map, align_score = align_match
            # If there was a previous match which was better then skip to the next uniprot reference
            if align_score <= highest_score: continue
            # If this is the best match so far then use its resiude numeration
            matching_uniprot_id = uniprot_id
            residue_numeration = sequence_map
            highest_score = align_score
        # There should be a valid residue numeration by now
        if residue_numeration is None:
            warn(f'Chain {chain.name} matches no UniProt id: {", ".join(uniprots_ids)}')
            continue
        # Now iterate residues in the chain
        for residue_chain_index, residue in enumerate(chain.residues):
            # Get the key of this residue in uniprot notation
            uniprot_number = residue_numeration[residue_chain_index]
            # If the residue is matching no residue number then skip
            # It means it is probably not a residue, but an ion, water, or something else
            if (uniprot_number is None): continue
            uniprot_key = f'{matching_uniprot_id}_{uniprot_number}'
            # Get the knowledge expected label
            pdb_label = f'{residue.number}{residue.icode}'
            # Set the value for this residue in the mpa, unless it is previously stablished by other
            # Theoretically it may happen that a PDB has two chains with the same UniProt id and region
            if uniprot_key not in uniprot_to_pdb_map:
                uniprot_to_pdb_map[uniprot_key] = [chain.name, pdb_label, residue.name]
    return uniprot_to_pdb_map
