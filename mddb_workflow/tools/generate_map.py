import sys
import json
import urllib.request
import numpy as np
import re

from mddb_workflow.utils.auxiliar import protein_residue_name_to_letter, RequestError, NoReferableException
from mddb_workflow.utils.auxiliar import DatabaseUnavailableError
from mddb_workflow.utils.auxiliar import InputError, warn, load_json, save_json, request_pdb_data, retry_request
from mddb_workflow.utils.cache import get_cached_function
from mddb_workflow.utils.constants import REFERENCE_SEQUENCE_FLAG, NO_REFERABLE_FLAG, NOT_FOUND_FLAG
from mddb_workflow.utils.constants import PROTEIN_RESIDUE_LETTERS, PROTEIN_REFERENCE_VERSION
from mddb_workflow.utils.file import File
from mddb_workflow.utils.blast import run_blastp
from mddb_workflow.resources.covid_variants import covid_spike_variants
from mddb_workflow.utils.type_hints import *


from Bio import Align
from Bio.Align import substitution_matrices, Alignment

# Set generic sequences which should be similar to known antibodies
REFERENCE_ANTIBODY_SEQUENCES = {
    # Single domain antibody
    # This sequence has been designed with the aid of DeepSeek
    # CDR regionds have been replaced by X
    'QVQLVESGGGLVQPGGSLRLSCAASXXXXXXXWYRQAPGKEREFVAXXXXXXRFTISRDNAKNTVYLQMNSLKPEDTAVYYCXXXXXXXXXXWGQGTQVTVSS'
}

# Save current stderr to further restore it
stderr_backup = sys.stderr
# Suppress stderr
# sys.stderr = None
# Import the function
# from Bio.SubsMat import MatrixInfo
# Restore stderr
# sys.stderr = stderr_backup


def add_leading_and_trailing_gaps(alignment: Alignment) -> Alignment:
    """Extend the alignment to the whole sequences, with the unaligned ends as gaps."""
    coords = alignment.coordinates

    # We need to add two columns on each side of the coordinates matrix.
    # The first column will always point to the start of the sequences,
    # hence filled with zeros.
    new_coords = np.zeros((2, coords.shape[1] + 4), dtype=int)

    # The last w column will always point to the end of sequences,
    # hence filled with the length of the respective sequences.
    target_len = len(alignment.sequences[0])
    query_len = len(alignment.sequences[1])
    last_col = np.array([target_len, query_len])
    new_coords[:, -1] = last_col

    # The middle columns will contain the original coordinates.
    new_coords[:, 2:-2] = coords

    # The second and one before last columns will point to the end of sequence,
    # with less unaligned positions.
    new_coords[:, 1] = coords[:, 0] - coords[:, 0].min()
    new_coords[:, -2] = coords[:, -1] + (last_col - coords[:, -1]).min()
    return Alignment(sequences=alignment.sequences, coordinates=new_coords)


def generate_protein_mapping(
    structure: 'Structure',
    protein_references_file: 'File',
    database: 'Database',
    remote: 'Remote',
    cache: 'Cache',
    register: 'Register',
    mercy: list[str] = [],
    input_protein_references: list | dict = [],
    pdb_ids: list[str] = [],
    local_blast: bool = False,
) -> list[dict]:
    """Map the structure aminoacids sequences against the Uniprot reference sequences.
    References are uniprot accession ids and they are optional.
    For each reference, align the reference sequence with the topology sequence.
    Chains which do not match any reference sequence will be blasted.
    Note that an internet connection is required to retireve the uniprot reference sequence.
    The blast runs remotely (NCBI) by default, which also requires an internet connection.
    If 'local_blast' is True, the blast runs locally against a Swiss-Prot database (downloaded
    on first use), which requires BLAST+ to be installed but no internet connection.
    NEVER FORGET: This system relies on the fact that topology chains are not repeated.

    This is a thin wrapper: all the logic lives in the ProteinMapper class below.
    It is kept as a module-level function with this exact signature because the Task
    machinery introspects it (getfullargspec) to inject Project/MD properties by name.
    """
    mapper = ProteinMapper(
        structure=structure,
        protein_references_file=protein_references_file,
        database=database,
        remote=remote,
        cache=cache,
        register=register,
        mercy=mercy,
        input_protein_references=input_protein_references,
        pdb_ids=pdb_ids,
        local_blast=local_blast,
    )
    return mapper.run()


class ProteinMapper:
    """Map structure aminoacid sequences against UniProt reference sequences.

    Reference candidates are gathered from several sources, tried in priority order:
    forced (inputs file) -> imported (references.json) -> remote project -> PDB ids -> blast.
    After each source contributes new candidates we re-run the matching and stop as soon
    as every protein chain has a reference.
    """

    def __init__(
        self,
        structure: 'Structure',
        protein_references_file: 'File',
        database: 'Database',
        remote: 'Remote',
        cache: 'Cache',
        register: 'Register',
        mercy: list[str] = [],
        input_protein_references: list | dict = [],
        pdb_ids: list[str] = [],
        local_blast: bool = False,
    ):
        self.structure = structure
        self.protein_references_file = protein_references_file
        self.database = database
        self.remote = remote
        self.cache = cache
        self.register = register
        self.mercy = mercy
        self.pdb_ids = pdb_ids
        self.local_blast = local_blast

        # Forced references must be list or dict
        # If it is none then we set it as an empty list
        if input_protein_references is None:
            input_protein_references = []
        # If forced references is a list of dictionaries then it means the input is wrongly formatted
        # This may happen since the inputs file is in YAML format, and a simple hyphen makes the difference
        # We can fix it from here anyway
        if type(input_protein_references) is list and len(input_protein_references) > 0 and type(input_protein_references[0]) is dict:
            input_protein_references = {k: v for fr in input_protein_references for k, v in fr.items()}
        self.input_protein_references = input_protein_references
        # Check if the forced references are strict (i.e. reference per chain, as a dictionary) or flexible (list of references)
        self.strict_references = type(input_protein_references) is dict
        # Check the "no referable" flag not to be passed when references are not strict
        if not self.strict_references and NO_REFERABLE_FLAG in input_protein_references:
            raise InputError(' The "no referable" flag cannot be passed in a list.'
                f' You must use a chain keys dictionary (e.g. {"A":"{NO_REFERABLE_FLAG}"})')

        # Store all the references which are got through this process
        # Note that not all references may be used at the end
        self.references = {}
        # For each input forced reference, get the reference sequence
        self.reference_sequences = {}
        # Local references imported from the references json file, if any
        self.imported_references = None
        # Structure chains, and the subset which are protein
        self.parsed_chains = []
        self.protein_parsed_chains = []
        # Save already tried alignments to not repeat the alignment further
        self.tried_alignments = {}

        # Cache wrappers for getters/logic which connect to the internet (or are otherwise expensive)
        self.cached_pdb_to_uniprot = get_cached_function(pdb_to_uniprot, cache)
        self.cached_blast = get_cached_function(run_blastp, cache)

    # -- Reference retrieval helpers --------------------------------------------------------------

    def get_reference(self, uniprot_accession: str) -> dict:
        """Given a uniprot accession, get the reference object.
        Try first asking to the MDposit database in case the reference exists already.
        If not, retrieve UniProt data and build the reference object.
        """
        # Check the current references
        reference = self.references.get(uniprot_accession, None)
        if reference:
            return reference
        # Check MDposit or get it from UniProt
        return get_protein_reference(uniprot_accession, self.cache, self.database)

    def add_reference(self, uniprot_id: str, check_isoforms: bool = True):
        """Given a uniprot id, add its reference to this list of available references.
        Get also the reference of every uniform.
        Build a new reference from the resulting uniprot.
        """
        reference = self.get_reference(uniprot_id)
        if reference is None: return
        # Save the current whole reference object
        self.reference_sequences[reference['uniprot']] = reference['sequence']
        self.references[reference['uniprot']] = reference
        # If the reference has isoforms then add all their references as well
        if not check_isoforms: return
        isoforms = reference.get('isoforms', None)
        if not isoforms: return
        for isoform_uniprot_id in isoforms:
            self.add_reference(isoform_uniprot_id, check_isoforms=False)

    # -- Chain collection -------------------------------------------------------------------------

    def _import_local_references(self):
        """Import local references, in case the references json file already exists.
        DANI: This may not be run anymore.
        """
        if not self.protein_references_file.exists:
            return
        self.imported_references = import_references(self.protein_references_file)
        # Append the imported references to the overall references pool
        for k, v in self.imported_references.items():
            self.references[k] = v

    def _collect_protein_chains(self):
        """Get the structure chain sequences and find out which chains are protein."""
        self.parsed_chains = self.structure.get_parsed_chains()
        self.protein_parsed_chains = []
        for chain_data in self.parsed_chains:
            sequence = chain_data['sequence']
            if next((letter for letter in sequence if letter != 'X'), None):
                chain_data['match'] = {'ref': None, 'map': None, 'score': 0}
                self.protein_parsed_chains.append(chain_data)

    # -- Matching ---------------------------------------------------------------------------------

    def match_sequences(self) -> bool:
        """Try to match all protein sequences with the available reference sequences.
        In case of match, objects in the 'protein_parsed_chains' list are modified by adding the result.
        Finally, return True if all protein sequences were matched with the available reference sequences or False if not.
        """
        self._align_chains_to_references()
        self._print_reference_summary()
        # Export already matched references
        export_references(self.protein_parsed_chains, self.protein_references_file)
        # Finally, return True if all protein sequences were matched with the available reference sequences or False if not
        allright = all([chain_data['match']['ref'] for chain_data in self.protein_parsed_chains])
        # If we match all chains then make sure there is no forced reference missing which did not match
        # Otherwise stop here and force the user to remove these forced uniprot ids from the inputs file
        # WARNING: Although we could move on it is better to stop here and warn the user to prevent a future silent problem
        if allright and self.input_protein_references:
            self._check_forced_references_matched()
        return allright

    def _align_chains_to_references(self):
        """For each protein chain, align the available reference sequences and keep the best match."""
        # Track each chain-reference alignment match and keep the score of successful alignments
        # Now for each structure sequence, align all reference sequences and keep the best alignment (if it meets the minimum)
        for chain_data in self.protein_parsed_chains:
            chain = chain_data['name']
            chain_tried_alignments = self.tried_alignments[chain]
            # In case references are forced per chain check if there is a reference for this chain and match according to this
            if self.strict_references:
                # Get the forced specific chain for this sequence, if any
                forced_reference = self.input_protein_references.get(chain, None)
                if forced_reference:
                    # If the chain has a specific forced reference then we must align it just once
                    # Skip this process in further matches
                    if chain_data['match']['ref']:
                        continue
                    # In case the forced reference is the "no referable" flag
                    # Thus it has no reference sequence and we must not try to match it
                    # Actually, any match would be accidental and not correct
                    if forced_reference == NO_REFERABLE_FLAG:
                        chain_data['match'] = {'ref': NO_REFERABLE_FLAG}
                        continue
                    # In case the forced reference is the "not found" flag
                    # This should not happend but we may be using references as forced references, so just in case
                    if forced_reference == NOT_FOUND_FLAG:
                        chain_data['match'] = {'ref': NOT_FOUND_FLAG}
                        continue
                    # Get the forced reference sequence and align it to the chain sequence in order to build the map
                    reference_sequence = self.reference_sequences[forced_reference]
                    print(f' Aligning chain {chain} with {forced_reference} reference sequence')
                    align_results = align(reference_sequence, chain_data['sequence'])
                    # The align must match or we stop here and warn the user
                    if not align_results:
                        raise InputError(f'Forced reference {chain} -> {forced_reference} does not match in sequence')
                    sequence_map, align_score = align_results
                    reference = self.references[forced_reference]
                    chain_data['match'] = {'ref': reference, 'map': sequence_map, 'score': align_score}
                    continue
            # If the chain has already a match and this match is among the forced references then stop here
            # Forced references have priority and this avoids having a match with a not forced reference further
            # Same behaviour if the match is with an unreferable sequence
            if chain_data['match']['ref'] and (chain_data['match']['ref'] == NO_REFERABLE_FLAG
                or chain_data['match']['ref'] == NOT_FOUND_FLAG
                or chain_data['match']['ref']['uniprot'] in self.input_protein_references):
                continue
            # Iterate over the different available reference sequences
            for uniprot_id, reference_sequence in self.reference_sequences.items():
                # If this alignment has been tried already then skip it
                if uniprot_id in chain_tried_alignments:
                    continue
                # Align the structure sequence with the reference sequence
                # NEVER FORGET: This system relies on the fact that topology chains are not repeated
                print(f' Aligning chain {chain} with {uniprot_id} reference sequence')
                align_results = align(reference_sequence, chain_data['sequence'])
                self.tried_alignments[chain].append(uniprot_id)  # Save the alignment try, no matter if it works or not
                if not align_results:
                    continue
                # In case we have a valid alignment, check the alignment score is better than the current reference score (if any)
                sequence_map, align_score = align_results
                current_reference = chain_data['match']
                # IMPORTANT: It is normal having multiple alignments with identical score, due to isoforms
                # We want the original reference to prevail if has identical score with isoforms
                # The original reference goes always first, so we must stop here if the score is the same
                if current_reference['score'] >= align_score:
                    continue
                # If the match is a 'no referable' exception then set a no referable flag
                if isinstance(uniprot_id, NoReferableException):
                    chain_data['match'] = {'ref': NO_REFERABLE_FLAG, 'map': sequence_map, 'score': align_score}
                    continue
                # Proceed to set the corresponding reference otherwise
                reference = self.references[uniprot_id]
                # If the alignment is better then we impose the new reference
                chain_data['match'] = {'ref': reference, 'map': sequence_map, 'score': align_score}

    def _print_reference_summary(self):
        """Log a summary of the current chain -> reference matching."""
        print(' Protein reference summary:')
        for chain_data in self.parsed_chains:
            name = chain_data['name']
            match = chain_data.get('match', None)
            if not match:
                print(f'   {name} -> Not protein')
                continue
            reference = chain_data['match'].get('ref', None)
            if not reference:
                print(f'   {name} -> ¿?')
                continue
            if reference == NO_REFERABLE_FLAG:
                print(f'   {name} -> No referable')
                continue
            if reference == NOT_FOUND_FLAG:
                print(f'   {name} -> Not found')
                continue
            uniprot_id = reference['uniprot']
            print(f'   {name} -> {uniprot_id}')

    def _check_forced_references_matched(self):
        """Make sure every forced reference ended up matching some protein sequence.
        Otherwise stop here and force the user to remove these forced uniprot ids from the inputs file.
        """
        # Get forced uniprot ids
        forced_uniprot_ids = set(list(self.input_protein_references.values()) if self.strict_references else self.input_protein_references)
        forced_uniprot_ids -= {NOT_FOUND_FLAG, NO_REFERABLE_FLAG}
        # forced_uniprot_ids.remove(NO_REFERABLE_FLAG)
        # forced_uniprot_ids.remove(NOT_FOUND_FLAG)
        # Get matched uniprot ids
        matched_references = [chain_data['match']['ref'] for chain_data in self.protein_parsed_chains]
        matched_uniprot_ids = set([ref['uniprot'] for ref in matched_references if type(ref) == dict])
        # Isoforms of the forced references are aligned too and may score better than the canonical sequence
        # A chain matching an isoform (e.g. P12345-2) is then a match of its entry (P12345)
        matched_uniprot_ids |= {uniprot_id.split('-')[0] for uniprot_id in matched_uniprot_ids}
        # Check the difference
        unmatched_uniprot_ids = forced_uniprot_ids - matched_uniprot_ids
        if len(unmatched_uniprot_ids) > 0:
            log = ', '.join(unmatched_uniprot_ids)
            raise InputError(f'Some forced references were not matched with any protein sequence: {log}\n'
                '  Please remove them from the inputs file')

    # -- Reference sources (tried in priority order) ----------------------------------------------

    def _load_forced_references(self) -> bool:
        """Load the references forced through the inputs file. Return True if matching should be attempted."""
        if not self.input_protein_references:
            return False
        forced_uniprot_ids = list(self.input_protein_references.values()) if self.strict_references else self.input_protein_references
        for uniprot_id in forced_uniprot_ids:
            # If instead of a uniprot id there is a 'no referable' flag then we skip this process
            if uniprot_id == NO_REFERABLE_FLAG:
                continue
            # If instead of a uniprot id there is a 'not found' flag then we skip this process
            # This should not happend but we may be using references as forced references, so just in case
            if uniprot_id == NOT_FOUND_FLAG:
                continue
            # If reference is already in the list (i.e. it has been imported) then skip this process
            reference = self.references.get(uniprot_id, None)
            if reference:
                self.reference_sequences[uniprot_id] = reference['sequence']
                continue
            # Find the reference data for the given uniprot id
            self.add_reference(uniprot_id)
        # Now that we have all forced references data perform the matching
        print(' Using forced references from the inputs file')
        return True

    def _load_imported_references(self) -> bool:
        """Add references imported from references.json to the matchable pool.
        It was not done before since we want forced references to have priority.
        Return True if any new reference was added and matching should be attempted.
        """
        if not self.imported_references:
            return False
        need_rematch = False
        for uniprot_id, reference in self.imported_references.items():
            # If the imported reference has been aligned already (i.e. it was a forced reference)
            if uniprot_id in self.reference_sequences:
                continue
            # Otherwise, include it
            need_rematch = True
            self.reference_sequences[uniprot_id] = reference['sequence']
        if need_rematch:
            print(' Using references imported from references.json')
        return need_rematch

    def _load_remote_references(self) -> bool:
        """Import remote references, in case we have a project id.
        Return True if any new reference was added and matching should be attempted.
        """
        if not self.remote:
            return False
        need_rematch = False
        # Get remote references
        remote_references = self.remote.project_data['metadata']['REFERENCES']
        # If there are no referables we will have to make a bit of extra work
        if NO_REFERABLE_FLAG in remote_references:
            # Get the remote standard topology
            topology = self.remote.get_standard_topology()
            # Find which chain is the no referable
            # Even if multiple chains are no referable, the reference will be only one
            topology_references = topology['references']
            no_referable_reference_index = next((
                index for index, reference in enumerate(topology_references)
                if reference == NO_REFERABLE_FLAG), None)
            if no_referable_reference_index is None:
                raise RuntimeError(f'Data inconsistency in project {self.remote.accession}:\n'
                    ' Metadata references include "noref" while the topology has none.')
            # Get all residues which are flagged as no referable
            residue_references = topology['residue_reference_indices']
            reference_residue_indices = [
                residue_index for residue_index, reference_index in enumerate(residue_references)
                if reference_index == no_referable_reference_index]
            # Classify these residues in the different chains they belong to
            topology_residue_chains_indices = topology['residue_chain_indices']
            chain_residue_indices = {}
            for residue_index in reference_residue_indices:
                chain_index = topology_residue_chains_indices[residue_index]
                current_chain = chain_residue_indices.get(chain_index, [])
                if len(current_chain) == 0:
                    chain_residue_indices[chain_index] = current_chain
                current_chain.append(residue_index)
            # Get the amino-acid sequence of every no referable chain and add it to the references
            topology_residue_names = topology['residue_names']
            for residue_indices in chain_residue_indices.values():
                residue_names = [topology_residue_names[index] for index in residue_indices]
                residue_letters = [protein_residue_name_to_letter(name) for name in residue_names]
                chain_sequence = ''.join(residue_letters)
                no_referable_exception = NoReferableException(chain_sequence)
                self.reference_sequences[no_referable_exception] = chain_sequence
            need_rematch = True
        # Iterate remote references
        for uniprot_id in remote_references:
            # If the imported reference has been aligned already (i.e. it was a forced reference)
            if uniprot_id in self.reference_sequences: continue
            # Skip the no referable flag, which has been handled already
            if uniprot_id == NO_REFERABLE_FLAG: continue
            need_rematch = True
            self.add_reference(uniprot_id)
        if need_rematch:
            print(f' Using references from remote project {self.remote.accession}')
        return need_rematch

    def _load_pdb_references(self) -> bool:
        """Retrieve all uniprot ids associated to the input pdb ids, if any.
        Return True if any PDB reference was found and matching should be attempted.
        """
        if not self.pdb_ids:
            return False
        # Track if we added any reference
        any_pdb_reference = False
        for pdb_id in self.pdb_ids:
            # Ask PDB
            uniprot_ids = self.cached_pdb_to_uniprot(pdb_id)
            if uniprot_ids: any_pdb_reference = True
            # Iterate UniProt ids we just found
            for uniprot_id in uniprot_ids:
                # If this is not an actual UniProt, but a no referable exception, then handle it
                # We must find the matching sequence and set the corresponding chain as no referable
                if isinstance(uniprot_id, NoReferableException):
                    self.reference_sequences[uniprot_id] = uniprot_id.sequence
                    continue
                # Build a new reference from the resulting uniprot
                self.add_reference(uniprot_id)
        # If we found any reference from our search in the PDB then try to match every chain again
        pdb_ids_label = ', '.join(self.pdb_ids)
        if any_pdb_reference:
            print(f' Using references related to PDB ids from the inputs file: {pdb_ids_label}')
        else:
            print(f' Failed to find any reference related to PDB ids from the inputs file: {pdb_ids_label}')
        return any_pdb_reference

    def _match_via_blast(self) -> bool:
        """Last resort: run a blast with each orphan chain sequence, re-matching after each hit.
        Return True if all protein chains ended up matched.
        """
        # If there are still any chain which is not matched with a reference then we need more references
        # To get them, we run a blast with each orphan chain sequence
        for chain_data in self.protein_parsed_chains:
            # Skip already references chains
            if chain_data['match']['ref']: continue
            # Get the chain sequence
            sequence = chain_data['sequence']
            # Run the blast
            uniprot_id = self.cached_blast(sequence, self.local_blast)
            if not uniprot_id:
                chain_data['match'] = {'ref': NOT_FOUND_FLAG}
                continue
            # Build a new reference from the resulting uniprot
            self.add_reference(uniprot_id)
            # If we have every protein chain matched with a reference already then we stop here
            print(' Using references from blast')
            if self.match_sequences():
                return True
        return False

    def _handle_unmatched_chains(self):
        """At this point we should have matched all sequences.
        If not, kill the process unless mercy was given.
        """
        unmatched_chains = [chain_data['name']
                            for chain_data in self.protein_parsed_chains
                            if chain_data['match']['ref'] == NOT_FOUND_FLAG or chain_data['match']['ref'] is None]
        must_be_killed = REFERENCE_SEQUENCE_FLAG not in self.mercy
        if must_be_killed:
            raise InputError(f'BLAST failed to find a matching reference sequence for chains: {", ".join(unmatched_chains)}.\n'
                ' If your system has antibodies or synthetic constructs please consider marking these chains as "no referable" in the inputs file:\n'+
                f'\t- forced_references:\n\t\t{unmatched_chains[0]}: noref\n' +
                ' If your system has exotic proteins whose sequences are not found in the Swiss-Prot database you may force non-curated UniProt ids.\n' +
                ' If your system has very exotic proteins whose sequence are not in UniProt you can use the "--mercy refseq" flag to skip this error.')
        warn('BLAST failed to find a matching reference sequence for at least one protein sequence')
        self.register.add_warning(REFERENCE_SEQUENCE_FLAG, 'There is at least one protein region which is not mapped to any reference sequence')

    # -- Orchestration ----------------------------------------------------------------------------

    def run(self) -> list[dict]:
        """Run the whole mapping pipeline and return the protein parsed chains."""
        # Remove previous warnings, if any
        self.register.remove_warnings(REFERENCE_SEQUENCE_FLAG)
        # Import local references, in case the references json file already exists
        self._import_local_references()
        # Collect protein chains from the structure
        self._collect_protein_chains()
        # If there are no protein sequences then there is no need to map anything
        if len(self.protein_parsed_chains) == 0:
            print(' There are no protein sequences')
            return self.protein_parsed_chains
        # Save already tried alignments to not repeat the alignment further
        self.tried_alignments = {chain_data['name']: [] for chain_data in self.protein_parsed_chains}

        # Reference sources are tried in priority order.
        # After each source adds candidate references we re-run matching and
        # stop as soon as every protein chain has a reference.
        # Forced references go first so they have priority over the rest.
        reference_sources = [
            self._load_forced_references,
            self._load_imported_references,
            self._load_remote_references,
            self._load_pdb_references,
        ]
        # Iterate until all sequences are matched or all sources have been tried
        for load_source in reference_sources:
            if load_source() and self.match_sequences():
                return self.protein_parsed_chains

        # Blast is the last resort: it is done per orphan chain, re-matching after each hit
        if self._match_via_blast():
            return self.protein_parsed_chains

        # At this point we should have matched all sequences; deal with those we could not
        self._handle_unmatched_chains()
        return self.protein_parsed_chains


def export_references(mapping_data: list, protein_references_file: 'File'):
    """Export reference objects data to a json file.
    This file is used by the loader to load new references to the database.
    Note that all references are saved to this json file, even those which are already in the database.
    It is the loader who is the responsible to check which references must be loaded and which ones are loaded already.
    Note that mapping data (i.e. which residue belongs to each reference) is not saved.
    """
    final_references = []
    final_uniprots = []
    for data in mapping_data:
        match = data['match']
        ref = match['ref']
        if not ref or ref == NO_REFERABLE_FLAG or ref == NOT_FOUND_FLAG:
            continue
        uniprot = ref['uniprot']
        if uniprot in final_uniprots:
            continue
        final_references.append(ref)
        final_uniprots.append(uniprot)
    # If there are no references to exported then do not egenrate the json file
    if len(final_references) == 0:
        return
    # Write references to a json file
    save_json(final_references, protein_references_file.path, indent=4)


def import_references(protein_references_file: 'File') -> dict:
    """Import reference json file so we do not have to rerun this process every time."""
    print(' Importing references from ' + protein_references_file.path)
    # Read the file
    file_content = load_json(protein_references_file.path)
    # Format data as the process expects to find it
    references = {}
    for reference in file_content:
        uniprot = reference['uniprot']
        references[uniprot] = reference
    return references


# AGUS: Necesitamos que la secuencia de aa alineada tenga gaps identificados con guiones y pairwaise2 (biopython < 1.80) no lo hace
# AGUS: Para actualizar a biopython >= 1.80 pairwaise2 ya no existe y no podemos obtener el mismo outoput que necesitábamos
# AGUS: Esta función parece resolver el problema: https://github.com/biopython/biopython/issues/4769
# Set the aligner
aligner = Align.PairwiseAligner(mode='local')
AMBIGUOUS_RESIDUE_LETTERS = str.maketrans('BZJ', 'XXX')
aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")
aligner.open_gap_score = -10
aligner.extend_gap_score = -0.5


def align(ref_sequence: str, new_sequence: str, verbose: bool = False) -> Optional[tuple[list, float]]:
    """Align two aminoacid sequences.

    Return a list with the reference residue numbers, starting at 1 (values)
    which match each new sequence residues indexes (indexes)
    Residues which are not in the reference (e.g. tags) have no number (None)
    Return also the score of the alignment
    Return None when there is not valid alignment at all
    Set verbose = True to see a visual summary of the sequence alignments in the logs.

    """
    if verbose: print('- REFERENCE\n' + ref_sequence + '\n- NEW\n' + new_sequence)

    # If the new sequence is all 'X' stop here, since this would make the alignment infinite
    # Then an array filled with None is returned
    if all([letter == 'X' for letter in new_sequence]):
        return None

    ref_sequence = ref_sequence.translate(AMBIGUOUS_RESIDUE_LETTERS)
    new_sequence = new_sequence.translate(AMBIGUOUS_RESIDUE_LETTERS)

    # Make sure all characters in both sequences belong to valid aminoacids or are X
    # Otherwise stop here because the aligner will complain -> e.g. sequences containing 'U'
    ref_seq_non_alphabet_letter = next((letter for letter in ref_sequence if letter not in PROTEIN_RESIDUE_LETTERS), None)
    if ref_seq_non_alphabet_letter is not None:
        raise ValueError(f'Found non supported letter ({ref_seq_non_alphabet_letter}) in reference sequence: {ref_sequence}')
    new_seq_non_alphabet_letter = next((letter for letter in new_sequence if letter not in PROTEIN_RESIDUE_LETTERS), None)
    if new_seq_non_alphabet_letter is not None:
        raise ValueError(f'Found non supported letter ({new_seq_non_alphabet_letter}) in new sequence: {new_sequence}')

    # Return the new sequence as best aligned as possible with the reference sequence
    # alignments = pairwise2.align.localds(ref_sequence, new_sequence, MatrixInfo.blosum62, -10, -0.5)
    # DANI: Habría que hacerlo de esta otra forma según el deprecation warning (arriba hay más código)
    # DANI: El problema es que el output lo tiene todo menos la sequencia en formato alienada
    # DANI: i.e. formato '----VNLTT' (con los gaps identificados con guiones), que es justo el que necesito
    # Actualized code for biopython >= 1.80
    alignments = aligner.align(ref_sequence, new_sequence)

    # In case there are no alignments it means the current chain has nothing to do with this reference
    # Then an array filled with None is returned
    if len(alignments) == 0:
        return None

    # Several alignments may be returned, specially when it is a difficult or impossible alignment
    # Output format example: '----VNLTT'
    best_alignment = alignments[0]
    best_alignment_with_gaps = add_leading_and_trailing_gaps(best_alignment)
    # Extract the allignment sequences
    # aligned_ref, aligned_sequence = best_alignment_with_gaps.sequences
    aligned_ref = best_alignment_with_gaps[0]
    aligned_sequence = best_alignment_with_gaps[1]
    # Obtain the score of the alignment
    score = best_alignment.score
    # Calculate the normalized score
    normalized_score = score / len(new_sequence)
    # Make it beautiful for the logs
    beautiful_normalized_score = round(normalized_score * 100) / 100

    # If the normalized score does not reaches the minimum we consider the alignment is not valid
    # It may happen when the reference goes for a specific chain but we must map all chains
    # This 1 has been found experimentally
    # Non maching sequence may return a 0.1-0.3 normalized score
    # Matching sequence may return >4 normalized score
    if normalized_score < 2:
        if verbose: print(f'    Not valid alignment -> Normalized score = {beautiful_normalized_score}')
        return None

    # Tell the user about the success
    if verbose: print(f'    Valid alignment -> Normalized score = {beautiful_normalized_score}')

    # Match each residue
    aligned_mapping = []
    aligned_index = 0
    # Count reference residues, since positions in the alignment also include gaps in the reference
    # WARNING: Counts start at 1, not 0, as uniprot residue counts do
    reference_number = 0
    for position, (reference_letter, letter) in enumerate(zip(aligned_ref, aligned_sequence)):
        if reference_letter != '-': reference_number += 1
        # Guions are skipped
        if letter == '-':
            continue
        # Get the current residue of the new sequence
        equivalent_letter = new_sequence[aligned_index]
        if not letter == equivalent_letter:
            raise RuntimeError(f'Something was wrong at position {position} :S')
        # 'X' residues cannot be mapped since reference sequences should never have any 'X'
        if letter == 'X':
            aligned_mapping.append(None)
            aligned_index += 1
            continue
        # Residues which are not in the reference have no number
        # Otherwise add the equivalent reference number to the mapping
        aligned_mapping.append(None if reference_letter == '-' else reference_number)
        aligned_index += 1

    return aligned_mapping, normalized_score


def normalize_protein_sequence(sequence: str) -> str:
    """Given a protein sequence, make sure al letters ar standard aminoacids. Replace anything else with X."""
    # WARNING: some PDB polymers/chains may have a "special" sequence
    # It may combine one-letter code with 2/3-letter code in parenthesis
    # These are special aminoacids or other type of residues such as nucleotides
    # e.g. 5JMO, entity 3 -> (DKA)RVK(AR7)(0QE)
    # e.g. 6ME2, entity 1 -> ... DRYLYI(YCM)HSLKYD ...
    # e.g. nucleic acids -> (DC)(DA)(DA)(DC)(DC)(DG)(DC)(DA)(DA)(DC)
    # We simply replace these special residues by X in the sequence
    normalized_sequence = re.sub(r'\([0-9A-Z]{2,3}\)', 'X', sequence)
    # Also, single letters aimed for nucleic acids with no amino acid equivalent must be removed
    # Otheriwse they will make the aligner fail -> e.g. 'U'
    # Also you may encounter non-standard letters in UniProt, although this is not usual
    # e.g. P02678 -> letter 'B'
    sequence_letters = set(normalized_sequence)
    for letter in sequence_letters:
        if letter not in PROTEIN_RESIDUE_LETTERS:
            normalized_sequence = normalized_sequence.replace(letter, 'X')
    return normalized_sequence


def get_protein_reference(
    uniprot_accession: str,
    cache: 'Cache',
    database: Optional['Database'] = None,
) -> Optional[dict]:
    """Given a uniprot accession, get the reference object.
    Try first asking to the MDposit database in case the reference exists already.
    If not, retrieve UniProt data and build the reference object.
    """
    # Check MDposit
    if database:
        cached_get_database_reference = get_cached_function(database.get_reference_data, cache)
        try:
            reference = cached_get_database_reference('proteins', uniprot_accession)
        # If the database is not available then the reference will be generated again
        except DatabaseUnavailableError:
            reference = None
        if reference:
            return reference
    # Get it from UniProt
    cached_get_uniprot_reference = get_cached_function(get_uniprot_reference, cache)
    return cached_get_uniprot_reference(uniprot_accession)


# The EBI Proteins API answers server errors (e.g. 503) for a few minutes now and then
# Keep trying for about 8 minutes (15 + 30 + 60 + 120 + 240 seconds) before giving up
@retry_request(max_retries=6, retry_delay=15.0)
def read_uniprot_response(request: urllib.request.Request) -> dict:
    """Send a request to the UniProt API and parse its response."""
    with urllib.request.urlopen(request) as response:
        return json.loads(response.read().decode("utf-8"))


def get_uniprot_reference(uniprot_accession: str) -> Optional[dict]:
    """Given a uniprot accession, use the uniprot API to request its data and then mine what is needed for the database."""
    # Request Uniprot
    request_url = 'https://www.ebi.ac.uk/proteins/api/proteins/' + uniprot_accession
    parsed_response = None
    request = urllib.request.Request(request_url)
    # One day the API was returning a 'Secure Connection Failed' error and this header fixed the problem
    request.add_header('Referer', 'https://www.uniprot.org/')
    try:
        parsed_response = read_uniprot_response(request)
    # If the accession is not found in UniProt then the id is not valid
    except urllib.error.HTTPError as error:
        if error.code == 404:
            warn('Cannot find UniProt entry for accession ' + uniprot_accession)
            return None
        print('Error when requesting ' + request_url)
        raise RequestError(f'Something went wrong with the Uniprot request (error {error.code})')
    except Exception as error:
        print('Error when requesting ' + request_url)
        raise RequestError(f'Something went very wrong with the Uniprot request ({str(error)})')
    # If we have not a response at this point then it may mean we are trying to access an obsolete entry (e.g. P01607)
    if parsed_response == None:
        warn('Cannot find UniProt entry for accession ' + uniprot_accession)
        return None
    # Get the full protein name
    protein_data = parsed_response['protein']
    protein_name_data = protein_data.get('recommendedName', None)
    # DANI: It is possible that the 'recommendedName' is missing if it is not a reviewed UniProt entry
    if not protein_name_data:
        warn(f'The UniProt accession {uniprot_accession} is missing the recommended name. You should consider changing the reference.')
        protein_name_data = protein_data.get('submittedName', None)[0]
    if not protein_name_data:
        raise ValueError('Unexpected structure in UniProt response for accession ' + uniprot_accession)
    protein_name = protein_name_data['fullName']['value']
    # Get the gene names as a single string
    gene_names = []
    # WARNING: Some uniprot entries are missing gene names (e.g. P00718)
    # WARNING: Some uniprot entries have names in non-canonical keys (e.g. orfNames, olnNames)
    #       These names are not shown event in the uniprot web page so we also skip them
    genes = parsed_response.get('gene', [])
    for gene in genes:
        gene_name = gene.get('name', None)
        if not gene_name:
            continue
        gene_names.append(gene_name['value'])
    gene_names = ', '.join(gene_names) if len(gene_names) > 0 else None
    # Get the organism name
    organism = parsed_response['organism']['names'][0]['value']
    # Get the aminoacids sequence
    sequence = parsed_response['sequence']['sequence']
    if sequence:
        sequence = normalize_protein_sequence(sequence)
    # Get interesting regions to be highlighted in the client
    domains = []
    # WARNING: Some uniprot entries are missing features (e.g. O27908)
    features = parsed_response.get('features', [])
    # Get comments data which may be useful to further build domain descriptions
    comments_data = parsed_response.get('comments', None)
    # There are many types of features but in this case we will focus on domanins and similar
    target_types = ['CHAIN', 'REGION', 'DOMAIN', 'MOTIF', 'SITE']
    for feature in features:
        # Skip features of other types
        if feature['type'] not in target_types:
            continue
        # Get the domain name
        name = feature['description']
        # Build the domain description from the coments data
        description = None
        if comments_data:
            comments = [comment for comment in parsed_response['comments'] if name == comment.get('molecule', None)]
            comment_text = []
            for comment in comments:
                if not comment.get('text', False): continue
                text = comment.get('text', None)
                if text is None: raise ValueError('Unexpected UniProt response format: no text in comment')
                # DANI: el comment 'text' casi siempre es una lista
                # DANI: solo tengo constancia de una vez en que era un string directamente
                # DANI: en uno de los comentarios de https://www.ebi.ac.uk/proteins/api/proteins/Q15465
                if type(text) is str: comment_text.append(text)
                elif type(text) is list: comment_text.append(text[0]['value'])
                else: raise ValueError('Unexpected UniProt response format: text in comment is neither str or list')
            description = '\n\n'.join(comment_text)
        # Set the domain selection
        # The domain 'begin' and 'end' values may include non-numeric symbols such as '~', '>' or '<'
        # These values are usually ignored or replaced by '?' in the UniProt web client
        # There may be not numeric value at all (e.g. Q99497)
        # In these cases uniprot shows the domain but it does not allow to use its functionallities
        # e.g. you can not blast using the domain sequence
        # It makes not sense having a domain with unkown range to me so we skip these domains
        begin = feature['begin'].replace('~', '').replace('>', '').replace('<', '')
        end = feature['end'].replace('~', '').replace('>', '').replace('<', '')
        if begin == '' or end == '':
            continue
        selection = begin + '-' + end
        # If we already have a domain with the same name then join both domains
        # For instance, you may have several repetitions of the 'Disordered' region
        already_existing_domain = next((domain for domain in domains if domain['name'] == name), None)
        if already_existing_domain:
            already_existing_domain['selection'] += ', ' + selection
            continue
        # Otherwise, create a new domain
        domain = {
            'name': name,
            'selection': selection
        }
        # Add a description only if we succesfully mined it
        # Note that only features tagged as CHAIN have comments (not sure about this)
        if description:
            domain['description'] = description
        # Add the new domain to the list
        domains.append(domain)
    # Mine protein functions from Gene Ontology references
    # Get database references. It may no exist in some uniprot entries (e.g. P04058)
    db_references = parsed_response.get('dbReferences', [])
    # Get references from Gene Ontology (GO) only
    go_references = [ref for ref in db_references if ref['type'] == 'GO']
    # A Gene Ontology entry may be one of three types:
    # Cellular Component (C), Molecular Function (F) and Biological Process (P)
    # In this case we are interested in protein function only so we will keep those with the 'F' header
    functions = [ref['properties']['term'][2:] for ref in go_references if ref['properties']['term'][0:2] == 'F:']
    # Get a list of isoforms
    isoforms = None
    if comments_data:
        isoforms_comment = next((comment for comment in comments_data if comment['type'] == 'ALTERNATIVE_PRODUCTS'), None)
        if isoforms_comment:
            isoforms = [isoform['ids'][0] for isoform in isoforms_comment['isoforms']]
    # Set the final reference to be uploaded to the database
    return {
        'name': protein_name,
        'gene': gene_names,
        'organism': organism,
        'uniprot': uniprot_accession,
        'sequence': sequence,
        'domains': domains,
        'functions': functions,
        'isoforms': isoforms,
        'version': PROTEIN_REFERENCE_VERSION,
    }


def pdb_to_uniprot(pdb_id: str) -> list[str | NoReferableException]:
    """Given a pdb Id, get its uniprot id (e.g. 6VW1 -> Q9BYF1, P0DTC2, P59594)."""
    # Set the request query
    query = '''query ($id: String!) {
        entry(entry_id: $id) {
            struct_keywords {
                pdbx_keywords
            }
            polymer_entities {
                rcsb_polymer_entity_container_identifiers { uniprot_ids }
                rcsb_entity_source_organism { scientific_name }
                entity_poly { pdbx_seq_one_letter_code }
            }
        }
    }'''
    # Request PDB data
    parsed_response = request_pdb_data(pdb_id, query)
    # The response may be None
    # e.g. an obsolete entry with no replacement
    if parsed_response is None: return []
    # Check if it is a "de novo protein" according to the entry keywords
    de_novo_protein = False
    structure_keywords = parsed_response['struct_keywords']
    if structure_keywords:
        pdb_keywords = structure_keywords.get('pdbx_keywords', None)
        if pdb_keywords == 'DE NOVO PROTEIN':
            de_novo_protein = True
    # Mine data
    uniprot_ids = []
    # WARNING: Polymers do not come in the same order than in PDB
    # WARNING: You will not know the entity number by enumerating them
    for polymer in parsed_response['polymer_entities']:
        # Get the aminoacids sequence of this polymer (or chain)
        entity = polymer.get('entity_poly', None)
        sequence = entity.get('pdbx_seq_one_letter_code', None) if entity else None
        if sequence:
            sequence = normalize_protein_sequence(sequence)
        # Get the uniprot ids associated to this polymer (or chain)
        identifier = polymer['rcsb_polymer_entity_container_identifiers']
        uniprots = identifier.get('uniprot_ids', None)
        # If there are not UniProt ids in this entity then it may be no referable
        # If we have a no referable entity then we must return an exception with its sequence
        # Beware that nucleic acids also fall in this section
        if not uniprots:
            # If this polymer, whatever it is, has not sequence then there is nothing we can do
            if not sequence: continue
            # Nueclic acid sequences should be all X at this point
            if all(letter == 'X' for letter in sequence): continue
            # Get the organisms
            organisms = polymer.get('rcsb_entity_source_organism', None)
            # Some synthetic constructs may have not defined organisms at all -> e.g. 3H11, entity 3
            if not organisms:
                uniprot_ids.append(NoReferableException(sequence))
                continue
            # Get scientific names in lower caps since sometimes they are all upper caps
            scientific_names = set(
                [(organism.get('scientific_name') or '').lower() for organism in organisms])
            # A synthetic construct may have a null scientific name -> e.g. 1LQ7
            if len(scientific_names) == 1 and '' in scientific_names:
                uniprot_ids.append(NoReferableException(sequence))
                continue
            # Some synthetic construct have an object with an empty scientific name -> e.g. 1LQ7
            # If we have a synthetic construct then flag the sequence as no referable
            if 'synthetic construct' in scientific_names:
                uniprot_ids.append(NoReferableException(sequence))
                continue
            # However some synthetic constructs may have an organism: the expression organism
            # e.g. 1P68 -> Escherichia Coli
            # If we reach this point but the whole entry is marked as a de novo protein then
            # we make the assumtion that this chain/polymer is synthetic
            if de_novo_protein:
                uniprot_ids.append(NoReferableException(sequence))
                continue
            # Check if the sequence of this chain may belong to an antibody
            print(' Could this be an antibody?')
            is_antibody = False
            for reference_sequence in REFERENCE_ANTIBODY_SEQUENCES:
                if align(reference_sequence, sequence):
                    is_antibody = True
                    break
            print(f'  I guess it {"is" if is_antibody else "is not"} an antibody')
            # If so, the also set this chain as no referable since antibodies have no UniProt id
            if is_antibody:
                uniprot_ids.append(NoReferableException(sequence))
                continue
            # If we did not fall in any of the previous sections then continue
            continue
        # If we have multiple uniprots in a single entity then we skip them
        # Note tha they belong to an entity which is no referable (e.g. a chimeric entity)
        # See 5GY2 and 7E2Z labeled as chimeric entities and 6e67, which is not labeled likewise
        if len(uniprots) > 1:
            warn(f'Multiple UniProt ids in the same entity in {pdb_id} -> Is this a chimeric entity?')
            if not sequence: raise ValueError(f'Missing sequence with multiple UniProt ids in {pdb_id}')
            uniprot_ids.append(NoReferableException(sequence))
            continue
        # Normally, a polymer/chain will have one UniProt id only
        uniprot_id = uniprots[0]
        uniprot_ids.append(uniprot_id)
    # Count how many UniProt ids we found
    actual_uniprot_ids = [uniprot_id for uniprot_id in uniprot_ids if type(uniprot_id) is str]
    if len(actual_uniprot_ids) > 0:
        print(f' UniProt ids for PDB id {pdb_id}: ' + ', '.join(actual_uniprot_ids))
    else: print(f' No UniProt ids were found for PDB id {pdb_id}')
    # Count how many no referable sequences we found
    no_refs = [uniprot_id for uniprot_id in uniprot_ids if type(uniprot_id) == NoReferableException]
    no_refs_count = len(no_refs)
    if no_refs_count > 0:
        print(f' Also encountered {no_refs_count} no refereable sequences for PDB id {pdb_id}')
    # Return them all
    return uniprot_ids


def get_sequence_metadata(structure: 'Structure', protein_references_file: 'File', residue_map: dict) -> dict:
    """Get the sequence metadata, used by the generate_metadata script.

    1. Get structure sequences
    2. Calculate which reference domains are covered by the previous sequence
    3. In case it is a covid spike, align the previous sequence against all saved variants (they are in 'resources')
    """
    # Mine sequences from the structure
    sequences = []
    # Classify sequences according to if they belong to protein or nucleic sequences
    # WARNING: We are interested in unique sequence BUT we also want to keep the order
    # WARNING: Do NOT use sets here to the order of appearance in the structure is respected
    protein_sequences = []
    nucleic_sequences = []
    # Iterate structure chains
    for chain in structure.chains:
        # Get the current chain sequence and add it to the list
        sequence = chain.get_sequence()
        sequences.append(sequence)
        # Get the chain classification
        classification = chain.get_classification()
        # Depending on what it is, add the sequence also in the corresponding list
        if classification == 'protein' and sequence not in protein_sequences:
            protein_sequences.append(sequence)
        elif (classification == 'dna' or classification == 'rna') and sequence not in nucleic_sequences:
            nucleic_sequences.append(sequence)
    # Get values from the residue map
    # Get protein references from the residues map
    reference_ids = []
    references = residue_map['references']
    if references and len(references) > 0:
        for ref, ref_type in zip(references, residue_map['reference_types']):
            if ref_type == 'protein':
                reference_ids.append(ref)
    residue_reference_numbers = residue_map['residue_reference_numbers']
    residue_reference_indices = residue_map['residue_reference_indices']
    # Load references data, which should already be save to the references data file
    references_data = import_references(protein_references_file) if protein_references_file.exists else {}
    # In case we have the SARS-CoV-2 spike among the references, check also which is the variant it belongs to
    # DANI: Esto es un parche. En un futuro buscaremos una manera mejor de comprovar variantes en cualquier contexto
    variant = None
    covid_spike_reference_id = 'P0DTC2'
    if covid_spike_reference_id in reference_ids:
        # Load the reference data and find a chain which belongs to the spike
        # We consider having only one variant, so all chains should return the same result
        reference_data = references_data[covid_spike_reference_id]
        covid_spike_reference_index = reference_ids.index(covid_spike_reference_id)
        sample_residue_index = next((residue_index for residue_index, reference_index in enumerate(residue_reference_indices) if reference_index == covid_spike_reference_index), None)
        if sample_residue_index is None:
            raise RuntimeError('Failed to find residue belonging to SARS-CoV-2 variant')
        sample_chain_sequence = structure.residues[sample_residue_index].chain.get_sequence()
        # Align the sample chain sequence against all variants to find the best match
        highest_score = 0
        print('Finding SARS-CoV-2 variant')
        for variant_name, variant_sequence in covid_spike_variants.items():
            print(f' Trying with {variant_name}')
            align_results = align(variant_sequence, sample_chain_sequence)
            if not align_results:
                continue
            mapping, score = align_results
            if score > highest_score:
                highest_score = score
                variant = variant_name
        # At this point there should be a result
        if not variant:
            raise RuntimeError('Something went wrong trying to find the SARS-CoV-2 variant')
        print(f'It is {variant}')
    # Set which reference domains are present in the structure
    domains = []
    for reference_index, reference_id in enumerate(reference_ids):
        # If this is not referable then there are no domains to mine
        if reference_id == NO_REFERABLE_FLAG:
            continue
        # If the reference was not found then there are no domains to mine
        if reference_id == NOT_FOUND_FLAG:
            continue
        # Get residue numbers of residues which belong to the current reference in th residue map
        residue_numbers = []
        for residue_index, residue_reference_index in enumerate(residue_reference_indices):
            if residue_reference_index == reference_index:
                residue_numbers.append(residue_reference_numbers[residue_index])

        def in_range(start: int, end: int) -> bool:
            """Find if any of the residue numbers is within a given range."""
            for residue_number in residue_numbers:
                if residue_number >= start and residue_number <= end:
                    return True
            return False
        # Get the reference data for the current reference uniprot id
        reference_data = references_data.get(reference_id, None)
        if not reference_data:
            raise RuntimeError(reference_id + ' is not in the references data file')
        # Iterate over data domains
        for domain in reference_data['domains']:
            selection = domain['selection']
            # Iterate over the residue ranges in the selection field
            residue_ranges = selection.split(', ')
            for residue_range in residue_ranges:
                start, end = [int(num) for num in residue_range.split('-')]
                # If this range includes any resiudes in the residue map then the domain is included in the list
                if in_range(start, end):
                    domains.append(domain['name'])
                    break
    # Build a dict of uniprot_id -> sequence length for all protein references
    reference_lengths = {
        ref_id: len(references_data[ref_id]['sequence'])
        for ref_id in reference_ids
        if ref_id in references_data
    }
    # Get the length of every protein/nucleic sequence
    # By storing these in the database we allow to search for fragments of specific length
    protein_sequence_lengths = list(set([len(seq) for seq in protein_sequences]))
    nucleic_sequence_lengths = list(set([len(seq) for seq in nucleic_sequences]))
    # Return the sequence matadata
    return {
        'sequences': sequences,
        'protein_sequences': protein_sequences,
        'protein_sequence_lengths': protein_sequence_lengths,
        'nucleic_sequences': nucleic_sequences,
        'nucleic_sequence_lengths': nucleic_sequence_lengths,
        'domains': domains,
        'cv19_variant': variant,
        'reference_lengths': reference_lengths,
    }
