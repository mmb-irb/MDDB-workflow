"""Read the provenance of the simulations from the RO-Crates written by the BioBB and from AiiDA archives.

The provenance may come in several pieces: one crate per workflow, one crate per step and AiiDA archives.
AiiDA archives are converted to the same steps and files we read from the crates.
Pieces are joined through the files: a file written by a step and read by another step has the same cksum.
Then we walk back from the files of every MD to the steps which produced them.
Steps needed by all MDs go to the project metadata and the rest go to the metadata of each MD.
"""
import getpass
import json
import os
import platform
import re
import socket
import sqlite3
import tempfile
import uuid
import zipfile
from datetime import datetime, timezone
from glob import glob
from os.path import exists, getsize

from mddb_workflow import __version__
from mddb_workflow.utils.auxiliar import InputError, MISSING_TOPOLOGY, load_json, save_json
from mddb_workflow.utils.file import File
from mddb_workflow.utils.quickhash import QUICKHASH_ALGO, QUICKHASH_VERSION, QUICKHASH_SAMPLE_SIZE, quickhash, quickhash_stream
from mddb_workflow.utils.type_hints import *

# Name of every RO-Crate file
CRATE_FILENAME = 'ro-crate-metadata.json'

# Extension of the AiiDA archives
AIIDA_EXTENSION = '.aiida'

# Step parameters about the machine where the step was run, which tell nothing about the simulation
EXECUTION_PARAMETERS = {
    'binary_path', 'sandbox_path', 'remove_tmp', 'restart',
    'container_image', 'container_path', 'container_shell_path', 'container_volume_path',
    'num_threads', 'num_threads_mpi', 'num_threads_omp', 'num_threads_omp_pme',
    'use_gpu', 'gpu_id', 'gpu_tasks',
}

# Steps skipped by the BioBB restart property are recorded afterwards from their outputs
# They have no real times and their description starts like this
RECORDED_STEP_DESCRIPTION = 'Skipped by the restart property'

# Fields of the machine where a step ran which we do not keep
IGNORED_ENVIRONMENT_FIELDS = {'slurm_job_id'}


def find_provenance_files(provenance_directory: str) -> list[File]:
    """Find all RO-Crate files and AiiDA archives in the provenance directory."""
    if not exists(provenance_directory): return []
    filepaths = glob(f'{provenance_directory}/**/{CRATE_FILENAME}', recursive=True)
    filepaths += glob(f'{provenance_directory}/**/*{AIIDA_EXTENSION}', recursive=True)
    return [File(filepath) for filepath in sorted(filepaths)]


def get_provenance(
    provenance_files: list['File'],
    provenance_md_files: dict[str, dict],
    processing_crate_files: list['File'],
) -> Optional[dict]:
    """Read the provenance RO-Crates and AiiDA archives and split the steps into the common ones and the ones of every MD.
    The input provenance goes up to the input files and our processing crates go on up to the output files.
    """
    if len(provenance_files) == 0:
        print(' There is no provenance')
        return None
    for crate_file in processing_crate_files:
        if crate_file.exists: continue
        raise InputError(f'Missing provenance of the input files processing: {crate_file.path}\n'
            ' The input files were processed by an older version of the workflow. Please process them again with "-ow inpro".')
    crate_files = [file for file in provenance_files if file.filename == CRATE_FILENAME]
    aiida_files = [file for file in provenance_files if file.filename.endswith(AIIDA_EXTENSION)]
    steps, files = read_crates(crate_files + processing_crate_files)
    for aiida_file in aiida_files:
        read_aiida_archive(aiida_file, steps, files)
    md_step_ids = find_md_steps(steps, provenance_md_files)
    # Write the steps of every part along with the files they use
    # Files of the common steps are written only in the project part
    project_step_ids = [step_id for step_id in steps
        if all(step_id in step_ids for step_ids in md_step_ids.values())]
    project_part = get_part(project_step_ids, steps, files)
    project_files = set([file['id'] for file in project_part['files']])
    mds_part = {}
    for md_key, md_files in provenance_md_files.items():
        step_ids = [step_id for step_id in steps
            if step_id in md_step_ids[md_key] and step_id not in project_step_ids]
        md_part = get_part(step_ids, steps, files, skipped_files=project_files)
        # Say which files are the ones used by the MD in the workflow
        md_part['md_files'] = {
            'topology': md_files['topology'].get_cksum(unsafe=True) if md_files['topology'] != MISSING_TOPOLOGY else None,
            'structure': md_files['structure'].get_cksum(unsafe=True),
            'trajectories': [file.get_cksum(unsafe=True) for file in md_files['trajectories']],
        }
        mds_part[md_key] = md_part
    return {'project': project_part, 'mds': mds_part}


def get_part(step_ids: list[str], steps: dict, files: dict, skipped_files: set = set()) -> dict:
    """Get the steps and the files they use, except for the skipped files."""
    file_ids = []
    for step_id in step_ids:
        step = steps[step_id]
        for file_id in step['inputs'] + step['outputs']:
            if file_id in skipped_files or file_id in file_ids: continue
            file_ids.append(file_id)
    return {
        'steps': [steps[step_id] for step_id in step_ids],
        'files': [files[file_id] for file_id in file_ids],
    }


def read_crates(crate_files: list['File']) -> tuple[dict, dict]:
    """Read the steps and files in all RO-Crates.
    Files are identified by their cksum so the steps of different crates are linked.
    The same step may be in several crates (the one of the step and the one of its workflow) so it is read once.
    """
    steps = {}
    files = {}
    # Read the workflow crates first, since they also say the workflow every step belongs to
    # Crates of every step are in a deeper directory than the crate of their workflow
    sorted_crate_files = sorted(crate_files, key=lambda file: (file.path.count('/'), file.path))
    for crate_file in sorted_crate_files:
        crate = load_json(crate_file.path)
        graph = {entity['@id']: entity for entity in crate['@graph']}
        # Get the workflow name, if this is the crate of a workflow
        workflow_run = graph.get('#workflow-run', None)
        workflow = workflow_run['name'].removeprefix('Run of ') if workflow_run else None
        for entity in graph.values():
            if entity.get('@type') != 'CreateAction': continue
            if entity['@id'] == '#workflow-run': continue
            step_id = entity['@id'].removeprefix('#')
            if step_id in steps: continue
            steps[step_id] = read_step(entity, graph, workflow, files, crate_file)
    return steps, files


def read_step(action: dict, graph: dict, workflow: Optional[str], files: dict, crate_file: 'File') -> dict:
    """Read a step and add its files to the files dict."""
    instrument = graph[action['instrument']['@id']]
    # Steps skipped by the restart property are recorded from their outputs, so their times are not real
    is_recorded = action.get('description', '').startswith(RECORDED_STEP_DESCRIPTION)
    status = 'recorded' if is_recorded else get_status(action['actionStatus'])
    # Read the inputs: files and parameters
    inputs = []
    parameters = {}
    for reference in as_list(action.get('object', None)):
        entity = graph[reference['@id']]
        entity_type = entity['@type']
        if entity_type == 'File':
            inputs.append(read_file(entity, graph, files, crate_file))
        elif entity_type == 'PropertyValue':
            if entity['name'] in EXECUTION_PARAMETERS: continue
            parameters[entity['name']] = read_parameter(entity, graph)
        else: raise ValueError(f'Unexpected input type "{entity_type}" in step {action["@id"]} from {crate_file.path}')
    # Read the outputs, which are always files
    outputs = []
    for reference in as_list(action.get('result', None)):
        entity = graph[reference['@id']]
        if entity['@type'] != 'File':
            raise ValueError(f'Unexpected output type "{entity["@type"]}" in step {action["@id"]} from {crate_file.path}')
        outputs.append(read_file(entity, graph, files, crate_file))
    step = {
        'id': action['@id'].removeprefix('#'),
        'tool': instrument['name'],
        'status': status,
        'inputs': inputs,
        'outputs': outputs,
        'parameters': parameters,
    }
    # Add the optional fields only when we have them
    if workflow: step['workflow'] = workflow
    version = instrument.get('softwareVersion', None)
    if version: step['version'] = version
    url = instrument['@id']
    if url.startswith('http'): step['url'] = url
    if not is_recorded:
        if 'startTime' in action: step['start'] = action['startTime']
        if 'endTime' in action: step['end'] = action['endTime']
    # Read who ran the step and where
    environment = read_environment(action, graph)
    username = environment.pop('username', None)
    user = read_agent(action, graph) or username
    if user: step['user'] = user
    if environment: step['environment'] = environment
    return step


def read_agent(action: dict, graph: dict) -> Optional[str]:
    """Get the name of the person who ran the step, if it is declared."""
    reference = action.get('agent', None)
    if reference is None: return None
    return graph[reference['@id']]['name']


def read_environment(action: dict, graph: dict) -> dict:
    """Get the machine where the step ran (hostname, cpus, cluster, etc.).
    Old BioBB versions only write here a link to their documentation, which tells nothing.
    """
    reference = action.get('executionEnvironment', None)
    if not isinstance(reference, dict): return {}
    environment = read_parameter(graph[reference['@id']], graph)
    return {key: value for key, value in environment.items() if key not in IGNORED_ENVIRONMENT_FIELDS}


def get_status(action_status: str) -> str:
    """Get a short status from the schema.org action status.
    e.g. http://schema.org/CompletedActionStatus -> completed.
    """
    return action_status.split('/')[-1].removesuffix('ActionStatus').lower()


def read_parameter(entity: dict, graph: dict):
    """Read the value of a parameter.
    Parameters with several values (e.g. a parsed mdp file) refer to one parameter per value.
    """
    references = entity.get('valueReference', None)
    if references is None: return entity.get('value', None)
    return {graph[reference['@id']]['name']: graph[reference['@id']].get('value', None)
        for reference in as_list(references)}


def read_file(entity: dict, graph: dict, files: dict, crate_file: 'File') -> str:
    """Read a file, add it to the files dict and return its id: our cksum."""
    quickhash_reference = entity.get('quickhash', None)
    if quickhash_reference is None:
        raise InputError(f'File "{entity["name"]}" has no quickhash in {crate_file.path}\n'
            ' The provenance must come from a BioBB version which writes the quickhash of every file.')
    quickhash = graph[quickhash_reference['@id']]
    if quickhash['algo'] != 'xxh64-sample' or quickhash['version'] != 1 or quickhash['sample_size'] != QUICKHASH_SAMPLE_SIZE:
        raise InputError(f'Not supported quickhash of file "{entity["name"]}" in {crate_file.path}: {quickhash}')
    file_format = entity.get('encodingFormat', None)
    if type(file_format) == dict: file_format = file_format['@id']
    return add_file(files, entity['name'], int(entity['contentSize']), quickhash['value'], file_format)


def add_file(files: dict, name: str, size: int, quickhash_value: str, file_format: Optional[str]) -> str:
    """Add a file to the files dict and return its id: the same cksum we get with File.get_cksum(unsafe=True)."""
    is_unsafe = size >= 3 * QUICKHASH_SAMPLE_SIZE
    cksum = f'{size}-{"(UNSAFE)" if is_unsafe else ""}{quickhash_value}'
    # The same content may have several names (e.g. a renamed file)
    file = files.get(cksum, None)
    if file is None:
        file = {'id': cksum, 'names': [], 'size': size}
        if file_format: file['format'] = file_format
        files[cksum] = file
    if name not in file['names']: file['names'].append(name)
    return cksum


def find_md_steps(steps: dict, provenance_md_files: dict[str, dict]) -> dict[str, set]:
    """Find the steps of every MD and mark the ones which are hidden by default:
    - Redundant steps: all their outputs are identical to some input, so they add nothing.
    - Branch steps: they do not lead to any MD file.
    """
    # Find redundant steps
    redundant_step_ids = set()
    for step_id, step in steps.items():
        if len(step['outputs']) == 0: continue
        if all(output in step['inputs'] for output in step['outputs']):
            redundant_step_ids.add(step_id)
            step['redundant'] = True
    # Find which steps produce every file, apart from the redundant ones
    # Otherwise a redundant step would be the producer of its own input
    producers = {}
    for step_id, step in steps.items():
        if step_id in redundant_step_ids: continue
        for output in step['outputs']:
            producers.setdefault(output, []).append(step_id)
    # Walk back from the files of every MD to the steps which produced them
    md_step_ids = {}
    for md_key, md_files in provenance_md_files.items():
        md_file_list = [md_files['structure'], *md_files['trajectories']]
        if md_files['topology'] != MISSING_TOPOLOGY: md_file_list.append(md_files['topology'])
        for md_file in md_file_list:
            if md_file.get_cksum(unsafe=True) in producers: continue
            raise InputError(f'File {md_file.path} of MD {md_key} was not written by any step in the provenance.\n'
                ' Use as input files the very same files written by the provenance steps.')
        start = [md_file.get_cksum(unsafe=True) for md_file in md_file_list]
        md_step_ids[md_key] = walk_back(start, steps, producers)
    # Add the steps which do not lead to any MD file to the MDs whose files they read
    # Mark them as branches, unless they are already marked as redundant
    md_keys = set(md_step_ids)
    reached_step_ids = set().union(*md_step_ids.values())
    other_step_ids = [step_id for step_id in steps if step_id not in reached_step_ids]
    for step_id in other_step_ids:
        if step_id not in redundant_step_ids: steps[step_id]['branch'] = True
    for step_id, step_md_keys in assign_other_steps(other_step_ids, steps, md_step_ids, md_keys).items():
        for md_key in step_md_keys: md_step_ids[md_key].add(step_id)
    return md_step_ids


def walk_back(start: list[str], steps: dict, producers: dict) -> set:
    """Find the steps which lead to the start files.
    When a file was written by several steps one is enough: the one already in the graph, if any.
    Otherwise, the one with less new inputs, so we do not drag the steps of other MDs.
    """
    step_ids = set()
    seen = set(start)
    pending = list(start)
    while len(pending) > 0:
        # Files with a single producer go first, so we know which steps are in the graph before choosing
        pending.sort(key=lambda file_id: len(producers.get(file_id, [])))
        file_id = pending.pop(0)
        candidates = producers.get(file_id, [])
        if len(candidates) == 0: continue
        if any(candidate in step_ids for candidate in candidates): continue
        step_id = min(candidates, key=lambda candidate: sum(i not in seen for i in steps[candidate]['inputs']))
        step_ids.add(step_id)
        for input_id in steps[step_id]['inputs']:
            if input_id in seen: continue
            seen.add(input_id)
            pending.append(input_id)
    return step_ids


def assign_other_steps(step_ids: list[str], steps: dict, md_step_ids: dict[str, set], md_keys: set) -> dict[str, set]:
    """Find the MDs of the steps which do not lead to any MD file.
    A step belongs to the MDs which have all its inputs.
    Files read by no MD step (e.g. the first inputs) belong to all MDs.
    """
    # Find the MDs of every file used by the MD steps
    file_md_keys = {}
    for md_key, md_steps in md_step_ids.items():
        for step_id in md_steps:
            step = steps[step_id]
            for file_id in step['inputs'] + step['outputs']:
                file_md_keys.setdefault(file_id, set()).add(md_key)

    def waits_for_others(step_id: str, pending: list[str]) -> bool:
        """Check if a step reads the outputs of other pending steps.

        Some of these steps may read the outputs of others, so wait for those to be assigned first
        """
        inputs = steps[step_id]['inputs']
        return any(input_id in steps[other_id]['outputs']
            for other_id in pending if other_id != step_id for input_id in inputs)
    assigned = {}
    pending = list(step_ids)
    while len(pending) > 0:
        ready = [step_id for step_id in pending if not waits_for_others(step_id, pending)]
        # Steps reading each other outputs in a loop belong to all MDs
        if len(ready) == 0: ready = pending
        for step_id in ready:
            input_md_keys = [file_md_keys.get(input_id, md_keys) for input_id in steps[step_id]['inputs']]
            step_md_keys = set.intersection(md_keys, *input_md_keys)
            # A step reading the files of several MDs but none of all of them belongs to all those MDs
            if len(step_md_keys) == 0: step_md_keys = set.union(*input_md_keys)
            assigned[step_id] = step_md_keys
            for output_id in steps[step_id]['outputs']:
                file_md_keys.setdefault(output_id, set()).update(step_md_keys)
        pending = [step_id for step_id in pending if step_id not in assigned]
    return assigned


def as_list(value) -> list:
    """Make a list of a JSON-LD value, which may be missing, a single item or a list."""
    if value is None: return []
    if type(value) == list: return value
    return [value]


# --- AiiDA archives ---------------------------------------------------------------------------

# Node types in the AiiDA database
AIIDA_FILE_TYPE = 'data.core.singlefile.'
AIIDA_CODE_TYPE = 'data.core.code.'
AIIDA_CALCULATION_TYPE = 'process.calculation.'
AIIDA_VALUE_TYPES = {'data.core.str.Str.', 'data.core.int.Int.', 'data.core.float.Float.', 'data.core.bool.Bool.'}
# Data passed to a step which is not a file nor a parameter: folders in the machine where the step ran
AIIDA_FOLDER_TYPES = {'data.core.remote.RemoteData.', 'data.core.folder.FolderData.'}

# Single numbers in mdp files
INTEGER_PATTERN = re.compile(r'[+-]?\d+')
FLOAT_PATTERN = re.compile(r'[+-]?(\d+\.?\d*|\.\d+)([eE][+-]?\d+)?')


def read_aiida_archive(archive_file: 'File', steps: dict, files: dict):
    """Read the calculations of an AiiDA archive as steps and add them and their files to the steps and files dicts.
    The archive is a zip with the AiiDA database (sqlite) and the content of the files (repo/<sha256>).
    Files get the same cksum as in the RO-Crates, so steps from AiiDA and from the crates are linked.
    """
    with zipfile.ZipFile(archive_file.path) as archive, tempfile.TemporaryDirectory() as temporary_directory:
        database_path = archive.extract('db.sqlite3', temporary_directory)
        connection = sqlite3.connect(database_path)
        connection.row_factory = sqlite3.Row
        nodes = {row['id']: dict(row) for row in connection.execute(
            'select id, uuid, node_type, process_type, label, ctime, mtime, attributes, repository_metadata, user_id, dbcomputer_id from db_dbnode')}
        links = [dict(row) for row in connection.execute('select input_id, output_id, label, type from db_dblink')]
        users = {row['id']: dict(row) for row in connection.execute('select id, first_name, last_name from db_dbuser')}
        computers = {row['id']: dict(row) for row in connection.execute('select id, hostname from db_dbcomputer')}
        connection.close()
        for node in nodes.values():
            node['attributes'] = json.loads(node['attributes'])
            node['repository_metadata'] = json.loads(node['repository_metadata'])
        for node in nodes.values():
            if not node['node_type'].startswith(AIIDA_CALCULATION_TYPE): continue
            if node['uuid'] in steps: continue
            steps[node['uuid']] = read_aiida_step(node, nodes, links, users, computers, archive, archive_file, files)


def read_aiida_step(
    node: dict, nodes: dict, links: list[dict], users: dict, computers: dict,
    archive: zipfile.ZipFile, archive_file: 'File', files: dict,
) -> dict:
    """Read an AiiDA calculation as a step and add its files to the files dict."""
    attributes = node['attributes']
    # Read the inputs: files and parameters
    inputs = []
    parameters = {}
    for link in links:
        if link['output_id'] != node['id'] or link['type'] != 'input_calc': continue
        input_node = nodes[link['input_id']]
        node_type = input_node['node_type']
        if node_type.startswith(AIIDA_FILE_TYPE):
            inputs.append(read_aiida_file(input_node, archive, archive_file, files))
            # Parse the mdp files, as the BioBB do
            if input_node['attributes']['filename'].endswith('.mdp'):
                parameters['grompp.mdp'] = parse_mdp(read_aiida_file_content(input_node, archive, archive_file))
        # The code is the path to the executable in the machine where the step ran, which tells nothing
        elif node_type.startswith(AIIDA_CODE_TYPE): continue
        elif node_type in AIIDA_VALUE_TYPES: parameters[link['label']] = input_node['attributes']['value']
        elif node_type in AIIDA_FOLDER_TYPES:
            raise ValueError(f'Unexpected input type "{node_type}" in step {node["uuid"]} from {archive_file.path}')
        # Parameters of the plugins (e.g. Pdb2gmxParameters) are written as the parameters of the step, like in the BioBB
        elif link['label'] == 'parameters': parameters.update(input_node['attributes'])
        else: parameters[link['label']] = input_node['attributes']
    # Read the output files
    # Other outputs are the folders where the step ran and the data parsed from its files, which we do not keep
    outputs = []
    for link in links:
        if link['input_id'] != node['id'] or link['type'] != 'create': continue
        output_node = nodes[link['output_id']]
        if not output_node['node_type'].startswith(AIIDA_FILE_TYPE): continue
        outputs.append(read_aiida_file(output_node, archive, archive_file, files))
    # Name the tool as in the BioBB: package and step
    # e.g. process type 'aiida.calculations:gromacs.pdb2gmx' and label 'Pdb2gmxCalculation' -> 'aiida_gromacs Pdb2gmx'
    process_label = attributes['process_label'].removesuffix('Calculation')
    plugin = node['process_type'].split(':')[-1].split('.')[0] if node['process_type'] else None
    step = {
        'id': node['uuid'],
        'tool': f'aiida_{plugin} {process_label}' if plugin else process_label,
        'status': get_aiida_status(attributes),
        'inputs': inputs,
        'outputs': outputs,
        'parameters': parameters,
    }
    # Add the optional fields only when we have them
    workflow = next((nodes[link['input_id']]['attributes']['process_label'] for link in links
        if link['output_id'] == node['id'] and link['type'] == 'call_calc'), None)
    if workflow: step['workflow'] = workflow
    version = attributes.get('version', {})
    version = version.get('plugin', version.get('core', None))
    if version: step['version'] = version
    # Times of the AiiDA nodes are in UTC
    step['start'] = get_aiida_time(node['ctime'])
    step['end'] = get_aiida_time(node['mtime'])
    user = users.get(node['user_id'], None)
    user_name = f'{user["first_name"]} {user["last_name"]}'.strip() if user else None
    if user_name: step['user'] = user_name
    computer = computers.get(node['dbcomputer_id'], None)
    if computer: step['environment'] = {'hostname': computer['hostname']}
    return step


def get_aiida_status(attributes: dict) -> str:
    """Get the same status we get from the RO-Crates from the state of an AiiDA process.
    Finished processes are completed only if they ended with no error.
    """
    state = attributes['process_state']
    if state != 'finished': return state
    return 'completed' if attributes.get('exit_status', 0) == 0 else 'failed'


def get_aiida_time(time: str) -> str:
    """Get a time from the AiiDA database, which is in UTC, written with the time zone as in the RO-Crates."""
    return datetime.fromisoformat(time).replace(tzinfo=timezone.utc).isoformat()


def get_aiida_file_member(node: dict) -> str:
    """Get the path inside the archive of the content of an AiiDA file node."""
    filename = node['attributes']['filename']
    key = node['repository_metadata']['o'][filename]['k']
    return f'repo/{key}'


def read_aiida_file(node: dict, archive: zipfile.ZipFile, archive_file: 'File', files: dict) -> str:
    """Read an AiiDA file node, add it to the files dict and return its id: our cksum."""
    filename = node['attributes']['filename']
    member = get_aiida_file_member(node)
    if member not in archive.namelist():
        raise InputError(f'Missing content of file "{filename}" in {archive_file.path}\n'
            ' The AiiDA archive must include the content of the files, so we can tell which files are the same.')
    size = archive.getinfo(member).file_size
    with archive.open(member) as content:
        quickhash_value = quickhash_stream(content, size)
    extension = filename.split('.')[-1] if '.' in filename else None
    file_format = EDAM_FORMATS.get(extension, None)
    return add_file(files, filename, size, quickhash_value, EDAM_URL + file_format if file_format else None)


def read_aiida_file_content(node: dict, archive: zipfile.ZipFile, archive_file: 'File') -> str:
    """Read the text of an AiiDA file node."""
    return archive.read(get_aiida_file_member(node)).decode()


def parse_mdp(text: str) -> dict:
    """Parse a Gromacs mdp file as the BioBB write it in the RO-Crates.
    Keys are written with dashes, since Gromacs reads dashes and underscores the same.
    Single numbers are written as numbers and the rest as text.
    """
    mdp = {}
    for line in text.splitlines():
        line = line.split(';')[0].strip()
        if not line: continue
        key, value = line.split('=', 1)
        mdp[key.strip().replace('_', '-')] = parse_mdp_value(value.strip())
    return mdp


def parse_mdp_value(value: str):
    """Get a number from a mdp value, if it is a single number."""
    if INTEGER_PATTERN.fullmatch(value): return int(value)
    if FLOAT_PATTERN.fullmatch(value): return float(value)
    return value


# --- Provenance of our own processing ----------------------------------------------------------

# Prefix of the steps run by the workflow, as BioBB steps are named after their package
WORKFLOW_TOOL_PREFIX = 'MDDB_workflow'
WORKFLOW_URL = 'https://github.com/mmb-irb/MDDB-workflow'

# Directory in every MD with the RO-Crate of its processing steps
PROCESSING_CRATE_DIRECTORY = 'processing_provenance'

# EDAM formats of the files we write or read in the processing
EDAM_FORMATS = {
    'pdb': 'format_1476', 'cif': 'format_1477', 'gro': 'format_2033',
    'xtc': 'format_3875', 'trr': 'format_3910', 'dcd': 'format_3878', 'nc': 'format_3650',
    'tpr': 'format_2333', 'top': 'format_3880', 'prmtop': 'format_3881', 'psf': 'format_3882',
}
EDAM_URL = 'http://edamontology.org/'

# Description of the steps whose outputs were already there from a previous run
REUSED_STEP_DESCRIPTION = 'Outputs reused from a previous run of the workflow'


def get_current_time() -> datetime:
    """Get the current time with the time zone, as written in the provenance."""
    return datetime.now().astimezone()


class ProcessingProvenance:
    """Record the processing steps of an MD and write them as an RO-Crate.
    This way the provenance goes on from the input files up to the output files of the workflow.
    Files are hashed when the step is recorded, since intermediate files are removed at the end of the processing.
    """

    def __init__(self, md_name: str):
        self.md_name = md_name
        self.steps = []

    def record(self,
        name: str,
        inputs: list['File'],
        outputs: list['File'],
        parameters: dict,
        start: Optional[datetime],
        end: Optional[datetime],
    ):
        """Record a step.
        Outputs with the same content as some input (i.e. nothing was done) are not recorded.
        If no output is left then the step is not recorded at all.
        Start and end times are None when the outputs were already there from a previous run.
        """
        described_inputs = [describe_file(file) for file in inputs]
        input_contents = set((file['size'], file['quickhash']) for file in described_inputs)
        described_outputs = [describe_file(file) for file in outputs]
        new_outputs = [file for file in described_outputs if (file['size'], file['quickhash']) not in input_contents]
        if len(new_outputs) == 0: return
        self.steps.append({
            'name': name,
            'inputs': described_inputs,
            'outputs': new_outputs,
            'parameters': parameters,
            'start': start,
            'end': end,
        })

    def set_output_names(self, output_files: list['File']):
        """Name the recorded files after the output files with the same content.
        The last intermediate files are renamed as the output files, so these are the names to be shown.
        """
        for output_file in output_files:
            output = describe_file(output_file)
            for step in self.steps:
                for file in step['inputs'] + step['outputs']:
                    if (file['size'], file['quickhash']) != (output['size'], output['quickhash']): continue
                    file['name'] = output['name']
                    file['uri'] = output['uri']

    def write(self, crate_file: 'File'):
        """Write the RO-Crate with all recorded steps.
        It has the same structure as the crates written by the BioBB, so it is read the same way.
        """
        environment = get_execution_environment()
        environment_id = '#environment-' + uuid.uuid4().hex[:12]
        graph = [
            {
                '@id': 'ro-crate-metadata.json',
                '@type': 'CreativeWork',
                'about': {'@id': './'},
                'conformsTo': {'@id': 'https://w3id.org/ro/crate/1.1'},
            },
            {
                '@id': './',
                '@type': 'Dataset',
                'name': f'{WORKFLOW_TOOL_PREFIX} processing of {self.md_name}',
                'description': 'Provenance of the processing of the input files by the MDDB workflow.',
                'datePublished': get_current_time().isoformat(timespec='seconds'),
                'conformsTo': {'@id': 'https://w3id.org/ro/wfrun/process/0.5'},
            },
            {
                '@id': environment_id,
                '@type': 'PropertyValue',
                'name': 'execution environment',
                'valueReference': [{'@id': f'{environment_id}-{key}'} for key in environment],
            },
            *[{'@id': f'{environment_id}-{key}', '@type': 'PropertyValue', 'name': key, 'value': value}
                for key, value in environment.items()],
        ]
        # The workflow run gives the workflow name to its steps
        workflow_instrument_id = f'#{WORKFLOW_TOOL_PREFIX}'
        graph.append({
            '@id': workflow_instrument_id,
            '@type': 'SoftwareApplication',
            'name': WORKFLOW_TOOL_PREFIX,
            'softwareVersion': __version__,
            'url': WORKFLOW_URL,
        })
        graph.append({
            '@id': '#workflow-run',
            '@type': 'CreateAction',
            'name': f'Run of {WORKFLOW_TOOL_PREFIX} processing: {self.md_name}',
            'instrument': {'@id': workflow_instrument_id},
        })
        # Files and quickhashes are shared by steps, so they are added once
        entities = {}
        action_ids = []
        for step in self.steps:
            action_id = f'#{uuid.uuid4()}'
            action_ids.append(action_id)
            tool_name = f'{WORKFLOW_TOOL_PREFIX} {step["name"]}'
            instrument_id = f'#{WORKFLOW_TOOL_PREFIX}.{step["name"]}'
            entities[instrument_id] = {
                '@id': instrument_id,
                '@type': 'SoftwareApplication',
                'name': tool_name,
                'softwareVersion': __version__,
                'url': WORKFLOW_URL,
            }
            for file in step['inputs'] + step['outputs']:
                add_file_entities(file, entities)
            parameter_references = []
            for key, value in step['parameters'].items():
                parameter_id = f'{action_id}-{key}'
                # Values must be simple, so lists and dicts (e.g. the translation) are written as JSON
                if not isinstance(value, (str, int, float, bool)): value = json.dumps(value)
                entities[parameter_id] = {'@id': parameter_id, '@type': 'PropertyValue', 'name': key, 'value': value}
                parameter_references.append({'@id': parameter_id})
            action = {
                '@id': action_id,
                '@type': 'CreateAction',
                'name': f'Run of {tool_name}',
                'instrument': {'@id': instrument_id},
                'object': [{'@id': file['uri']} for file in step['inputs']] + parameter_references,
                'result': [{'@id': file['uri']} for file in step['outputs']],
                'actionStatus': 'http://schema.org/CompletedActionStatus',
            }
            if step['start'] is None:
                action['description'] = REUSED_STEP_DESCRIPTION
            else:
                action['description'] = f'Execution of the {tool_name} step.'
                action['startTime'] = step['start'].isoformat(timespec='microseconds')
                action['endTime'] = step['end'].isoformat(timespec='microseconds')
                action['executionEnvironment'] = {'@id': environment_id}
            entities[action_id] = action
        graph += entities.values()
        graph[1]['mentions'] = [{'@id': action_id} for action_id in action_ids]
        crate = {
            '@context': [
                'https://w3id.org/ro/crate/1.1/context',
                'https://w3id.org/ro/terms/workflow-run',
                {
                    'executionEnvironment': 'https://biobb-common.readthedocs.io/en/latest/provenance.html#executionEnvironment',
                    'quickhash': 'https://biobb-common.readthedocs.io/en/latest/provenance.html#quickhash',
                    'algo': 'https://biobb-common.readthedocs.io/en/latest/provenance.html#algo',
                    'sample_size': 'https://biobb-common.readthedocs.io/en/latest/provenance.html#sample_size',
                },
            ],
            '@graph': graph,
        }
        crate_directory = os.path.dirname(crate_file.path)
        os.makedirs(crate_directory, exist_ok=True)
        save_json(crate, crate_file.path, indent=1)


def describe_file(file: 'File') -> dict:
    """Get the name, size, format and quickhash of a file, so the file may be removed afterwards."""
    if not file.exists: raise RuntimeError(f'Missing file to be recorded in the provenance: {file.path}')
    return {
        'uri': f'file://{file.absolute_path}',
        'name': file.filename,
        'size': getsize(file.path),
        'format': EDAM_FORMATS.get(file.format, None),
        'quickhash': quickhash(file.path),
    }


def add_file_entities(file: dict, entities: dict):
    """Add the entities of a file to the crate: the file, its quickhash and its format."""
    quickhash_id = f'#quickhash-{file["quickhash"]}'
    entities[quickhash_id] = {
        '@id': quickhash_id,
        '@type': 'PropertyValue',
        'name': 'quickhash',
        'algo': QUICKHASH_ALGO,
        'version': QUICKHASH_VERSION,
        'sample_size': QUICKHASH_SAMPLE_SIZE,
        'value': file['quickhash'],
    }
    entity = {
        '@id': file['uri'],
        '@type': 'File',
        'name': file['name'],
        'contentSize': str(file['size']),
        'quickhash': {'@id': quickhash_id},
    }
    if file['format']:
        format_id = EDAM_URL + file['format']
        entities[format_id] = {'@id': format_id, '@type': 'WebSite', 'name': f'EDAM {file["format"]}'}
        entity['encodingFormat'] = {'@id': format_id}
    entities[file['uri']] = entity


def get_execution_environment() -> dict:
    """Get the machine where the workflow runs, with the same fields the BioBB write."""
    environment = {
        'hostname': socket.gethostname(),
        'username': getpass.getuser(),
        'operating_system': f'{platform.system()} {platform.release()}',
        'architecture': platform.machine(),
        'cpu_model': get_cpu_model(),
        'cpu_count': os.cpu_count(),
        'memory_bytes': os.sysconf('SC_PAGE_SIZE') * os.sysconf('SC_PHYS_PAGES'),
        'python_version': platform.python_version(),
        'slurm_cluster_name': os.environ.get('SLURM_CLUSTER_NAME'),
        'slurm_job_nodelist': os.environ.get('SLURM_JOB_NODELIST'),
    }
    return {key: value for key, value in environment.items() if value}


def get_cpu_model() -> Optional[str]:
    """Get the CPU model name from Linux, or None in other systems."""
    if not exists('/proc/cpuinfo'): return None
    with open('/proc/cpuinfo') as file:
        for line in file:
            if line.startswith('model name'): return line.split(':', 1)[1].strip()
    return None
