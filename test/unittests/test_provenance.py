"""Tests of the provenance read from the BioBB RO-Crates."""
import hashlib
import json
import sqlite3
import zipfile
from datetime import datetime

import pytest

from mddb_workflow.tools.provenance import find_provenance_files, get_provenance, read_crates, ProcessingProvenance
from mddb_workflow.utils.auxiliar import InputError
from mddb_workflow.utils.file import File
from mddb_workflow.utils.quickhash import QUICKHASH_SAMPLE_SIZE, quickhash

pytestmark = [pytest.mark.CI, pytest.mark.unit_int]

RECORDED = 'Skipped by the restart property: the outputs come from a previous execution that was not recorded.'


class Crate:
    """Build a small RO-Crate with the same shape as the BioBB ones."""
    def __init__(self, workflow: str = None):
        self.graph = [{'@id': './', '@type': 'Dataset'}]
        if workflow:
            self.graph.append({'@id': '#workflow-run', '@type': 'CreateAction', 'name': f'Run of {workflow}'})

    def file(self, name: str, size: int, value: str) -> dict:
        file_id = f'file:///{name}-{value}'
        if not any(entity['@id'] == file_id for entity in self.graph):
            self.graph.append({'@id': f'#quickhash-{value}', '@type': 'PropertyValue', 'name': 'quickhash',
                'algo': 'xxh64-sample', 'version': 1, 'sample_size': QUICKHASH_SAMPLE_SIZE, 'value': value})
            self.graph.append({'@id': file_id, '@type': 'File', 'name': name, 'contentSize': str(size),
                'quickhash': {'@id': f'#quickhash-{value}'}})
        return {'@id': file_id}

    def step(self, step_id: str, tool: str, inputs: list, outputs: list, parameters: dict = {},
             recorded: bool = True, mdp: dict = None, agent: str = None, environment: dict = None):
        objects = list(inputs)
        for name, value in parameters.items():
            self.graph.append({'@id': f'#{step_id}-{name}', '@type': 'PropertyValue', 'name': name, 'value': value})
            objects.append({'@id': f'#{step_id}-{name}'})
        if mdp:
            references = []
            for key, value in mdp.items():
                self.graph.append({'@id': f'#{step_id}-mdp-{key}', '@type': 'PropertyValue', 'name': key, 'value': value})
                references.append({'@id': f'#{step_id}-mdp-{key}'})
            self.graph.append({'@id': f'#{step_id}-grompp.mdp', '@type': 'PropertyValue', 'name': 'grompp.mdp',
                'value': f'{len(mdp)} parameters', 'valueReference': references})
            objects.append({'@id': f'#{step_id}-grompp.mdp'})
        if not any(entity['@id'] == f'#{tool}' for entity in self.graph):
            self.graph.append({'@id': f'#{tool}', '@type': 'SoftwareApplication', 'name': tool, 'softwareVersion': '5.3.2'})
        action = {'@id': f'#{step_id}', '@type': 'CreateAction', 'name': f'Run of {tool}',
            'actionStatus': 'http://schema.org/CompletedActionStatus', 'instrument': {'@id': f'#{tool}'},
            'object': objects, 'result': outputs[0] if len(outputs) == 1 else outputs,
            'startTime': '2026-11-19T14:23:21+01:00', 'endTime': '2026-11-19T14:23:56+01:00'}
        if agent:
            self.graph.append({'@id': f'#{agent}', '@type': 'Person', 'name': agent})
            action['agent'] = {'@id': f'#{agent}'}
        if environment:
            references = []
            for key, value in environment.items():
                self.graph.append({'@id': f'#{step_id}-env-{key}', '@type': 'PropertyValue', 'name': key, 'value': value})
                references.append({'@id': f'#{step_id}-env-{key}'})
            self.graph.append({'@id': f'#{step_id}-env', '@type': 'PropertyValue', 'name': 'execution environment',
                'value': 'a summary', 'valueReference': references})
            action['executionEnvironment'] = {'@id': f'#{step_id}-env'}
        else:
            # Old BioBB versions write just a link
            action['executionEnvironment'] = 'https://biobb-common.readthedocs.io/en/latest/provenance.html#executionEnvironment'
        if recorded:
            action['description'] = RECORDED
            del action['startTime']
        self.graph.append(action)

    def write(self, directory):
        directory.mkdir(parents=True, exist_ok=True)
        (directory / 'ro-crate-metadata.json').write_text(json.dumps({'@graph': self.graph}))


def real_file(crate: Crate, path) -> dict:
    """Add a file which exists in disk, so the MD files can be found by their cksum."""
    return crate.file(path.name, path.stat().st_size, quickhash(str(path)))


@pytest.fixture
def project(tmp_path):
    """Two MDs sharing the topology and the structure, plus redundant and branch steps."""
    md_files = {}
    for name, text in [('topology.tpr', 'top'), ('structure.pdb', 'pdb'), ('r1.xtc', 'traj 1'), ('r2.xtc', 'traj 2')]:
        md_files[name] = tmp_path / name
        md_files[name].write_text(text)
    provenance = tmp_path / 'provenance'
    # Setup workflow, shared by both MDs
    setup = Crate('Setup')
    raw = setup.file('raw.pdb', 10, 'aaaa')
    system = setup.file('system.gro', 20, 'bbbb')
    imaged = setup.file('system_img.gro', 20, 'bbbb')
    setup.step('build', 'biobb Build', [raw], [system], {'binary_path': '/home/someone/gmx', 'force_field': 'amber99sb-ildn'})
    setup.step('image', 'biobb GMXImage', [system], [imaged])
    setup.step('tpr', 'biobb Grompp', [system], [real_file(setup, md_files['topology.tpr'])],
        mdp={'dt': 0.002, 'ref-t': '300 300'})
    setup.step('pdb', 'biobb ToPdb', [system], [real_file(setup, md_files['structure.pdb'])])
    setup.step('check', 'biobb Check', [system], [setup.file('check.txt', 5, 'cccc')])
    setup.write(provenance / 'setup')
    # The crate of a single step repeats the step of the workflow crate
    single = Crate()
    single.step('build', 'biobb Build', [single.file('raw.pdb', 10, 'aaaa')], [single.file('system.gro', 20, 'bbbb')])
    single.write(provenance / 'setup' / 'provenance' / 'Build_1')
    # One production workflow per MD
    for number in [1, 2]:
        production = Crate(f'Production {number}')
        topology = real_file(production, md_files['topology.tpr'])
        trajectory = real_file(production, md_files[f'r{number}.xtc'])
        # The first MD declares who ran it, the second only has the user in the machine
        production.step(f'run{number}', 'biobb Mdrun', [topology], [trajectory], recorded=number == 2,
            agent='Jane Doe' if number == 1 else None,
            environment={'username': 'jdoe', 'hostname': 'node1.cluster', 'cpu_count': 64, 'slurm_job_id': '123'})
        production.step(f'view{number}', 'biobb TrjConv', [trajectory], [production.file('view.xtc', 30, f'dddd{number}')])
        production.write(provenance / f'rep{number}')
    md_files = {f'rep{number}': {
        'topology': File(str(md_files['topology.tpr'])),
        'structure': File(str(md_files['structure.pdb'])),
        'trajectories': [File(str(md_files[f'r{number}.xtc']))],
    } for number in [1, 2]}
    return find_provenance_files(str(provenance)), md_files


def by_id(part: dict) -> dict:
    return {step['id']: step for step in part['steps']}


def test_steps_are_split_between_project_and_mds(project):
    crate_files, md_files = project
    provenance = get_provenance(crate_files, md_files, [])
    project_steps = by_id(provenance['project'])
    assert set(project_steps) == {'build', 'image', 'tpr', 'pdb', 'check'}
    assert set(by_id(provenance['mds']['rep1'])) == {'run1', 'view1'}
    assert set(by_id(provenance['mds']['rep2'])) == {'run2', 'view2'}
    # Files of the common steps are only in the project part
    project_files = {file['id'] for file in provenance['project']['files']}
    md_files_ids = {file['id'] for file in provenance['mds']['rep1']['files']}
    assert md_files_ids.isdisjoint(project_files)
    assert provenance['mds']['rep1']['md_files']['topology'] in project_files


def test_hidden_steps_are_marked(project):
    crate_files, md_files = project
    provenance = get_provenance(crate_files, md_files, [])
    steps = {**by_id(provenance['project']), **by_id(provenance['mds']['rep1'])}
    # All outputs are identical to some input
    assert steps['image'].get('redundant') is True
    # They do not lead to any MD file
    assert steps['check'].get('branch') is True
    assert steps['view1'].get('branch') is True
    for step_id in ['build', 'tpr', 'pdb', 'run1']:
        assert 'redundant' not in steps[step_id] and 'branch' not in steps[step_id]


def test_step_fields(project):
    crate_files, md_files = project
    provenance = get_provenance(crate_files, md_files, [])
    steps = by_id(provenance['project'])
    build = steps['build']
    # Read from the workflow crate, not the crate of the single step
    assert build['workflow'] == 'Setup'
    assert build['parameters'] == {'force_field': 'amber99sb-ildn'}
    assert build['status'] == 'recorded'
    assert 'start' not in build and 'end' not in build
    assert steps['tpr']['parameters']['grompp.mdp'] == {'dt': 0.002, 'ref-t': '300 300'}
    run1 = by_id(provenance['mds']['rep1'])['run1']
    assert run1['status'] == 'completed'
    assert run1['start'] and run1['end']
    # Files with the same content are the same file, with all their names
    system = next(file for file in provenance['project']['files'] if file['id'] == '20-bbbb')
    assert system['names'] == ['system.gro', 'system_img.gro']


def test_user_and_environment(project):
    crate_files, md_files = project
    provenance = get_provenance(crate_files, md_files, [])
    run1 = by_id(provenance['mds']['rep1'])['run1']
    run2 = by_id(provenance['mds']['rep2'])['run2']
    # The declared person is preferred over the username in the machine
    assert run1['user'] == 'Jane Doe'
    assert run2['user'] == 'jdoe'
    # The username is not repeated in the environment and the job id is not kept
    assert run1['environment'] == {'hostname': 'node1.cluster', 'cpu_count': 64}
    # Steps with just the link to the documentation have no environment
    build = by_id(provenance['project'])['build']
    assert 'environment' not in build and 'user' not in build


def test_md_file_missing_in_provenance(project, tmp_path):
    crate_files, md_files = project
    other = tmp_path / 'other.xtc'
    other.write_text('not in the provenance')
    md_files['rep2']['trajectories'] = [File(str(other))]
    with pytest.raises(InputError) as excinfo:
        get_provenance(crate_files, md_files, [])
    assert 'other.xtc' in str(excinfo.value)


def test_no_provenance(tmp_path):
    assert find_provenance_files(str(tmp_path / 'provenance')) == []
    assert get_provenance([], {}, []) is None


class AiidaArchive:
    """Build a small AiiDA archive with the same tables as the real ones: a zipped sqlite database and the file contents."""
    def __init__(self):
        self.nodes = []
        self.links = []
        self.contents = {}

    def node(self, node_type: str, attributes: dict, process_type: str = None, filename: str = None, content: bytes = None) -> int:
        node_id = len(self.nodes) + 1
        repository = {}
        if filename:
            key = hashlib.sha256(content).hexdigest()
            self.contents[key] = content
            repository = {'o': {filename: {'k': key}}}
        self.nodes.append((node_id, f'uuid-{node_id}', node_type, process_type, '',
            f'2026-04-23 14:55:{node_id:02d}.000000', f'2026-04-23 14:56:{node_id:02d}.000000',
            json.dumps(attributes), json.dumps(repository), 1, 1))
        return node_id

    def file(self, filename: str, content: bytes) -> int:
        return self.node('data.core.singlefile.SinglefileData.', {'filename': filename}, filename=filename, content=content)

    def step(self, label: str, inputs: dict, outputs: dict, parameters: dict = None, exit_status: int = 0,
             caller: int = None) -> int:
        plugin = label.lower()
        step_id = self.node('process.calculation.calcjob.CalcJobNode.', {'process_state': 'finished',
            'exit_status': exit_status, 'process_label': f'{label}Calculation', 'version': {'core': '2.6.3', 'plugin': '2.2.1'}},
            process_type=f'aiida.calculations:gromacs.{plugin}')
        code = self.node('data.core.code.installed.InstalledCode.', {'filepath_executable': '/home/someone/gmx'})
        self.links.append((code, step_id, 'code', 'input_calc'))
        if parameters:
            parameters_id = self.node(f'data.gromacs.{plugin}.{label}Parameters.', parameters)
            self.links.append((parameters_id, step_id, 'parameters', 'input_calc'))
        command = self.node('data.core.str.Str.', {'value': f'gmx {plugin}'})
        self.links.append((command, step_id, 'command', 'input_calc'))
        for link_label, input_id in inputs.items(): self.links.append((input_id, step_id, link_label, 'input_calc'))
        for link_label, output_id in outputs.items(): self.links.append((step_id, output_id, link_label, 'create'))
        remote = self.node('data.core.remote.RemoteData.', {'remote_path': '/scratch/somewhere'})
        self.links.append((step_id, remote, 'remote_folder', 'create'))
        if caller: self.links.append((caller, step_id, 'CALL', 'call_calc'))
        return step_id

    def write(self, path, contents: bool = True):
        path.parent.mkdir(parents=True, exist_ok=True)
        database = path.parent / 'db.sqlite3'
        connection = sqlite3.connect(database)
        connection.execute('create table db_dbnode (id, uuid, node_type, process_type, label, ctime, mtime, '
            'attributes, repository_metadata, user_id, dbcomputer_id)')
        connection.execute('create table db_dblink (id integer primary key, input_id, output_id, label, type)')
        connection.execute('create table db_dbuser (id, email, first_name, last_name, institution)')
        connection.execute('create table db_dbcomputer (id, label, hostname)')
        connection.executemany('insert into db_dbnode values (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)', self.nodes)
        connection.executemany('insert into db_dblink (input_id, output_id, label, type) values (?, ?, ?, ?)', self.links)
        connection.execute("insert into db_dbuser values (1, 'jane@somewhere.org', 'Jane', 'Doe', '')")
        connection.execute("insert into db_dbcomputer values (1, 'cluster', 'node1.cluster')")
        connection.commit()
        connection.close()
        with zipfile.ZipFile(path, 'w') as archive:
            archive.writestr('metadata.json', json.dumps({'export_version': 'main_0001', 'key_format': 'sha256'}))
            archive.write(database, 'db.sqlite3')
            if contents:
                for key, content in self.contents.items(): archive.writestr(f'repo/{key}', content)
        database.unlink()


MDP = b"""; Production
integrator = md        ; leap-frog
dt         = 0.002
nsteps     = 5000
ref_t      = 300  300
tc-grps    = Protein Non-Protein
"""


@pytest.fixture
def aiida_project(tmp_path):
    """The system is built with AiiDA and the MD is run with the BioBB, so both pieces are joined by the topology."""
    topology = tmp_path / 'topology.tpr'
    topology.write_bytes(b'the topology')
    structure = tmp_path / 'structure.gro'
    structure.write_bytes(b'the structure')
    trajectory = tmp_path / 'r1.xtc'
    trajectory.write_bytes(b'the trajectory')
    provenance = tmp_path / 'provenance'
    archive = AiidaArchive()
    workflow = archive.node('process.workflow.workchain.WorkChainNode.', {'process_label': 'SetupWorkChain'})
    raw = archive.file('raw.pdb', b'the raw structure')
    system = archive.file('system.gro', structure.read_bytes())
    mdp = archive.file('md.mdp', MDP)
    tpr = archive.file('md.tpr', topology.read_bytes())
    archive.step('Pdb2gmx', {'pdbfile': raw}, {'grofile': system, 'stdout': archive.file('pdb2gmx.out', b'')},
        parameters={'ff': 'oplsaa', 'water': 'spce'}, caller=workflow)
    archive.step('Grompp', {'grofile': system, 'mdpfile': mdp}, {'tprfile': tpr})
    archive.write(provenance / 'setup.aiida')
    crate = Crate('Production')
    crate.step('run1', 'biobb Mdrun', [real_file(crate, topology)], [real_file(crate, trajectory)])
    crate.write(provenance / 'rep1')
    md_files = {'rep1': {'topology': File(str(topology)), 'structure': File(str(structure)), 'trajectories': [File(str(trajectory))]}}
    return provenance, archive, md_files


def test_aiida_archive(aiida_project):
    """AiiDA calculations are read as steps with the same format as the RO-Crates and are joined to them through their files."""
    provenance_directory, _, md_files = aiida_project
    provenance_files = find_provenance_files(str(provenance_directory))
    assert sorted(file.filename for file in provenance_files) == ['ro-crate-metadata.json', 'setup.aiida']
    provenance = get_provenance(provenance_files, md_files, [])
    steps = {step['tool']: step for step in provenance['project']['steps']}
    assert set(steps) == {'aiida_gromacs Pdb2gmx', 'aiida_gromacs Grompp', 'biobb Mdrun'}
    pdb2gmx = steps['aiida_gromacs Pdb2gmx']
    assert pdb2gmx['status'] == 'completed'
    assert pdb2gmx['version'] == '2.2.1'
    assert pdb2gmx['workflow'] == 'SetupWorkChain'
    assert pdb2gmx['user'] == 'Jane Doe'
    assert pdb2gmx['environment'] == {'hostname': 'node1.cluster'}
    # Times are in UTC
    assert pdb2gmx['start'].endswith('+00:00') and pdb2gmx['end'].endswith('+00:00')
    # The code is a path in the machine, so it is not kept
    assert pdb2gmx['parameters'] == {'ff': 'oplsaa', 'water': 'spce', 'command': 'gmx pdb2gmx'}
    # Output folders are not files
    files = {file['id']: file for file in provenance['project']['files']}
    assert sorted(files[file_id]['names'][0] for file_id in pdb2gmx['outputs']) == ['pdb2gmx.out', 'system.gro']
    assert files[pdb2gmx['outputs'][0]]['format'] == 'http://edamontology.org/format_2033'
    # The mdp is parsed as the BioBB do
    grompp = steps['aiida_gromacs Grompp']
    assert grompp['parameters']['grompp.mdp'] == {'integrator': 'md', 'dt': 0.002, 'nsteps': 5000,
        'ref-t': '300  300', 'tc-grps': 'Protein Non-Protein'}
    # The topology written by AiiDA is the one read by the BioBB
    topology_id = provenance['mds']['rep1']['md_files']['topology']
    assert topology_id in grompp['outputs'] and topology_id in steps['biobb Mdrun']['inputs']
    assert files[topology_id]['names'] == ['topology.tpr', 'md.tpr']


def test_aiida_failed_step(aiida_project, tmp_path):
    provenance_directory, archive, md_files = aiida_project
    archive.step('Editconf', {'grofile': 2}, {'grofile': archive.file('box.gro', b'the box')}, exit_status=300)
    archive.write(provenance_directory / 'setup.aiida')
    provenance = get_provenance(find_provenance_files(str(provenance_directory)), md_files, [])
    steps = {step['tool']: step for step in provenance['project']['steps']}
    assert steps['aiida_gromacs Editconf']['status'] == 'failed'
    assert steps['aiida_gromacs Editconf']['branch'] is True


def test_aiida_archive_without_contents(aiida_project):
    """Files can not be linked without their contents."""
    provenance_directory, archive, md_files = aiida_project
    archive.write(provenance_directory / 'setup.aiida', contents=False)
    with pytest.raises(InputError) as excinfo:
        get_provenance(find_provenance_files(str(provenance_directory)), md_files, [])
    assert 'Missing content of file' in str(excinfo.value)


def test_processing_provenance(tmp_path):
    """Our own processing steps are written as a crate which is read like the BioBB ones."""
    def write(name: str, content: str) -> File:
        path = tmp_path / name
        path.write_text(content)
        return File(str(path))
    raw = write('raw.xtc', 'raw frames')
    topology = write('topology.tpr', 'topology')
    converted = write('converted.cif', 'structure')
    imaged = write('imaged.xtc', 'imaged frames')
    imaged_structure = write('imaged.cif', 'imaged structure')
    provenance = ProcessingProvenance('rep1')
    # The trajectory is not converted, so only the structure is a new file
    provenance.record('Convert', [topology, raw], [converted, raw], {}, None, None)
    # Nothing new, so it is not recorded
    provenance.record('SkipFrames', [raw], [raw], {'first_frames': 0}, None, None)
    provenance.record('ImageAndFit', [converted, raw, topology], [imaged_structure, imaged],
        {'image': True, 'translation': [1.5, 0, 0]}, datetime.now().astimezone(), datetime.now().astimezone())
    # The last intermediate file is renamed as the output file
    output = tmp_path / 'trajectory.xtc'
    imaged.rename_to(File(str(output)))
    provenance.set_output_names([File(str(output))])
    crate_file = File(str(tmp_path / 'processing_provenance' / 'ro-crate-metadata.json'))
    provenance.write(crate_file)
    steps, files = read_crates([crate_file])
    by_tool = {step['tool']: step for step in steps.values()}
    assert set(by_tool) == {'MDDB_workflow Convert', 'MDDB_workflow ImageAndFit'}
    convert, image = by_tool['MDDB_workflow Convert'], by_tool['MDDB_workflow ImageAndFit']
    assert convert['workflow'] == 'MDDB_workflow processing: rep1'
    # Steps are linked by the content of their files
    assert convert['outputs'][0] in image['inputs']
    assert [files[file_id]['names'] for file_id in image['outputs']] == [['imaged.cif'], ['trajectory.xtc']]
    assert image['parameters'] == {'image': True, 'translation': '[1.5, 0, 0]'}
    # Only the steps run now have times and the machine
    assert 'start' not in convert and 'environment' not in convert and 'user' not in convert
    assert 'start' in image and image['user'] and image['environment']['hostname']
