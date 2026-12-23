.. _inputs_file_documentation: generated with generate_inputs_docs.py

Input File
==========================

.. note::
   This documentation is automatically generated from the `YAML template file <https://github.com/mmb-irb/MDDB-workflow/blob/master/mddb_workflow/resources/inputs_file_template.yml>`_.

This file defines a set of fields which are then read and used by the workflow.
Every field is explained and example values are provided.

Project metadata
----------------

The following metadata has no effect on the workflow itself, but it will be written to the output metadata file.
These values will be uploaded to the database and then exposed in the project overview.
They may be also useful to search this project using the browser.

``name``
~~~~~~~~

Write a brief description or title for this trajectory for the overview page.
This name may be used by the client to search the trajectory in the database.
The name is displayed in the overview page.

Default: ``My project``

``description``
~~~~~~~~~~~~~~~

Write additional comments about the project.
The description is displayed in the overview page.



::

	description: My project description

``authors``
~~~~~~~~~~~

Write author names.
Authors are displayed in the overview page.

.. warning::
 Check already existing values for this field to avoid making duplicates.



::

	authors:
	  - My name
	  - My partner's name

``groups``
~~~~~~~~~~

Write author group name/s.
The group is displayed in the overview page.

.. warning::
 Check already existing values for this field to avoid making duplicates.



::

	groups:
	  - My group
	  - My partner's group

``contact``
~~~~~~~~~~~

How to contact the authors (e.g. a mail).
The contact is displayed in the overview page.

``program``
~~~~~~~~~~~

Program (software) name which carried the trajectory and its version.
Program and version are both displayed in the overview page.

.. warning::
 Check already existing values for this field to avoid making duplicates.



::

	program: GROMACS

``version``
~~~~~~~~~~~



::

	version: 2024.2

``type``
~~~~~~~~

Type of molecular dynamics.
At this moment there are only two options in this field: `trajectory` and `ensemble`.

.. note::
 This field has an effect on the client: some time-dependent analysis will change the labels of their axes in order to make sense. For instance RMSD X axis will be labeled as `frames` instead of `time`.



::

	type: trajectory

``method``
~~~~~~~~~~

MD method is displayed in the overview.
e.g. Classical MD, Targeted MD, Biased MD (Accelerated Weighted Ensemble), Enhanced sampling (Hamiltonian Replica Exchange) ...



::

	method: Classical MD

``license``
~~~~~~~~~~~

License and link to the license web page.
The license is displayed in the overview page.
Under the license there is a `More information` button.
The link is used to redirect the user when this button is clicked.



::

	license: This trajectory dataset is released under a Creative Commons Attribution 4.0 International Public License

``linkcense``
~~~~~~~~~~~~~



::

	linkcense: https://creativecommons.org/licenses/by/4.0/

``citation``
~~~~~~~~~~~~

Citation for refering this simulation or related paper.
The citation is displayed in the overview page.
To set a citation use the following instructions:
to add a line break type '(br)' inside the citation string,
to add superior text type '^' before each character.

``thanks``
~~~~~~~~~~

Acknowledgements to be shown in the overview page.



::

	thanks: I would like to thank my funders...

``accession``
~~~~~~~~~~~~~

OPTIONAL: Use this field to force a custom accession.
Accession is a short code to refer this project in your local database.
If no accession is forced then a default formatted accession will be generated when loading the project.

References
----------

References to other databases to enrich our data.

``links``
~~~~~~~~~

Links to somewhere related to the simulation.
These links are displayed in the overview page.
MolSSI uses this field to find simulations in our database and place the embed viewer in their website.
You must fit to the standard when adding a new MolSSI simulation.
If ping is set to true then the API will ping the correspoding URL every time the project is accessed.

.. note::
 This field has no effect in our workflow BUT others may rely on it.



::

	links:
	  - name: First data source
	  url: https://data.source.org/
	  - name: Second data source
	  url: https://mydata.com/
	  ping: true

``pdb_ids``
~~~~~~~~~~~

Set the source pdb ids of the trajectory structure
Additional data from the pdb is harvested by the loader while uploading to the database
This data is displayed in the overview page



::

	pdb_ids:
	  - 6ACS
	  - 6M0J

``forced_references``
~~~~~~~~~~~~~~~~~~~~~

Set which reference sequences must be used in order to map residues in the structure of the simulation.
UniProt accession ids are accepted.
Forced references may be not provided or just cover the structure partially.
Then a blast will be run for each orphan chain sequence.
In addition, UniProt accession ids may be guessed from the PDB ids, when provided.

Forced references may be provided as a list.
In this scenario UniProt sequences are aligned to chain sequences to guess which UniProt belongs to each chain.
Forced references may be provided as a dictionary.
Then the user specifies which reference belongs to each chain.
Use the "noref" flag to mark a chain as "no referable" (e.g. antibodies, synthetic constructs).



::

	forced_references:
	  - Q9BYF1
	  - P0DTC2
	forced_references:
	  A: Q9BYF1
	  B: P0DTC2
	  C: noref

``forced_ligands``
~~~~~~~~~~~~~~~~~~

Set ligands to force in the simulation. This input is optional.
Ligands are found automatically from the InChI keys of the molecules in the structure.
Use this input only to correct or complete the automatic detection, e.g. to force which residues are a ligand,
to name it or to give its accession when the molecule is not found in PubChem.
If a pubchem accession is passed then it is used.
Otherwise, the pubchem accession is found using other database accessions.
Each ligand must have at least one of the following attributes:

- pubchem: the PubChem accession

- drugbank: the DrugBank accession

- chembl: the ChEMBL accession

Optionally, the following attributes may be provided:

- vmd_selection: a list of vmd selections to force the mapping (chain D)

- name: the name of the ligand to be displayed in the web client

Ligands are mapped in the standard topology file.
In addition, an RMSD analysis is run for every ligand, found automatically or forced.

The former name of this input ("ligands") is still accepted.



::

	forced_ligands:
	  - pubchem: 1986
	  - drugbank: DB00945

``forced_lipids``
~~~~~~~~~~~~~~~~~

Set residue names to be treated as lipids.
Lipids are identified from their structure following the LIPID MAPS categories, synthetic lipids included
(e.g. ionizable lipids), and then their InChI keys are searched in SwissLipids and LIPID MAPS.
Add here the residue names of lipids whose structure is not recognised to treat them as lipids.
Residues classified as fatty which are not recognised as lipids make the workflow fail when there are enough
of them to be part of a membrane (24 molecules), use the flag "-m lipids" to bypass the check and not treat them as lipids.
In coarse grained systems lipids are identified by residue name or by Martini bead names (e.g. C1A, D2A... tails),
so these names are added to the known ones (e.g. for lipids of other force fields).



::

	forced_lipids:
	  - OCA

Simulation metadata
-------------------

Simulation parameters.

.. tip::
   Someday this will be automatically mined.



``framestep``
~~~~~~~~~~~~~

Time framestep in nanoseconds (ns).
Time between each snapshot/frame.
May be None if this is not a trajectory, but an ensemble.
Framestep is an important value since it is used in many graph axes in the web client.



::

	framestep: 0.01 # ns

``timestep``
~~~~~~~~~~~~

The rest of values are displayed in the web client as trajectory metadata.
These values do not affect other outcomes in the workflow.
Simulation timestep in femtoseconds (fs).
Time step used for the numerical integration of the simulation.



::

	timestep: 2 # fs

``temp``
~~~~~~~~

Temperature in Kelvin (K).



::

	temp: 310 # K

``mintemp``
~~~~~~~~~~~

Minimum and maximum temperatures in Kelvin (K).
Fill these fields only when the temperature is not constant (e.g. simulated annealing).
Leave 'temp' empty then, since a constant temperature and a temperature range can not be set together.
Both fields must be set together.



::

	mintemp: 300 # K
	  maxtemp: 400 # K

``maxtemp``
~~~~~~~~~~~

``ensemble``
~~~~~~~~~~~~

Ensemble
e.g. NVT, NPT, etc.

.. warning::
 Check already existing values for this field to avoid making duplicates.



::

	ensemble: NPT

``ff``
~~~~~~

Force fields.

.. warning::
 Check already existing values for this field to avoid making duplicates.



::

	ff:
	  - Amber ff14SB
	  - GLYCAM-06j

``wat``
~~~~~~~

Water force fields.

.. warning::
 Check already existing values for this field to avoid making duplicates.



::

	wat: TIP3P

Analysis parameters
-------------------

These fields have an impact in the analysis workflow.

``interactions``
~~~~~~~~~~~~~~~~

Set which are the interesting interactions to be analyzed.
A bunch of interaction-specific analyses will be run for each interaction and displayed in the web client.

Interactions are defined by the 'agents' which are meant to interact pairwise.
An 'agent' may be anything, even a group of unrelated molecules.
Atoms of different agents which are close enought will be considered as interface atoms.
These atoms will be the ones considered in interface analyses.
If no interface atoms are found then the interaction is considered not valid and the user is warned.

Interactions are uploaded to the database as part of the project metadata and as an independent analysis.
Project metadata includes the interaction name, agents name and agent atom selections (`VMD syntax <https://www.ks.uiuc.edu/Research/vmd/vmd-1.3/ug/node132.html>`_).
Analysis data includes also every agent atom indices (both the whole agent and the interface only).

Each interaction has the following attributes:

- name: a string tag used to relate interaction analyses data with their corresponding atoms. In addition, the name is used to label the corresponding analyses in the web client.

- agent_1: the name of the first agent in the interaction, which is used to label in the client.

- selection_1: the VMD selection of the first agent in the interaction.

- agent_2: the name of the second agent in the interaction, which is used to label in the client.

- selection_2: the VMD selection of the second agent in the interaction.

- distance_cutoff (optional): the distance used to determine which atoms are in the interface (in Å).

The default value is intended for atomistic simulations.
Thus coarse grain interactions may need manual input distance cutoff.



::

	interactions:
	  - name: protein-ligand interaction
	  agent_1: protein
	  selection_1: not resname lig
	  agent_2: ligand
	  selection_2: resname lig
	  - name: domain-domain interaction
	  agent_1: domain 1
	  selection_1: resid 2 to 291
	  agent_2: domain 2
	  selection_2: resid 2 to 291
	  - name: dna-dna hybridization
	  agent_1: strain A
	  selection_1: chain A
	  agent_2: strain B
	  selection_2: chain B
	  distance_cutoff: 10

``pbc_selection``
~~~~~~~~~~~~~~~~~

Set those residues which are under periodic boundary conditions (PBC).
These residues are excluded from the imaging centering and fitting.
These residues are excluded in the follwoing analyses:

- RMSD: Sudden jumps in PBC residues result in non-sense high peaks

- RMSD per residue: Sudden jumps in PBC residues result in non-sense high peaks

- RMSD pairwise: Sudden jumps in PBC residues result in non-sense high peaks

- TM score: Sudden jumps in PBC residues result in non-sense high peaks

- RGYR: Sudden jumps in PBC residues result in non-sense high changes

- RMSF: Sudden jumps in PBC residues result in non-sense high peaks

- PCA: Sudden jumps make not sense in PCA and they eclipse non-PBC movements

- SASA: Residues close to the boundary will be considered exposed to solvent while they may be not

- Pockets: Residues close to the boundary may be considered to have pockets while they have not.

.. tip::
   This isn't really possible because fpocket doesn't allow you to intelligently "discard" atoms.
   If you remove atoms so it doesn't find pockets in them then
   pockets can appear in the sites occupied by those atoms.
   For now, we discard the entire analysis when there's something in PBC and that's it.

- Clusters: Since Clustering is RMSD-based it has the same limitations

If this field is set to 'auto' then PBC residues are set automatically.
Solvent, counter ions and membrane lipids are selected in this cases.
Lipids are selected only when there are at least 24 lipid molecules, the minimum of a membrane leaflet.
Note that these are the most tipical residues under periodic boundary conditions.
You may also add your own selection to the automatic one using 'auto + <selection>' (e.g. auto + resname LIG).

This field is also useful for those scenarions with several protein or nucleic acid molecules floating around.
In this situation you can not image and fit all molecules.
You must focus in one molecule and let the others stay in periodic boundary conditions.

These residues are defined using `VMD selection language <https://www.ks.uiuc.edu/Research/vmd/vmd-1.3/ug/node132.html>`_.



::

	pbc_selection: auto
	pbc_selection: auto + resname LIG
	pbc_selection: chain X

Default: ``auto``

``cg_selection``
~~~~~~~~~~~~~~~~

Set those atoms which are not actual "atoms" but coarse grained (CG) beads.
Atom selections are defined using `VMD selection language <https://www.ks.uiuc.edu/Research/vmd/vmd-1.3/ug/node132.html>`_.
Use the flag 'auto' to guess them from the force fields, atom names, atoms per residue and bond lengths.

.. warning::
 EXPERIMENTAL INPUT



Default: ``auto``

``ua_selection``
~~~~~~~~~~~~~~~~

Set those atoms which belong to united atom (UA) residues, where carbons have their hydrogens absorbed (e.g. GROMOS, Berger lipids).
Note that polar hydrogens may be still present.
These residues are skipped where explicit hydrogens are needed (e.g. InChI keys).
Their atoms may also have less bonds in the coherent bonds test (e.g. a terminal methyl is a carbon with 1 bond).
Atom selections are defined using `VMD selection language <https://www.ks.uiuc.edu/Research/vmd/vmd-1.3/ug/node132.html>`_.
Use the flag 'auto' to guess them by looking for carbons with missing hydrogens.

.. warning::
 EXPERIMENTAL INPUT



Default: ``auto``

``dummy_selection``
~~~~~~~~~~~~~~~~~~~

Set those atoms which are not real atoms but dummy atoms thus representing other entities.
These dummy atoms are used in some methodologies such as alchemical bonds
Atom selections are defined using `VMD selection language <https://www.ks.uiuc.edu/Research/vmd/vmd-1.3/ug/node132.html>`_.
Use the flag 'auto' to guess them by their atom names (e.g. MW, LP1, EPW and those starting with DM).
NEVER FORGET: We already tried to guess dummy atoms by looking at atoms with mass = 0
NEVER FORGET: However there are many exceptions where both hydrogens and heavy atoms have mass 0 and are not dummy.

.. warning::
 EXPERIMENTAL INPUT



Default: ``auto``

``qm_selection``
~~~~~~~~~~~~~~~~

Set those atoms which are treated with quantum mechanics (QM) in QM/MM simulations.
Atom selections are defined using `VMD selection language <https://www.ks.uiuc.edu/Research/vmd/vmd-1.3/ug/node132.html>`_.

.. warning::
 This inputs is not yet implemented



``forced_class_selections``
~~~~~~~~~~~~~~~~~~~~~~~~~~~

Set forced molecule classifications (e.g. protein, nucleic, etc.)
This fields is particularly useful when dealing with systems where not even standard residue names are respected
This may happen in some "strongly customized" coarse grains

.. warning::
 EXPERIMENTAL INPUT



::

	forced_class_selections:
	  protein: not resname ADX
	  other: resname ADX

Representation parameters
-------------------------

These fields have an impact in the display of the simulation once in the web client

``chainnames``
~~~~~~~~~~~~~~

Set optional custom chain names which may be longer than a single letter.
This names are used to label chains in the web client.



::

	chainnames:
	  A: Protein
	  B: Ligand

``customs``
~~~~~~~~~~~

The web client sets some default representations (molecular viewer configurations).
They highlight important features in the structure according to the topology reference or interactions.
In addition, you may set extra customized representations which are interesting for you.
These representations will be available in the web client.

.. warning::
 Make sure whatever you want to represent is not already represented by default or it will be duplicated.



::

	customs:
	  - name: A custom view focusing on an interesting residue
	  representations:
	  - name: The very interesing residue
	  selection: VIR
	  type: ball+stick
	  color: element
	  - name: The resting boring molecule
	  selection: not VIR
	  type: cartoon
	  color: chainid

``orientation``
~~~~~~~~~~~~~~~

Set a specific starting orientation for the web client viewer.
Normally this is done once the simulation has been uploaded since there is no easy way to get the orientation before.



::

	  [
	  72.05997406618104,
	  21.871748915422142,
	  47.89720038949639,
	  0,
	  34.3234627961572,
	  42.053333152877315,
	  -70.84188126104011,
	  0,
	  -39.93012781662099,
	  75.61943426331311,
	  25.542927052994127,
	  0,
	  -63.015499114990234,
	  -33.07249975204468,
	  -39.439000606536865,
	  1
	  ]

Collections
-----------

Set also additional collection related metadata values.

``collections``
~~~~~~~~~~~~~~~

Set to which collection does this simulation belong to.
This allows to freely group simulations together
The collection may also provide additional reference data further
For instance a description of the whole dataset
If you want to include this simulation in an already exsiting collection then use its id
If you want to create a new "collection id" please use short ids with no weird signs
e.g. cv19, model, abc, ...

``cv19_unit``
~~~~~~~~~~~~~

BioExcel-CV19 specific metadata fields.
Set which family does this trajectory belong to.
Supported units:

- RBD-ACE2

- RBD

- ACE2

- Spike

- 3CLpro

- PLpro

- Polymerase

- E protein

- Exoribonuclease

- Other

``cv19_startconf``
~~~~~~~~~~~~~~~~~~

Set some additional inputs requested by the referees.

- Starting conformation of the spike (options: close, 1 open, 2 open, 3 open)

- Are there antibodies? (e.g. true)

- Are there nanobodies? (e.g. false)

``cv19_abs``
~~~~~~~~~~~~

``cv19_nanobs``
~~~~~~~~~~~~~~~

Additional metadata
-------------------

``metadditions``
~~~~~~~~~~~~~~~~

Set any additional metadata
Field names and values are fully costumizable
This data will be stored in the database, in the project metadata, and they will be accessible to read
This data will be also recovered when downloading the inputs file from the API
However these fields will have no further effects on the workflow, API or web client
API queries based on these fields are supported but the integration in the client is limited



::

	  add_meta:
	  my_custom_field: 42
	  my_custom_field_2: whatever

Input files
-----------

Directories for every MD in the project.
Input file paths for topology, trajectory and structure.
Note that all these values may be specified thorugh command line as well.

.. note::
 These files have been passed to the workflow through command line traditionally.

.. note::
 Now the inputs file also provides this option.



``input_topology_filepath``
~~~~~~~~~~~~~~~~~~~~~~~~~~~

Each projects contain one and only one topology
Exceptionally a structure may be used instead of a topology if the topology is missing
To do so, set 'input_topology_filepath: no' and pass the input_structure_filepath argument

``input_structure_filepath``
~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The input structure file is optional (except when the topology is missing)

``input_trajectory_filepaths``
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

You can set input trajectory filepath generic for the whole project here.
However it makes more sense setting this value separatedly for each MD.

``mds``
~~~~~~~

Each project may contain several Molecular Dynamics (MD).
Each MD is to be stored in an independent folder when running the workflow.
Each MD must have a different name, which will be used also to assign directories in the workflow.

MDs may include additional metadata to overwrite the project metadata for a specific case.



::

	mds:
	  - name: replica 310 K
	  mdir: replica_1
	  input_trajectory_filepaths: my_raw_trajectory_1.nc
	  temp: 310
	  - name: replica 311 K
	  mdir: replica_2
	  input_trajectory_filepaths: my_raw_trajectory_2.nc
	  temp: 311

``mdref``
~~~~~~~~~

Also the reference MD is to be defined by providing the index of the MDs list.
If there is not an MD which is more important than others then simply set the first MD (0) as the reference.



::

	mdref: 0

``dataset_path``
~~~~~~~~~~~~~~~~

Path to the dataset storage file for the Dataset object.

Workflow control parameters
---------------------------

These fields have an effect in the workflow but they are NOT propagated to the database.
They are not metadata, but instructions on how the workflow must process the inputs.
All these values may be passed through command line as well.
Note that values passed through command line override the ones in this file.

``filter_selection``
~~~~~~~~~~~~~~~~~~~~

Set atoms to be filtered (removed) from the topology and trajectory.
Use a VMD selection to filter specific atoms.
Set 'auto' to filter water and counter ions.
Equivalent to the "-filt" command line argument.
It may also be set for a specific MD inside the 'mds' list (e.g. a replica which comes with water while others do not).



::

	filter_selection: resname SOL or resname NA

Default: ``auto``

``image``
~~~~~~~~~

Set if the trajectory is to be imaged so atoms stay in the PBC box.
See the "pbc_selection" field for more information.
Use 'auto' to image only if non-PBC molecules are split by the box boundaries in some frames.
If the image was not done and the trajectory integrity test fails then the workflow is run again with the image.
Equivalent to the "-img" command line argument.



::

	image: true

Default: ``auto``

``translation``
~~~~~~~~~~~~~~~

Set the translation (x y z in nm) applied to the trajectory before imaging.
The goal is that non-PBC molecules are not split by the box boundaries in the first frame.
Use 'auto' to find a translation which places the box boundaries away from non-PBC atoms.
If all atoms are PBC then lipids are used instead, so membranes are not split along their normal.
This has no effect if the trajectory is not to be imaged.
Equivalent to the "-trans" command line argument.



::

	translation: [0.5, -1, 0]

Default: ``auto``

``fit``
~~~~~~~

Set if the trajectory is to be fitted (both rotation and translation).
The fitting minimizes the RMSD of the protein and nucleic acid backbone.
Equivalent to the "-fit" command line argument.



::

	fit: true

Default: ``auto``

``chainer``
~~~~~~~~~~~

Set chains in the processed structure.
Use a dict where keys are chain letters and values are VMD selections.
Use the 'auto' key to set a new chain per fragment (i.e. covalently bonded atoms) in the selection.
Entries are applied in order so the last ones overwrite the previous ones.
Atoms out of all selections keep their original chain.
Note that the automatic fix of missing chains is skipped when this field is passed.
The automatic fix is good enough for most scenarios, this field is only used to manually fix the exceptions.



::

	chainer:
	  A: protein and resid 1 to 300
	  B: protein and resid 301 to 600
	  M: resname POPC POPE
	  auto: nucleic

``skip_frames``
~~~~~~~~~~~~~~~

Set a number of frames to be excluded from the beginning of the trajectory of each MD.
Use a dict where keys are MD indices (starting at 0, as in 'mdref') and values are the number of frames to skip.
Negative numbers exclude frames from the end instead; use a list to exclude frames from both ends.
An incomplete last frame (e.g. after an interrupted simulation or file transfer) counts as one frame.
Otherwise trajectories with an incomplete last frame are not processed.
MDs out of this dict keep all their frames.
These frames are removed before any other processing step (e.g. filtering, imaging or fitting).
Note that frames are counted after merging all input trajectory files of the MD.
Equivalent to the "-skip" ("--skip_frames") command line argument.



::

	skip_frames:
	  0: 100
	  1: -1
	  2: [50, -1]

``mercy``
~~~~~~~~~

Set which checkings are allowed to fail without killing the process.
Set 'true' to allow all checkings to fail.
Available checkings: stabonds, cohbonds, intrajrity, pbcontacts, elements, refseq, interact, ligands, lipids, chains, largeaa, disulfide
Equivalent to the "-m" ("--mercy") command line argument.



::

	mercy:
	  - stabonds
	  - refseq

``trust``
~~~~~~~~~

Set which checkings are to be skipped.
Set 'true' to skip all checkings.
Available checkings: stabonds, cohbonds, intrajrity, pbcontacts
Equivalent to the "-t" ("--trust") command line argument.



::

	trust:
	  - intrajrity

``faith``
~~~~~~~~~

Force-skip all data processing thus asuming inputs are already processed.
WARNING: Do not use this field if you don't know what you are doing.
WARNING: This may lead to several silent errors.
Equivalent to the "-f" ("--faith") command line argument.



::

	faith: true

