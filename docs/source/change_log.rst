=========
Changelog
=========

All notable changes to this project will be documented in this file.

The format is based on `Keep a Changelog <https://keepachangelog.com/en/1.0.0/>`_,
and this project adheres to `Semantic Versioning <https://semver.org/spec/v2.0.0.html>`_.

[Unreleased]
============

Added
-----
- PDB references have an ``image`` with the PDBe image of the first assembly (transparent background, axes removed),
  saved in ``reference_images/`` next to the references file and uploaded by the loader together with the reference
- The provenance goes on through the processing of the input files: every MD gets its own RO-Crate
  (``processing_provenance/ro-crate-metadata.json``) with the processing steps as ``MDDB_workflow`` tools (e.g.
  ``MDDB_workflow ImageAndFit``), their parameters (e.g. the translation actually used in the imaging), times and
  execution environment, so the provenance reaches the output structure, trajectory and topology. Projects processed
  before with input provenance must be processed again (``-ow inpro``)
- AiiDA archives (``.aiida``) are read again as provenance, from the same provenance directory (``-prov``) as the
  RO-Crates. Their calculations become steps with the same format (tool, status, parameters, parsed mdp, times, user
  and machine) and their files get the same cksums from the file contents in the archive, so AiiDA and BioBB steps
  are joined in the same graph
- Secondary structure analysis (``dssp``): the DSSP code of every protein residue along the trajectory, assigned by
  ``gmx dssp`` (DSSP 4, with polyproline II helices), in ``mda.dssp.json``. It reads up to 1000 frames, fewer for
  proteins over 4000 residues so the file stays under 4 MB. New ``dssp`` analyses have version 0.0.1

Changed
-------
- The imaging and the fit no longer use Gromacs. The fit is our own (mass weighted rot+trans, as Gromacs does) and it
  rotates the boxes along with the coordinates, so the box rotation pass after the fit is gone, and so are the PDB
  intermediate files and the ``.index.ndx`` file written in the working directory
- Check if a trajectory is already fitted with 10 frames instead of 3, and by looking for a group of atoms which does
  not rotate (less than 1 degree): the atoms not under PBC (also with the ions), the protein, the nucleic acids and
  every chain, with the usual atom picks and weights, and the group of consecutive residues whose center does not
  move, which is now found with a nearest neighbour search instead of trying every group. This finds trajectories
  fitted to a part of the system or with the counter ions, and raw trajectories split by the box are no longer taken
  as fitted. The rotation gain of the whole system and the least moving region checks are removed
- Calculate the area per lipid (``apl``) with our own periodic 2D Voronoi tessellation of every leaflet, compiled with
  numba, instead of FATSLiM. The area of a lipid is the area of the cell of its head atom, like in LiPyphilic's
  ``AreaPerLipid``, and protein backbone atoms (CA, or BB in Martini) within 10 Å of the head atoms of a leaflet are
  seeds too, so the area the protein occupies is no longer given to the lipids around it (the ``exclude_sel`` of
  LiPyphilic 0.13, which is not released). Areas are those of LiPyphilic to 0.005 Å², 10 to 40 times faster than
  LiPyphilic. Systems without protein are analysed too, and hexagonal boxes work as well as orthorhombic ones; boxes
  tilted out of the membrane plane are skipped
- The ``apl`` maps have, at every grid point, the area of the lipid whose cell has the point averaged over the frames,
  and no value (-1) where protein cells have the point in half the frames or more, instead of an interpolation. Grid
  points are at fixed fractions of the box, so they cover the whole periodic box and follow it when it changes size.
  New ``apl`` analyses have version 0.2.0
- Screenshots (project, clusters and markov) are WebP with a transparent background instead of JPG, so they look good
  in dark mode. VMD renders them over white and over black and the transparency comes from the difference, so white
  parts of the molecule are kept
- The pockets analysis (``pockets``) follows all selected pockets in a single mdpocket run instead of one run per
  pocket, since every run repeats the whole pocket search in every frame. The frames of this run are split in chunks
  analysed in parallel, one per CPU as long as there is memory for all of them (SLURM and cgroup limits included),
  and alpha spheres and atoms are split among pockets with the rules mdpocket uses.
  Pocket volumes use fpocket's own Monte Carlo method with a seeded generator, so they are reproducible. Pocket grids
  and atoms are those of the previous analysis and volumes differ within mdpocket's own noise (about 2% per frame),
  while the analysis is about 15 times faster on 16 CPUs. Per-pocket ``.dx`` grids are no longer written: mdpocket
  does not read them and the loader does not upload them, and they were most of the output disk. fpocket is pinned to
  version 4 in the environment, since the analysis copies its rules and volume method.
  New ``pockets`` analyses have version 0.0.2, so older ones, whose volumes may be shifted (see Fixed), are outdated

Removed
-------
- Remove the biobb_mem dependency, only used for the FATSLiM area per lipid. LiPyphilic (thickness) and pygorder
  (lipid order), which came with it, are now required directly. Environments no longer get biobb_common, FATSLiM and
  MDAHOLE2

Fixed
-----
- Pockets analysis: frames where mdpocket finds no pocket at all no longer shift the volumes of the following frames
  (they have volume 0), a pocket run interrupted half way is no longer taken as finished when the analysis is resumed,
  pockets are followed only along the complete frames of the trajectory, and a failed analysis no longer leaves the
  process in the MD directory
- Clusters analysis: trajectories longer than 100,000 frames are clustered every few frames, evenly in time (the step
  of the other analyses with a frames limit), instead of running out of memory: HDBSCAN memory and time grow with the
  square of the frames, and a 1,000,001-frame trajectory needed ~160 GB (now 1.8 GB and 2 minutes). Frame numbers stay
  frames of the whole trajectory and a new ``step`` key gives the spacing. Shorter trajectories give the same output,
  so the version stays 0.2.0
- Automatic PBC selection (``pbc_selection: auto``): lipids are PBC only when there are at least 24 lipid molecules,
  the minimum of a membrane leaflet in the membrane mapping. Before, fewer lipids, such as a fatty acid or a steroid
  hormone bound to a protein, were PBC too, so they were not imaged with the protein, they were left out of the RMSD,
  RMSF, clusters and other analyses, and the pockets analysis was skipped. Lipids split in several bonded residues
  count as one molecule. Projects with such ligands processed before must be processed again

[0.1.15] - 2026-12-01
=====================

Added
-----
- Add a local InterProScan flag (``-lip``) to run the ``chains`` task with a local InterProScan 6.0.3.0 (InterPro
  111.0 data) instead of the remote EBI service, which fails when it is overloaded. It needs Nextflow and Apptainer,
  Singularity or Docker, and is set up once with ``python -m mddb_workflow.utils.interproscan --setup`` (about 37 GB).
  Known sequences take their precalculated matches from the InterPro Matches API while it serves the same InterPro
  release as the local data, so results never mix releases. Results
  have the same format as remote ones but lack the licensed analyses (Phobius, SignalP) and InterPro-N
- Remake chain references with the local InterProScan with ``mwf upref -rt chains``. ``-w`` runs several sequences
  at once, and with no loader (``-ld``) the references are only made, in a directory shared by all nodes and processes,
  so the work can be split in SLURM array tasks and every sequence is run once

- Read the provenance RO-Crates written by the BioBB from the ``provenance`` directory (``-prov``). Crates are joined
  through the cksums of their files and the steps are found by walking back from the files of every MD. Steps
  common to all MDs go to the project metadata (``PROVENANCE``) and the rest to the metadata of every MD. Steps
  whose outputs are identical to their inputs are marked as ``redundant`` and steps not leading to any MD file as
  ``branch``, so they can be hidden by default. Every step also keeps who ran it (``user``: the declared person
  or else the username in the machine) and the machine where it ran (``environment``)

Changed
-------
- Run the remote InterProScan of the ``chains`` task with the EBI InterProScan 6 service (``iprscan6``) instead of
  InterProScan 5. New chain references have version 0.2: InterProScan 6 names some member databases differently
  (e.g. ``Pfam`` instead of ``PFAM``) and changed a few match fields
- Stop the ``chains`` task with an error when the remote InterProScan jobs do not finish in 5 minutes. Before, the
  task ended as done and the missing chains were never requested again
- Average the ``apl`` maps of every leaflet over up to 100 frames spread along the trajectory, the frames of the
  other membrane analyses. It needs biobb_mem 5.4.0, whose FATSLiM blocks read the trajectory: before, FATSLiM got
  only the structure coordinates. The median and standard deviation are those of every lipid in every frame.
  New ``apl`` analyses have version 0.1.0
- Rename the ``ligands`` input to ``forced_ligands``, since ligands are found automatically from their InChI keys and
  this input only forces them. The old name is still accepted

Removed
-------
- Remove the AiiDA provenance input (``-ad``) and its ``aiidata`` task, replaced by the provenance RO-Crates

Fixed
-----
- Store the ``apl`` grid coordinates in Å, as the client shows them, instead of nm
- Filter Gromacs ``.top`` topologies with our own filter, since pytraj can not write them. Local ``.itp`` files are
  written inside the new topology and molecules which keep only some of their atoms get a new definition
- Make the release with the default GitHub token instead of a personal one, which expired. The container image
  publication is started from the release once the tag is pushed

[0.1.14] - 2026-11-18
=====================

Changed
-------
- Count only RMSD jumps further from the average than the xtc precision in the trajectory integrity test

Fixed
-----
- Skip the dependency check in packaged installs (e.g. bioconda) which do not include ``environment.yml``
- Push the release tag with a personal token so it triggers the container image publication

[0.1.13] - 2026-11-18
=====================

Added
-----
- Check the installed dependencies against ``environment.yml`` when running ``mwf``
- Add the quickhash (sampled XXH64) of the biobb provenance files
- Allow ``filter_selection`` per MD, like image and fit
- Write the box of every replica in its MD metadata when it differs from the reference replica
- Update and load the metadata of every MD along with the project metadata in ``mwf uproj``
- Save the cell shift and the two sides of the closest cross-PBC contacts in the warning
- Allow publishing the container image of an existing version manually

Changed
-------
- Calculate the order of every tail of lipids split in several residues

Fixed
-----
- Write dihedral energies as python floats so they are JSON serializable
- Fix helical parameters with long paths (Curves+ truncated them) and with sequences without A/T bases
- Ignore the bond between rigid water hydrogens when mining PSF and prmtop topologies
- Guess bonded atoms named CS as carbon, not caesium
- Do not merge residues with a repeated label into older residues when reading PDB files
- Read PDB residue numbers which switch from decimal to hexadecimal after 9999

[0.1.12] - 2026-11-16
=====================

Added
-----
- Add inputs validation with Pydantic and autofill of the inputs file
- Add the ``mwf upref`` command to update references, using the loader and a cache
- Add the ``mwf uproj`` command to update outdated projects, including their membrane mapping
- Add the ``mwf view`` and ``mwf ds view`` commands to open VMD with the most processed structure and trajectory, with an atom selection option and the PBC box shown
- Add the ``mwf ds logs`` and ``mwf ds load`` commands, the ``-qi`` filter by inputs fields and the ``--get`` option of ``mwf ds inputs``
- Allow ``mwf ds inputs`` to edit or create a single field and to list the existing inputs files
- Reuse the job script from a previous run in ``mwf ds run``
- Add the ``ua_selection`` and ``qm_selection`` inputs and guess coarse grained atoms with ``cg_selection: auto``
- Add the ``forced_lipids`` input and the lipids mercy flag
- Add a flag to skip frames, a local BLAST flag (``-lb``) and BLAST as optional dependency
- Allow some console-only arguments in the inputs file and a manual chainer in ``mwf run``
- Add the simulation box and cross-PBC contacts checks
- Add an early PCA-based clustering prototype
- Add early ComPASS (allostery) and LEGOLAS (chemical shifts) implementations, not yet in conda
- Classify amphiphilic aggregates as bilayers, vesicles or micelles, with midplane leaflets, and map coarse grained lipids
- Recognise lipids from their structure with SMARTS of the LIPID MAPS categories
- Add automatic multimerism, all atom / coarse grained, nucleic and protein-nucleic complex system keywords
- Note protein and nucleic sequence lengths and RMSD time splits in the MD metadata
- Add CHARMM and Amber nucleic acid residue names
- Add descriptions, client data and VMD scripts to warnings
- Get InChI keys from MDDB, run InChI key generation in parallel and version InChI key references
- Export the heaviest topology fields to binary files when they do not fit in Mongo
- Write structures in mmCIF and name chains with no limit (big reform)
- Add the ``--energies_engine`` option of ``mwf run`` to choose the engine of the energies analysis: ``cmip``
  (default) or ``gridfree``, Coulomb with a sigmoidal distance-dependent dielectric and CMIP's van der Waals
  parameters, summed over atom pairs with no grid. On experimental binding data grid-free ranks better than CMIP on
  PL-REX and SKEMPI-40, and as well within the uncertainty on FEP+ and protein-nucleic acid complexes, and it is
  100-200 times faster per frame (see ``test/benchmarks/energies/README.md``). It reads frames straight from the
  trajectory, uses a numba kernel with the CPUs given to a SLURM job, has no atom limit, and calculates frames whose
  agents are more than 30 Å apart
- Environments created before this version lack numba, which the grid-free engine needs: update them with
  ``conda env update --file envs/environment.yml``. Otherwise a run that asks for the grid-free energies stops at its
  start, saying so
- Write the engine and its parameters in every energies output (``engine`` and ``parameters`` fields)

Changed
-------
- Replace the Gromacs no-jump with our own no-jump which keeps molecules together
- Add an automatic translation step and smarter defaults to the imaging protocol
- Keep the box rotated after fitting and ignore it when the trajectory was fitted without rotation
- Fit the trajectory integrity bimodality with gammas on jumps scaled per bond, support rotated boxes and detect permanent fragment breaks
- Find leaflets from local lipid normals inside hydrophobic cores, like FATSLiM, and run LeafletFinder with periodic boundaries
- Calculate lipid order only for flat bilayers, reading every coarse grained tail bead from gorder
- Count all lipid contacts with numpy and reduce memory usage
- Bump the versions of the membrane analyses changed by the new membrane mapping
- Rework the interactions and chemical shifts output formats
- Select automatic interaction agents by chain index
- Smarter protein classification, solvent identification and PDB model filtering
- Relax the stable bonds check for big systems and trajectories with few frames
- Move file and CLI inputs handling to its own class
- Create the register only for ``mwf run`` calls
- Show the workflow version also when the closest tag is not annotated
- Require biobb_mem 5.3.1
- The energies backup is appended frame by frame instead of rewritten, so its cost no longer grows with the square of
  the number of frames
- Elements missing from CMIP's van der Waals table no longer take the type of their first letter (e.g. calcium was
  carbon): Se takes the type of S, ions take their AmberTools parameters, and interactions with other missing elements
  (e.g. Si) are skipped with a warning

Fixed
-----
- Fix several issues with missing topologies, missing atoms, dummy atoms and Gromacs masses
- Fix energies with dummy atoms and agents moving away
- Fix trajectories with no box crashing the integrity checks
- Stop before filtering a TPR when Gromacs convert-tpr would split its residues
- Filter the input structure when it has more atoms than the trajectory and there is no topology
- Raise an input error when the filter selection selects no atoms
- Fail when Gromacs exits with error or leaves an empty output file
- Fix reading mmCIF files with missing values, missing elements or repeated residue labels
- Split overflowed '****' residue numbers into separate residues when reading PDBs
- Classify nucleic residues named like both DNA and RNA from their context
- Fix the dataset lock not shared across nodes and retry transient SQLite errors
- Fix the dataset 'waiting' status and the ``ds watch`` options
- Retry remote project requests, downloads and database requests when the network or the server fails
- Cache PubChem requests and stop treating request errors as missing data
- Recover the registered UUID when a cache is lost
- Leave workflow output files out of input glob patterns
- Check if outputs will fit in Mongo
- Energies analysis 1.2.0 (CMIP): the partner's dummy atoms keep their element in the low-dielectric cavity,
  strong-bond atoms are kept in host files, the grid holds every atom of both agents, the grid cap keeps its
  resolution, and clashes are counted per frame. Every project's energies are recomputed, and ``mwf run`` redoes
  them once in existing project directories


[0.1.11] - 2026-06-04
=====================

Added
-----
- Re-implement the channels analysis with CHAP and add it to the default analyses
- Add the custom metadata additions input
- Add cg, dummy and forced class selections per MD
- Add a global node URL option
- Add Li, W and Ta elements

Changed
-------
- Use PDB numbering and author notation in PDB references
- Write auxiliary files to the specified ``--dir``
- Load the first mmCIF model by default and trust mmCIF elements
- Use strict numeric values for the temperature, frame step and time step inputs
- Skip coarse grained interactions in energies

Fixed
-----
- Restore support for removed MDs
- Fix thickness for trajectories with negative z
- Fix carbon recognized as cobalt and nitrogen as nickel
- Better handle obsolete PDB ids and not found UniProt references
- Throttle PubChem requests and retry failed requests, including SSL handshake timeouts
- Raise an error for trajectories with 0 frames


[0.1.10] - 2026-04-28
=====================

Fixed
-----
- Fix module import issues in CLI and dataset commands


[0.1.9] - 2026-04-27
=====================

Added
-----
- Add dataset summary, status, scan, inputs, and remove workflow commands
- Add project and MD log links in dataset views
- Add waiting state handling for SLURM jobs
- Add membrane analysis support for united-atom and coarse-grained systems

Changed
-------
- Refactor dataset storage around SQLite-backed projects and MD entries
- Update dataset behavior to overwrite entries with the same ``rel_path`` by default and hide UUIDs in ``show``
- Improve topology, ligand, and reference handling, including missing bonds, dummy atoms, and lipid/PubChem lookups
- Improve workflow task naming, task tracking, and error handling across the console
- Switch PDB trajectory handling to PyTraj to reduce memory usage

Fixed
-----
- Fix dataset summaries, empty MD inputs, and inconsistent input handling
- Fix SAS and solvent handling in structure and screenshot generation
- Fix ligand and reference edge cases, including null Mordred values and missing PubChem mappings
- Fix runtime robustness issues around retries, timeouts, multiprocessing, and database locking

[0.1.8] - 2025-12-03
=====================

Added
-----
- Add ``--ssleep`` flag to skip SSL certificate authentication

Changed
-------
- Update mordred dependency
- Update biobb_mem to 5.1.2
- Add ``n_jobs`` option to dataset command
- Add ignore option for dataset config directories

Fixed
-----
 - Fix clustering cutoff when low RMSD difference


[0.1.7] - 2025-11-28
=====================

Added
-----
- Support for URLs as input files
- Test for network flag and top_no to CI
- Ignore bonds flag (``-ib``) for handling systems without bonds
- Support for virtual site "pseudo-bonds"
- Support for command line forced inputs
- RMSD check per fragment functionality
- Enhanced InChIKey handling with PubChem CID retrieval

Changed
-------
- Refactored ligand and lipid references to use InChIKeys (#42)
- Renamed ligands module for better organization
- Changed dataset subcommand from status to groups
- Changed source code license to Apache 2
- Updated HPC instructions (#30)
- Sample trajectory (smp) now picks frames along trajectory instead of at start
- Better function checksums implementation

Fixed
-----
- Fixed PCA memory inefficiency
- Patched MDTraj problem in PCA
- Fixed TM score no anchors problem
- Safe trajectory download implementation
- Fixed issues with missing topology support
- Fixed errors in handling missing bonds throughout codebase
- Fixed handling of missing bonds when finding PTMs
- Fixed CG-related issues
- Improved pdb_to_uniprot function for nucleic acids

Changed
-------
- Use networkx for cycle detection


[0.1.6] - 2025-10-29
=====================

Added
-----
- Dataset documentation and ``generate_inputs_yaml`` method
- Support for missing bonds in molecular systems
- Error log handling and clickable links for logs in Jupyter display
- Dataset subcommand to CLI
- Status dataset command functionality

Changed
-------
- Renamed ``model_workflow`` to ``mddb_workflow`` (#22)
- Updated to Python 3.11 (#41)
- Updated CI Python version
- Added ``cg_test2`` to CI testing
- Fixed recursive transformer functionality
- Improved exception handling with standardized JSON support

Fixed
-----
- Imaging repeated uselessly bug
- Various bugs in molecular system handling
- SLURM job path issues
- Biotite tmscore protein check fixes
- Logging color removal with ``-nc`` flag

[0.1.5] - 2025-10-23
====================

Added
-----
- License file and proper licensing (#16)
- Manual API tools for better automation
- Dummy data for enhanced unit testing
- Channels analysis functionality
- Membrane analysis for coarse-grained (CG) systems
- Plot functions for membrane analysis results
- InChI key support for ligands
- SwissLipids names to lipid references
- Structure classes to documentation
- Parallel processing for InChI key generation

Changed
-------
- Updated minimum Python version requirement to >=3.10.0
- Enhanced type hints and docstring coverage across codebase
- Improved input file processing to be more task-like
- Moved comments to docstrings for better documentation
- Refactored lipid analysis functions to use MDAnalysis Universe directly
- Changed tmscoring implementation to use biotite
- Updated FATSLiM compatibility with numpy 1.26
- Improved structure corrector messages
- Enhanced interactions logic with automatic detection

Fixed
-----
- Critical fixes in Gromacs integration
- Gromacs masses fixer improvements
- Cached exceptions handling
- Automatic no-reference (noref) detection bugs
- Interactions reform with type-critical bug fixes
- Biotite TM score with non-standard amino acids
- Input trajectory overwriting issues
- Topology and trajectory input filepath handling
- UniProt secure connection failures
- Various path handling improvements
- Glucolipids linter fixes

Removed
-------
- Unnecessary dependencies for improved performance
- Path filters from release workflow trigger

Security
--------
- Improved secure connection handling for external APIs

[0.1.4] - 2025-08-11
====================

Changed
-------
- Fixed version name handling
- Added GHCR (GitHub Container Registry) support
- Improved Slack notification system

[0.1.3] - 2025-08-11
====================

Added
-----
- GitHub Container Registry (GHCR) integration

[0.1.2] - 2025-08-11
====================

Added
-----
- GitHub Container Registry (GHCR) support

[0.1.1] - 2025-08-11
====================

Added
-----
- GitHub Container Registry (GHCR) functionality

[0.1.0] - 2025-07-23
====================

This is the first major release of the MDDB workflow package.

Added
-----
- Core molecular dynamics analysis workflow
- Support for multiple MD simulation formats
- Automated topology generation
- Ligand and lipid reference generation
- PDB reference handling
- Metadata generation capabilities
- Structure correction and validation
- Interaction type detection
- Comprehensive testing suite
- Documentation system
- CI/CD pipeline

[0.0.2] - 2025-07-21
====================

Changed
-------
- Simplified version extraction from ``pyproject.toml``

[0.0.1] - 2025-04-14
====================

Added
-----
- Initial release
- Basic project structure
- Core functionality implementation
- Include subfolders support

.. note::
   This changelog was generated from the git commit history on 2025-10-29.
   For detailed information about specific changes, please refer to the git commit history.