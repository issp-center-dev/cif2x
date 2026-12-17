# Changelog

## 1.2.0 (2026-12-28)

Everything since 1.1.0 (2024-09-14): the features added in June and July
2026, the review-driven changes of October 2026, the removal of two more
dependencies (AkaiKKRPythonUtil, beautifulsoup4) in November 2026, and the
revised manual of December 2026.

### New

- `cif2x --mp-id <id>` fetches the structure from the Materials Project
  instead of reading a CIF file (`--symprec` sets the symmetry tolerance of
  the fetched structure, `--api-key-file` the key file), reusing getcif's
  Materials Project code.
- `cif2x --dry-run` prints the generated input files to standard output,
  each preceded by its path, and writes nothing. Works for every target.
- `-t respack` generates the inputs of a RESPACK (cRPA/Wannier) workflow:
  the Quantum ESPRESSO `scf` input (optionally `nscf` and `bands`) and the
  RESPACK control file `input.in`, with the high-symmetry k-path filled in
  and `&param_visualization` always present. `N_wannier` and the energy
  window (or the band indices) come from the template. The initial guess of
  the Wannier functions is written in the template after `&param_wannier`,
  as in a RESPACK input, or given as `content.initial_guess` by element,
  orbitals and exponent, from which the lines are generated with the atomic
  positions. A name that a namelist does not have in RESPACK gives a
  warning. Requires `use_primitive: true` and `use_ibrav: false`. A SrVO3
  sample ships under `sample/cif2x/respack/`, and the tutorial walks through
  the workflow (the scf run, `qe2respack` right after it, the RESPACK
  programs) with a pinned pseudopotential set; it was run to the end with
  pw.x 7.6 and RESPACK 20240804.
- Quantum ESPRESSO: `relax`, `vc-relax` and `bands` modes generate the
  structure cards and set `calculation` like `scf`/`nscf` do. `K_POINTS`
  takes the `crystal_b` option, which writes the band path from the crystal
  symmetry (`line_npoints` per segment, `path` to override the labels); an
  unknown or hand-written `K_POINTS` block is passed through verbatim. The
  path is the one pymatgen gives for its standardized primitive cell. Its
  coordinates hold for that cell in another orientation, which is what a
  CIF file gives, and are converted for a primitive cell with other basis
  vectors, which is what `use_primitive` gives for centred, rhombohedral
  and monoclinic lattices. A warning is given for a conventional cell, a
  supercell, and structure data with magnetic moments in a cell with other
  basis vectors.
- `input.yaml` and the `-t` target are validated before anything is
  generated: an unknown target, a missing or misspelled task key, or a wrong
  value type ends with a one-line message naming the task and the allowed
  keys.
- Magnetic moments of mCIF structure data are carried into the inputs:
  `nspin`/`noncolin` and `starting_magnetization(i)` (plus `angle1`/`angle2`)
  for Quantum ESPRESSO, `MAGMOM` with `ISPIN`/`LNONCOLLINEAR` for VASP, and
  up/down electrons with `scf.SpinPolarization` for OpenMX. Antiferromagnetic
  cells, and sites whose moments differ only in direction, survive
  `use_primitive` and `use_ibrav`. An antiferromagnetic NiO sample ships for
  Quantum ESPRESSO and VASP.
- `pp_file` takes an optional `zval` column (valence charge); otherwise the
  UPF header is read (v1 and v2).
- OpenMX: `optional.vps_variant` chooses the hard/soft pseudopotential of
  Fe, Co, Ni, Cu, Zn.
- `cif2x-pp-cutoff` (formerly `src/utils/pp_cutoff.py`) is installed as a
  command and builds the `cutoff_file` CSV from UPF files.
- getcif: the search conditions `db_version` and `include_gnome`, and the
  fields `phonon_IDs` and `prop_origins`. `material_ids` and
  `spacegroup_symbol` take one string or several, `spacegroup_number` one
  number or several, and `num_elements` and `num_sites` one number or a
  range.

### Changed behaviour

- Quantum ESPRESSO cutoffs: an `ecutwfc` that is neither given in `content`
  nor found in `cutoff_file` or the UPF header is an error (0.0 used to be
  written silently). An unresolvable `ecutrho` is omitted so that pw.x applies
  its default, and an `ecutrho` taken from `cutoff_file` or the UPF header
  that is below 4 × `ecutwfc` is raised to that floor; an `ecutrho` given in
  `content` is written as given. Blank CSV cells and a literal 0.0 in a UPF
  header count as "not specified".
- The `qe-tools` dependency is gone; Quantum ESPRESSO templates are read with
  f90nml. Indexed keys such as `starting_magnetization(2)` keep their index.
- The `phonopy` dependency is gone as well: nothing in cif2x or getcif
  imported it.
- The AkaiKKR target no longer needs AkaiKKRPythonUtil (pyakaikkr) and
  seaborn: the one function cif2x used, `ak_cif2kkrparam`, is included as
  `cif2x.akaikkr.cif2kkr.struct2kkrparam` (adapted from pyakaikkr 2023.2.1,
  Apache License 2.0, notice in `src/cif2x/akaikkr/LICENSE-pyakaikkr.txt`).
  It takes the pymatgen structure directly instead of writing it to a
  temporary CIF file and parsing it back, uses the current pymatgen
  interfaces (pyakaikkr relied on deprecated ones), prints nothing, and
  reports failures as one-line errors. The generated inputs are unchanged;
  the only numerical difference is that the lattice constant no longer passes
  through the 8-decimal rounding of the temporary CIF (visible in the 9th
  digit with `use_primitive`). `optional.workdir` is accepted but no longer
  used.
- The `beautifulsoup4` dependency is gone. The cutoffs and the valence charge
  are read from the header of a UPF pseudopotential file with the standard
  library (`cif2x.qe.upf`); normally only the beginning of the file is read.
  The values found are the same as before for UPF v2 files. A file with
  bytes that are not UTF-8 (in the author line of `PP_INFO`, say) used to be
  reported as unreadable and is now read.
- A task-level `optional` block now overrides the global `optional` section
  (it was the other way round).
- `k_resolution` derives the k mesh from the reciprocal lattice vector
  lengths, which changes the mesh for non-orthogonal cells.
- The `nbnd` estimate is no longer doubled for collinear (`nspin = 2`) runs.
- Structure data with magnetic moments (mCIF) switch spin polarization on
  when the input gives no spin setting: `nspin = 2` (or `noncolin`) for
  Quantum ESPRESSO, `ISPIN = 2` (or `LNONCOLLINEAR`) for VASP,
  `scf.SpinPolarization on` for OpenMX. Such input used to produce a
  non-magnetic run; set the key explicitly to keep that behaviour.
- VASP: the POTCAR must be resolvable; a missing or unreadable POTCAR is an
  error. Set `content.potcar.skip: true` to omit it deliberately. Only `INCAR`
  and `KPOINTS` are read from `template_dir`.
- `--api-key-file` / `api_key_file` accept any file name; an explicitly given
  file that does not exist is an error.
- `${range(...)}` with a float step rounds its values and never includes the
  end value; a `${...}` inside a longer string is an error.
- Python 3.11 or later is required (mp_api needs it).
- getcif: the search conditions and the fields follow mp-api 0.47.0;
  `getcif -h` and the user guide name that version. The requirement stays
  `mp_api >= 0.40`: with Python 3.11, where mp-api 0.46 is the newest that
  can be installed, mp-api may not accept what is new in 0.47.0. The field
  `es_source_calc_id`, which mp-api no longer has, is rejected.
  `material_ids: mp-149` is passed to mp-api as a string, not as a list of
  one string, and a range given as a list must have two values (a longer list
  used to be cut to its first two).

### Fixed

- Quantum ESPRESSO namelists are written in the template order with `None`
  values dropped; f90nml used to sort them alphabetically, putting `&system`
  after `&electrons` and emitting `key = ,` lines, which pw.x rejected
  (issue #5).
- `${...}` parameter sets did not expand at all in 1.1.0 (missing imports in
  `inflate`); and a parameter set of double-quoted strings (`${["a", "b"]}`)
  expanded to JSON-escaped values (`\"a\"`). Both give the intended values.
- Quantum ESPRESSO `ibrav = 14` (triclinic): the second lattice vector used
  `b cos(ab)` instead of `b sin(ab)`.
- Quantum ESPRESSO: the numbers in the cards (`CELL_PARAMETERS`,
  `ATOMIC_POSITIONS`, `K_POINTS` and the masses in `ATOMIC_SPECIES`) are
  written with ten decimals instead of six. With six, coordinates such as 1/3
  were too far from the symmetric position for programs run after pw.x: for
  MgB2, ph.x stopped with `unknown mode symmetry` or crashed, and wannier90
  rejected the k-points of `option: crystal` (`Eq. (B1) not satisfied in
  kmesh_get`).
- The spin-orbit pseudopotential file name was built and looked up
  differently; both go through one function.
- VASP `automatic_linemode` k-points crashed on an undefined variable.
- AkaiKKR: a user-given `kpath` was overwritten instead of completed, and the
  `option` card was never written; both are restored, and the AkaiKKR input
  reader parses the `option` block back.
- The Quantum ESPRESSO tasks of the RESPACK sample had the namelists at the
  wrong level and generated inputs without `&system`.
- `cif2x -h`, `cif2x --version` and the getcif equivalents return at once:
  the generators and pymatgen are imported on first use instead of at
  start-up (issue #1; help took about 4 s before).
- Every user-caused failure (missing files, disordered structures, missing
  pseudopotential rows, bad options) ends with a one-line error and exit
  status 1 instead of a traceback; write failures are reported.
- A bare `ATOMIC_POSITIONS:` / `K_POINTS:` in `content` no longer crashes.
- `getcif --version` printed `develop` because of a wrong distribution name.
- The Bi "precise" basis in the OpenMX table had a typo.
- Floating-point noise no longer appears in OpenMX coordinates nor splits
  magnetic species.
- The cutoffs in the header line of a UPF version 1 file (`Suggested cutoff
  for wfc and rho`) are read by cif2x as they are by `cif2x-pp-cutoff`; the
  two share one lookup, so the command cannot report cutoffs for a file that
  cif2x then rejects.
- Without `pseudo_dir`, the cutoff lookup tried to open `None/<file>` and
  warned about it; it is skipped.
- VASP: with neither `kpoints` in `content` nor a `KPOINTS` file in
  `template_dir`, the run ended in a traceback after the INCAR had been
  written. It is a one-line error now, raised before anything is written;
  when the INCAR sets `KSPACING`, no `KPOINTS` file is written and VASP
  determines the mesh.
- VASP: the POTCAR had one entry per element, although the POSCAR has one
  species group for every run of equal elements. For a structure whose atoms
  of one element are not contiguous (a POSCAR-format input with
  `Na Cl Na Cl`, say) the two did not match. The POTCAR now follows the
  species line of the POSCAR. Structures read from CIF or xyz files come out
  grouped by element and were not affected. A warning is given for a
  structure with such repeated groups, because VASP counts every group as a
  species and the per-species INCAR tags then need one value per group.
- VASP: faults in the files named in the `optional` section ended in a
  traceback or went unnoticed. They are one-line errors now: a file named in
  `pp_file` that is not a POTCAR, or that holds the POTCARs of several
  elements (all of them were written out for one element); a `pp_file` or
  `pseudo_map` without its column, with an element listed twice, or with an
  empty entry; and a `pseudo_map` that cannot be read. The last one used to
  be a warning, after which the default POTCAR of each element was used
  instead of the one asked for.
- OpenMX: faults in a template ended in a traceback or went unnoticed. A
  keyword without a value, a block closed by another name, and a block that
  is never closed (it used to be dropped) are one-line errors now that name
  the file and the line. The warning for a keyword left blank in `content`
  is given once per task instead of twice for every input file, and the
  error for an element that is missing from the built-in table no longer
  suggests a way around it that does not work.
- AkaiKKR: faults in the input ended in a traceback and are one-line errors
  now: `go` given neither in the template nor in `content`; a template that
  ends before the atom positions (the error names the item that was
  expected); and an option block that is not closed. `rmt` and `field` in
  `content` are used only as a list with one value per type; a list of
  another length used to be ignored without a word, and now a warning says
  that it is not used.
- Quantum ESPRESSO: faults in a task ended in a traceback or went unnoticed.
  They are one-line errors now: a card or a namelist given as a single value
  (`K_POINTS: automatic`); a blank `system:`; `K_POINTS` settings of the
  wrong kind (`grid`, `vol_density`, `kshifts`, `line_npoints`, `path`; a
  grid such as `[4, 4, x]` used to be written as it is); a cutoff that is not
  a number (`ecutwfc: abc` was written as `'abc'` when `ecutrho` was given);
  a `mode` or `template` that is not a string; an unclosed quote in a
  template; and a structure for which pymatgen has no high-symmetry path
  (with some of its versions, a molecule in a box), for `crystal_b` and for
  `-t respack`. A card left blank
  under a mode other than the pw.x ones is skipped with a warning, and a
  blank `control:` is written with `calculation`.
- `cif2x -h` described `-q`/`--quiet` as "increase output verbosity"; it
  decreases it, as the option always did.
- getcif: `crystal_system` did not work with the current emmet-core. A name
  such as `Cubic` was looked up among the member names of the enumeration
  (`tri`, `mono`, ...) and ended in a traceback; it is looked up by value
  now.
- getcif: a YAML list for a search condition that takes a string or a list
  of strings (`chemsys: [Si-O, Li-Fe-P]`) ended in a traceback.
- getcif: a value that cannot be converted, such as an unknown `has_props`
  name, is reported for its key and ends in "properties check failed" with
  exit status 1 instead of a traceback.
- getcif: an input file that is not a mapping at the top level, or whose
  `database`, `option` or `properties` section is not a mapping, ended in a
  traceback; it is a one-line error now, and a section left blank counts as
  empty. "properties check failed" and "fields check failed" are printed
  once instead of twice.
- `cif2x-pp-cutoff`: a list file (`-f`) that cannot be read and an output
  file (`-o`) that cannot be written ended in a traceback; they are reported
  in one line, and the command exits with status 1.

### Documentation

- The user guide (English and Japanese) is reorganized into four parts:
  Getting started (overview, installation, a first run from getcif's result
  to cif2x), cif2x, getcif, and an appendix. The cif2x part has common
  chapters (basic concepts, the input parameter file, parameter sets)
  followed by one chapter per target: Quantum ESPRESSO, VASP, OpenMX,
  AkaiKKR, RESPACK. The appendix holds one troubleshooting page for both
  tools and the release history.
- New text: "Basic concepts" (how the template and `content` are merged,
  which values always come from the structure, which are filled in when left
  blank, and which are passed through, with a summary per target); how the
  AkaiKKR target converts the structure, names the atom types and reads its
  template; where VASP's `KPOINTS` comes from, and the error without a k-point
  setting.
- A "Parameters for RESPACK" section, the RESPACK tutorial, parameter sweep
  examples for VASP, OpenMX and AkaiKKR, and corrected VASP `kpoints` keys,
  QE card options, appendix examples, and structure keys.
- Every target chapter has the same four kinds of pages: a worked example,
  the parameters, what cif2x determines automatically (which items come
  from the structure data, which are filled in when left blank, which are
  written as given), and the samples with what each one shows. The worked
  examples of VASP, OpenMX and AkaiKKR are new; they use NaCl and are
  quoted from `sample/`, and add what is characteristic of the target (the
  POTCAR and magnetic structure data for VASP, the size of the basis set
  and a molecule for OpenMX, a disordered alloy for AkaiKKR). There is a
  `vc-relax` example for Quantum ESPRESSO and a `supercell` example on the
  input-file page.
- The NaCl samples of VASP, OpenMX and AkaiKKR, which the worked examples
  quote, are rewritten as inputs a user would write: a static-calculation
  `INCAR` of eight lines and a 6x6x6 mesh for VASP (it was a relaxation
  template with a 1x1x1 mesh), a short SCF template for a crystal for
  OpenMX (it was the template for molecules), a template of its own for
  AkaiKKR (it was derived from bcc Fe). Only the calculation settings
  change; the reference outputs are regenerated.
- The troubleshooting page has an entry for every message of cif2x and
  getcif (115 entries; it had 13). It starts with how to investigate
  (`--dry-run`, `-v`, `-q`, what a traceback means), is divided by subject
  (installation, the input parameter file, the structure data, each target,
  templates and parameter sets, `cif2x-pp-cutoff`, getcif), says for each
  warning whether it can be ignored, and has entries by symptom for the
  cases that give no message, and for the warnings of pymatgen.
- The installation page starts from a virtual environment and ends with
  `cif2x --version`, and has sections on a computer without access to the
  outside and on updating and uninstalling.
- The HTML manual uses the Read the Docs theme and has a copy button on code
  blocks; the shell prompts of command examples are not copied.
- The Quantum ESPRESSO tutorial can be followed to the end: it named a Co
  pseudopotential (`Co.pbe-n-rrkjus_psl.0.2.3.UPF`) that the pseudopotential
  site of Quantum ESPRESSO does not offer. It uses
  `Co.pbe-spn-rrkjus_psl.0.3.1.UPF` now and gives the commands that download
  the three UPF files; the reference output is regenerated with them. A new
  section builds a cutoff table with `cif2x-pp-cutoff` and uses it as
  `cutoff_file`.
- The template of the Quantum ESPRESSO tutorial had two faults, there since
  1.1.0, with which pw.x stopped on the generated input: `missing_beta`
  instead of `mixing_beta` in `&electrons` (pw.x reports the line after it
  as the bad one), and `nspin = 2`, written together with
  `noncolin = .true.`, without a starting magnetization. The template now
  has `mixing_beta`, and `nspin = 2` with `starting_magnetization(1) = 0.5`
  for Co; the reference output is regenerated.
- The pseudopotential index of the Quantum ESPRESSO samples
  (`sample/cif2x/qe/pseudo/pp_psl_pbe_rrkjus.csv`) named, for Co and Cl,
  versions of the pslibrary pseudopotentials that are not among the files
  for download at the pseudopotential site of Quantum ESPRESSO; they have to
  be generated from pslibrary. So that the Co3SnS2, NaCl and NaCl2 samples
  can be run with downloaded files, the rows name
  `Co.pbe-spn-rrkjus_psl.0.3.1` and `Cl.pbe-n-rrkjus_psl.1.0.0` now, and the
  reference outputs of the three samples are regenerated. The index of the
  tutorial names the same version for Cl. Both indexes are examples: for
  elements that no sample uses, they still name versions that are not
  offered for download.
- Four OpenMX samples did not reach SCF convergence when run with OpenMX
  4.0, because all samples shared one template with settings for small
  molecules. Pt63 and Pt63_xyz now set, in `input.yaml`, the SCF parameters
  of the Pt63 example that comes with OpenMX, and the box of `Pt63.cif` is
  18 angstrom instead of 10, in which the periodic images of the cluster
  were 2.2 angstrom apart. Co3SnS2 and Nd2Fe14B, which were run as molecules
  at the Gamma point, have a template for crystals (the band solver, a k
  grid set in `input.yaml`). All four converge now. Nd2Fe14B, whose input
  is without spin polarization, takes about 250 iterations, so its
  `input.yaml` raises the maximum to 300. The reference outputs of the four
  samples are regenerated.
- VASP samples, after a run with VASP 5.4.4: the box of `Pt63.cif` is 20
  angstrom instead of 10, the same as for the xyz variant (with 10
  angstrom the periodic images of the cluster were 2.2 angstrom apart, and
  the two variants differed by 1.3 eV); Co3SnS2, GaAs and Nd2Fe14B, which
  are crystals but were run at one k-point, set a k mesh and a smearing
  that suits them. Nd2Fe14B, whose input is without spin polarization, does
  not converge within the 60 electronic steps VASP allows by default, and
  its `input.yaml` says so. The reference outputs of the four samples are
  regenerated.
- getcif: the appendix says that its tables list what getcif accepts, that
  their source is the source code of mp-api, and which version of mp-api
  they follow. The extension guide describes how the lists are maintained.

### Development

- A test suite (`tests/`, none existed in 1.1.0) run on Python 3.11 to 3.14;
  `ruff check src tests` in CI; the shipped samples are regenerated and
  compared with their references in the test suite, the AkaiKKR ones
  included. The AkaiKKR structure converter and the UPF header reader have
  unit tests of their own.
- Both Sphinx trees build without warnings; the manual deploy workflow builds
  the PDFs on ubuntu-24.04 and pushes gh-pages with `GITHUB_TOKEN` (no deploy
  key needed). Deploys of the same branch or tag run one at a time, and the
  push to gh-pages is retried after a rebase when another ref's deploy moved
  it first.
- The CI actions run on Node.js 24 (`actions/checkout` and
  `actions/setup-python` v7).
- A test keeps the getcif tables of the user guide (English and Japanese)
  identical to the tables of the program, and reports differences from the
  installed mp-api as a warning (`GETCIF_STRICT_MP_API=1` makes them a
  failure, for the check before a release).
- A test takes every message from the source (exceptions raised with a
  message, warnings and errors logged) and looks for it among the entries
  of the troubleshooting page, in both languages; a new message without an
  entry fails it.
- README badges and usage/documentation sections; the repository URL in the
  package metadata was wrong.

## 1.1.0 (2024-09-14)

The changes in 1.1.0 and earlier releases are described in the release notes
on [GitHub Releases](https://github.com/issp-center-dev/cif2x/releases).
