# MoleditPy Gaussian Result Analyzer Plugin

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24040522.svg)](https://doi.org/10.5281/zenodo.24040522)
[![MoleditPy](https://img.shields.io/badge/MoleditPy->=5.0.0-3577F7)](https://github.com/HiroYokoyama/python_molecular_editor)
[![](https://img.shields.io/static/v1?label=Sponsor&message=%E2%9D%A4&logo=GitHub&color=%23fe8e86)](https://github.com/sponsors/HiroYokoyama)
[![GitHub tag](https://img.shields.io/github/v/tag/HiroYokoyama/moleditpy_gaussian_result_analyzer?label=version)](https://github.com/HiroYokoyama/moleditpy_gaussian_result_analyzer/tags)
[![GitHub Downloads](https://img.shields.io/github/downloads/HiroYokoyama/moleditpy_gaussian_result_analyzer/total)](https://github.com/HiroYokoyama/moleditpy_gaussian_result_analyzer/releases)

A plugin for MoleditPy that reads Gaussian output (`.log`, `.out`) and presents it
as analysis windows: orbitals, vibrational modes, spectra, charges and
optimization paths. The parsers and the orbital engine are written and checked
against real Gaussian 16 output.

Gaussian is a registered trademark of Gaussian, Inc. This plugin is an independent
project and is not affiliated with or endorsed by Gaussian, Inc. You need your own
licensed copy of Gaussian to produce the files it reads.

## Screenshots

The analyzer works beside the MoleditPy window rather than inside a viewer of its
own. Pick an orbital, a normal mode or a scan point, and MoleditPy's 3D view
follows: orbitals as isosurfaces, modes as arrows and animation, steps as geometries.

![Formaldehyde HOMO, evaluated from the MO coefficients in the log and drawn in MoleditPy](img/mo.gif)

| Normal mode animation | Relaxed scan playback |
|---|---|
| ![Benzene out-of-plane C-H bend, the strongest IR band](img/frequencies.gif) | ![Ethane torsion scan, energy against dihedral](img/scan.gif) |

**Main window**: one button per analysis, enabled when the output holds the data.

![MoleditPy with the Gaussian Result Analyzer open on a benzene optimization and frequency job](img/main.png)

| Molecular orbitals | Frequencies |
|---|---|
| ![Formaldehyde HOMO](img/mo.png) | ![Benzene IR-active mode with displacement vectors](img/frequencies.png) |

| Atomic charges | NMR |
|---|---|
| ![Methanol Mulliken charges as atom colors and labels](img/charges.png) | ![Methanol 1H stick spectrum with the protons highlighted](img/nmr.png) |

| Relaxed scan | TD-DFT |
|---|---|
| ![Ethane torsion scan energy profile](img/scan.png) | ![Formaldehyde absorption spectrum](img/tddft.png) |

All taken with MoleditPy 5.3.2 from the jobs in `tests/sample_outputs`.

## Features

- **SCF trace**: energy against iteration for every SCF in the job.
- **Molecular orbitals**: energy levels with HOMO/LUMO marked, and 3D isosurfaces
  for restricted and unrestricted wavefunctions. Handles pure and Cartesian d and
  f shells, and pure g shells. Up to four orbitals side by side in **Compare MOs**.
- **Optimization and scan**: energy against step, or against the scanned coordinate
  for relaxed scans, with animation and GIF export.
- **Forces**: gradients for each geometry, rotated into the orientation shown.
- **Atomic charges**: Mulliken, APT, CHELPG, Merz-Kollman, Hirshfeld, CM5, NPA.
- **Dipole moment** as a vector on the structure.
- **Frequencies**: normal modes with IR and Raman intensities, animated.
- **Thermochemistry**: ZPE, enthalpy, Gibbs energy and entropy term.
- **TD-DFT**: excited states with simulated spectra.
- **NMR**: shieldings and J couplings, with simulated spectra.
- **NBO**: natural orbitals and second-order E(2) interactions.
- **Post-HF energies**: MP2, CCSD and CCSD(T) corrections; D3 dispersion.
- **Periodic jobs**: translation vectors are read as the unit cell; the File menu's
  "Attach Unit Cell (PBC)" option stores it on the loaded molecule as the
  `moleditpy_cell` property, for the Large System Viewer and the MD input generators.

Opening a file through **File > Open** or by dropping it on the window works for
both `.log` and `.out`. Both extensions are shared with other programs, so the
plugin checks the file's header first; another program's output goes on to whichever
plugin handles it.

## Output files and formatted checkpoints

The plugin reads the `.log`/`.out` and the `.fchk`/`.fch`, all through the same **Open** button, File > Open or a drop. Opening either one also uses the other when it sits beside it with the same name and comes from the same job, so a job without `Pop=Full` still shows 3D orbitals from `formchk job.chk job.fchk`. A checkpoint alone gives structure, orbitals, charges, dipole, forces, modes, excited states and optimization steps; the SCF trace, thermochemistry, NMR, NBO tables and Hirshfeld charges need the log.

## Keywords to request from Gaussian

Most analyses work from standard output. Some need a keyword in the route section:

| Analysis | Route keywords |
|---|---|
| Orbitals in 3D | `Pop=Full GFInput IOp(6/7=3)` |
| CHELPG or Merz-Kollman charges | `Pop=CHELPG` or `Pop=MK` |
| Hirshfeld and CM5 charges | `Pop=Hirshfeld` |
| NBO | `Pop=NBO` |
| Raman | `Freq=Raman` |
| Forces | `Force` or `Opt` with `#P` |
| J couplings | `NMR=(GIAO,SpinSpin)` |
| SCF trace | `#P` |

The **MO** window has a button that copies the orbital keywords to the clipboard.

## What each claim is tested with

Every feature above has a real Gaussian 16 job in `tests/sample_outputs`.
`tests/claimed_features.py` lists them. `tests/test_claimed_features.py` checks that
each job enables its button, and `tests/test_real_windows.py` opens each window under
real Qt and presses its buttons.

## Known limitations

- Cartesian g functions are not supported. The orbital window refuses to draw them
  rather than showing an orbital that looks right and is not.

## Command line

The analyzer also runs without a window, so a
script, a batch job or a remote shell can read an output file directly. No
editor and no Qt window is opened.

```bash
moleditpy -r gaussian_result_analyzer parse job.log                 # summary
moleditpy -r gaussian_result_analyzer parse job.log --json          # every parsed value, as JSON
moleditpy -r gaussian_result_analyzer parse job.log --json -s thermal -s frequencies
moleditpy -r gaussian_result_analyzer xyz job.log -o final.xyz      # final structure
moleditpy -r gaussian_result_analyzer xyz job.log --all -o path.xyz # every step, one frame each
```

`moleditpy -r` needs MoleditPy 5.3.0 or later. `-r` is short for
`--run-plugin`; `moleditpy --list-plugins` shows the installed
plugins that can be run this way. `python -m` works just as well, from the
folder that contains the `gaussian_result_analyzer` folder (your plugins folder, or a checkout of
this repository), with the Python MoleditPy is installed in, and needs no
MoleditPy launcher:

```bash
python -m gaussian_result_analyzer parse job.log
```

`FILE` is a Gaussian output (`.log`, `.out`) or formatted checkpoint (`.fchk`); a checkpoint is paired with the output beside it, as in the window.

| Command | What it does |
|---|---|
| `parse FILE` | Prints a summary: program version, termination, formula, charge and multiplicity, SCF energy, <S**2>, HOMO/LUMO gap, dipole, steps and whether an optimisation converged, frequencies with the number of imaginary modes, Gibbs energy, excited states, NMR, charges and NBO, each only when the file has it. The last line lists the sections present. |
| `parse FILE --json` | Prints the parsed data the analysis windows read, as JSON. `-s NAME` (repeatable) keeps only those top-level sections; `--indent N` sets the indent. |
| `xyz FILE` | Writes the final structure as XYZ in Angstrom, with the SCF energy in the comment line. |
| `xyz FILE --all` | Writes a multi-frame XYZ: the points of a scan or IRC, otherwise every optimisation cycle, each with its energy in the comment line. |

Every command takes `-o PATH` to write a file instead of standard output.
The exit status is 0 on success, 1 when the file cannot be read, is not Gaussian
output or has nothing to write, and 2 for a usage error such as an unknown
section.

## Installation

Install it through the MoleditPy Plugin Installer, or unpack the release zip into
your plugins folder.

## Requirements

- MoleditPy 5.0 or later
- numpy, pyvista, matplotlib, PySide6, rdkit (all provided by MoleditPy)

## Development

Run the test suite with `python run_tests.py`, which forwards any pytest arguments
and disables third-party plugin autoload so local runs match CI. See
[tests/README.md](tests/README.md) for how the suite is organised and
[CONTRIBUTING.md](CONTRIBUTING.md) for the workflow.

[docs/MO_CALCULATION.md](docs/MO_CALCULATION.md) explains how orbitals are evaluated
and how to verify a change numerically. Read it before touching `mo_engine.py`.

## Sample output files

`tests/sample_outputs/` holds output from small textbook molecules, cleaned by
`tools/sanitize_gaussian_log.py` to remove paths, the user and machine names, dates
and timings; `tests/test_fixture_privacy.py` enforces this. See
[the notice](tests/sample_outputs/NOTICE) for how these files are licensed.

## License

Licensed under the GNU Lesser General Public License v3.0 or later. See
[LICENSE](LICENSE), [COPYING](COPYING) and [LICENSING.md](LICENSING.md). The software
is provided as is, without warranty; check results independently before relying on them.
