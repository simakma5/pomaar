# SBR+ investigations

One folder per investigation: its scripts, run scripts, log and findings. Each sets its AEDT
project (in `~/Projects/AEDT/`) and its data folders in `project.py` (`common.py` in
`dielectric_discrimination/`). Delete a folder and the investigation is gone; nothing else
imports from it.

| Folder | Question | AEDT project | Data |
| --- | --- | --- | --- |
| `bistaticity/` | how a canonical target's polarimetric signature changes between monostatic and bistatic Tx/Rx geometry (idealized parametric beams) | `bistaticity-parametric-beams/` | `data/*/bistaticity/parametric_beams/` |
| `dielectric_discrimination/` | how a smooth dielectric cylinder (tree, bollard, pole) differs from a metallic one (lamp post) at 77–81 GHz | `dielectric-discrimination/` | `data/*/dielectric_discrimination/` |
| `ula_comparison/` | what an inline X-band MIMO ULA costs against an elevation-stacked one with the same virtual array | `ula_comparison/` | `data/*/ula_comparison/` |

Logic that two investigations share does not live in either of them but in
`src/pomaar/simulator/tools/`: the session (`session.py`), the building blocks of hand-built
SBR+ scenes (`sbr_scene.py`), AEDT values as numbers (`values.py`) and the generic
command-line tools (`sweep.py`, `mesh.py`, `reopen.py`, `list_projects.py`,
`inspect_design.py`). The pipeline validation harness is in `src/pomaar/simulator/validation/`.

Every script runs from the repository root: AEDT-side ones with `ansys-vnc exec python
src/pomaar/simulator/investigations/<folder>/<script>.py ...`, host-side ones with
`.venv/bin/python`.
