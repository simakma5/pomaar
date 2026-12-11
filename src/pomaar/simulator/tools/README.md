# Simulator tools for the live AEDT session

Tools and building blocks for working with the simulator in the AEDT 2025 R2 GUI session of the
`ansys-vnc` container. A coding agent uses them as much as a person does. Like every PyAEDT
script here, they run inside the container (`ansys-vnc exec`) and attach to the running GUI.
They never start an AEDT. The investigations (`../investigations/`) and the validation harness
(`../validation/`) build on them; whatever two of them share belongs here.

## Library

| Module | What |
| --- | --- |
| `session.py` | `open_project(design, project)` (attach, open the project in the GUI if needed, refuse a same-named project from another folder), `reopen_project`, `release`, `add_project_argument` (`--project`) |
| `sbr_scene.py` | hand-built SBR+ scenes: `replace_design`, `create_relative_cs`, `create_parametric_beam`, `create_ladder_antennas` (the multi-receiver ladder), `sbr_ports`, `assign_tx_rx`, `create_sbr_setup`, `set_initial_mesh` |
| `values.py` | `aedt_value('20mm')` → 0.02 (lengths in m, angles in deg); pure Python |

## Command-line tools

| Tool | What it does | Changes anything? |
| --- | --- | --- |
| `list_projects.py` | open projects, their folders and designs | no |
| `inspect_design.py PROJECT DESIGN ...` | variables, CSs, objects, boundaries, excitations, saved setups and sweeps, reports, solutions (SBR+: scattered solution, Tx/Rx pairs); refuses missing designs instead of creating them | no |
| `sweep.py DESIGN --project P --name N --sweep VAR DATA ... [--solve]` | an Optimetrics parametric sweep of the design's scattered-solution setup (replaced if it exists), optionally solved | yes |
| `mesh.py DESIGN --project P --slider S [--curvilinear]` | the initial SBR+ surface mesh | yes |
| `reopen.py --project P` | save, close and reopen a project (releases deleted designs' result files) | saves |
| `x11_windows.py` | viewable windows of dialog size (200x60 to 900x400 px) on the VNC display `:1`, with position and class | no |
| `x11_shot.py X Y W H OUT.png` | screenshot of a screen region | no |
| `x11_click.py X Y` | left click at a screen position (XTEST) | yes: clicks the GUI |
| `watch_dialogs.sh` | while Python runs in the container, cancels AEDT's modal "file ... is in use" dialog (401 x 119 px, Cancel at 1282, 764 on this display) | yes: clicks Cancel |

```bash
ansys-vnc exec python -m pomaar.simulator.tools.list_projects
ansys-vnc exec python -m pomaar.simulator.tools.inspect_design ~/Projects/AEDT/<folder>/<project>.aedt Design1
ansys-vnc exec python src/pomaar/simulator/tools/sweep.py Design1 --project ~/Projects/AEDT/<folder>/<project>.aedt \
    --name RangeSweep --sweep targetRange "LIN 3meter 7meter 2meter" --solve
ansys-vnc exec python src/pomaar/simulator/tools/x11_shot.py 0 0 1920 1080 sandbox/screen.png
```

* **Display helpers.** The X11 helpers need the project's x11 extra (`uv sync --extra x11`,
  python-xlib; Pillow comes with matplotlib).
* **The dialog.** It appears when a design is re-created under the name of one deleted in the
  same session (see the CLAUDE.md pitfalls). `sbr_scene.replace_design` avoids it by
  reopening the project, so `watch_dialogs.sh` is a fallback. Its coordinates are for this
  display: check them with `x11_windows.py` and `x11_shot.py` first.
* **Scratch output.** Screenshots, logs and throwaway exports go to `sandbox/` at the repository
  root (gitignored).
* **Project copies.** AEDT project copies for experiments go to `~/Projects/AEDT/` under a
  telling name, never into the repository.
