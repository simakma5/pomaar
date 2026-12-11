# ULA layout comparison: inline against elevation-stacked

SBR+ study for the first X-band prototype (9.4 GHz, λ = 31.893 mm): a single-polarized MIMO
ULA of 8 Tx at λ/2 and 4 Rx at 4 λ, i.e. a hole-free virtual ULA of 32 channels t + r at λ/2.
The two layouts give the same virtual array:

* **inline** (`layoutStacked` = 0): the Tx and Rx arrays side by side along y, with the last
  Tx and the first Rx `gapTxRxAzimuth` = 1.5 λ apart. The board is 17 λ = 542 mm long, and the
  Tx–Rx baselines run from 48 to 542 mm;
* **stacked** (`layoutStacked` = 1): both arrays centred on y = 0, the Tx row at
  z = −h/2 and the Rx row at +h/2 (h = `gapTxRxElevation`, 2 λ or 6 λ). The board is 12 λ long
  (the Rx array), and the lateral baselines are at most 247 mm. h = 6 λ = 191.4 mm is close to
  the 194 mm row spacing of the CST array (184 mm series-fed columns, 10 mm row gap; run
  `2026-11-22_mimo10_rowgap_r1`); until 2026-11-23 the second pitch was 4 λ.

The question: what does the inline layout's larger Tx–Rx displacement cost a radar that
processes the 32 channels as one virtual array? The method and its pitfalls come from the
bistaticity investigation (`../bistaticity/README.md`, `../bistaticity/investigation_log.md`). The plan, the dated log
and the decisions are in `investigation_log.md`.

## Scope

One parametric beam per element (30° in elevation, 60° in azimuth), linearly polarized along y,
as the single-polarized prototype; no polarimetry (until 2026-11-12 every element also had a V
beam, whose co-pol channel agreed with H to 0.3 dB and 0.3°). The results describe the geometry and the target alone: no embedded
patterns, coupling or calibration errors. Canonical PEC targets: a sphere (r = 100 mm), a
trihedral (a = 300 mm) and a dihedral (300 mm; roll 0° and 90°), at 3, 5 and 7 m, at azimuth
0° and 20°. The 20 MHz frequency step limits the unambiguous range to 7.49 m. The trihedral
and the dihedral are in their own near field at these ranges (2D²/λ ≈ 11 and 17 m).

## Where everything lives

| What | Where | Tracked |
| --- | --- | --- |
| AEDT project: `ula_comparison` (the user's design, the template), `ULASphere`, `ULATrihedral`, `ULADihedral` | `~/Projects/AEDT/ula_comparison/ula_comparison.aedt` | in the AEDT repo |
| Exports (.npz), run logs (`logs/`) | `data/interim/ula_comparison/` (`project.EXPORTS_DIR`) | no |
| Figures, `metrics.csv`, `channels.csv` | `data/processed/ula_comparison/` (`project.RESULTS_DIR`) | no |

| Script | Side | What |
| --- | --- | --- |
| `complete_beams.py` | AEDT | a parametric beam in every element CS (the GUI's form), Tx/Rx pairs; `--remove V` deleted the former V beams |
| `build_designs.py` | AEDT | `--fix-template`: the layout switch; `--build`: a per-target replica of the template |
| `check_geometry.py` | AEDT | the beams' positions in AEDT against `geometry.py`, for every layout |
| `export.py` | AEDT | the scattered solution plus element and target positions, optionally a nominal solve |
| `run_trust.sh`, `run_production.sh` | AEDT | the runs behind the log |
| `geometry.py`, `channels.py` | host | element positions; channel matrices, path models, beamformers |
| `analyse.py` | host | tables and figures |

Shared, from `src/pomaar/simulator/tools/`: the session (`session.py`), `replace_design`, CSs,
the Tx/Rx pairs and the SBR+ setup (`sbr_scene.py`), `aedt_value` (`values.py`) and the
parametric sweeps (`sweep.py`, called by `run_production.sh`).

## Findings (2026-11-12, row pitch 2026-11-23; details, tables and the reasoning in `investigation_log.md`)

* **The row pitch is irrelevant** for azimuth processing at elevation 0: h = 2 λ and 6 λ agree
  to 0.07 dB, 0.05°, 0.1° in width and 0.9 dB in PSL (4 λ: 0.05 dB, 0.05°, 0.6 dB). The
  vertical Tx–Rx offset is the same for every channel.
* **The inline layout biases far-field beamforming** by −2.45 / −1.50 / −1.05° at 3 / 5 / 7 m,
  0.3–0.8 beamwidths. The geometry predicts it: bias ≈ (b/2R)(σ_r² − σ_t²)/(σ_r² + σ_t²), with b
  the distance between the Tx and Rx centroids. The stacked layout (b = 0) has none.
* **Taylor −35 dB sidelobes with far-field steering**: inline −5 / −12 / −15 dB, stacked
  −19 / −24 / −27 dB (sphere, 3 / 5 / 7 m). Almost all of it is the Tx–Rx displacement (the
  phase-centre approximation), not the virtual array's Fresnel term. It scales as
  Δ(d_⊥²)/R, and inline needs about 4.8 times the range of stacked for the same error.
* **Back-projection (exact two-way paths) fixes point-like and specular targets but not
  corners in the array plane.** A dihedral with a vertical seam returns along the image path
  (the virtual-array model). Back-projection then biases it by +2.1° (inline, 3 m), so the right
  correction depends on the target, by up to 277° (inline) against 60° (stacked) at 3 m.
* **Corner reflectors lose the large-baseline channels.** The vertical-seam dihedral loses
  10–17 dB on the channels with |d| ≳ 350 mm at every range, and the trihedral up to 20 dB at
  3 m. That shortens the inline layout's effective aperture, and focusing cannot undo it.
* **Design rules**: centre Tx and Rx on each other laterally; minimize the spread of the squared
  lateral baselines; keep the largest Tx–Rx distance below the aperture of the corners of
  interest; choose the row pitch for isolation and routing. For this prototype: stacked,
  at whatever pitch the boards need (the CST array's 194 mm ≈ 6 λ costs nothing here).

Scope limits: idealized beams, no coupling, single PEC targets at elevation 0, R ≤ 7 m.

## Reproducing

From the repository root: `src/pomaar/simulator/investigations/ula_comparison/run_production.sh`
(in the container, through `ansys-vnc exec`; about an hour), then
`.venv/bin/python src/pomaar/simulator/investigations/ula_comparison/analyse.py` on the host.
