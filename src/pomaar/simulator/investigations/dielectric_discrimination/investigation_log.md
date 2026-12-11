# Dielectric vs conductor discrimination of a vertical cylinder (SBR+)

Task note: *Dielectric cylinder discrimination* (vault, `PhD/Research/`). Started 2026-10-29.
Question: how do the polarimetric signatures of a smooth dielectric cylinder (tree trunk,
plastic bollard, wooden or concrete pole) differ from those of a metallic one (lamp post), as
seen by an automotive 77-81 GHz radar?

| File | What |
| --- | --- |
| `common.py` | project path, data folders, the material table, design names |
| `build_scene.py` | builds `DD_<case>`: vertical cylinder at 3 m, monostatic dual-pol parametric beams |
| `solve.py` | solves designs one after the other and exports the scattered solution (.npz) |
| `theory.py` | Fresnel coefficients, exact series solution of the infinite cylinder, GO echoes |
| `analyze.py` | range profiles, front-echo signatures, late echoes, coherent and power-only Pauli |
| `compare_theory.py` | SBR+ range profiles against the exact series (plane wave or line source) |
| `run_core.sh` | the queue of runs (radius 300 mm, 100 mm, ground slab), build + solve per case |
| `analyze_ground.py` | pole-on-ground scenes: direct echo and pole-ground double bounce per channel |
| `run_final.sh` | the cheap closing runs (half-space coatings, ground sheet); stopped before dry wood |

Data: exports in `data/interim/dielectric_discrimination/`, figures and CSVs in
`data/processed/dielectric_discrimination/` (`theory_r300/`, `theory_r100/`, `r300/`, `r100/`,
`r300_planewave/`, `r300_coat/`, `ground/`; `pec_check/` is the first PEC check).
AEDT: `~/Projects/AEDT/dielectric-discrimination/dielectric_discrimination.aedt`; `Cylinder` is
the user's reference scene and stays untouched; the investigation's designs are `DD_*`.
Code: this folder, `src/pomaar/simulator/investigations/dielectric_discrimination/` (until
2026-11-12 `src/pomaar/simulator/dielectric-discrimination/`, run as loose scripts); the session,
the receiver ladder, the Tx/Rx pairs, the SBR+ setup, the mesh settings and `replace_design` come
from `src/pomaar/simulator/tools/` (formerly from the bistaticity scripts and this folder's own
copies). Checked on a project copy: `build_scene.py` (PEC; coated cylinder on a ground sheet)
builds the same designs as before the move.

---

## 1. Theory: what should discriminate a dielectric from a conductor

### 1.1 Specular reflection at normal incidence carries no polarization information

A smooth vertical cylinder seen by a radar at the height of its own aperture (horizontal line
of sight) is always hit at **normal incidence**: the specular point lies on the line of sight
for every azimuth (rotational symmetry) and every radar height on the cylinder's extent. At
normal incidence the Fresnel coefficients of both polarizations are the same,

$$\Gamma_s(0) = \Gamma_p(0) = \Gamma_0 = \frac{1-n}{1+n}, \qquad n = \sqrt{\varepsilon_r(1 - j\tan\delta)}$$

(in the backscatter alignment, BSA, where PEC gives −1 for both). So the GO/PO echo of a
dielectric cylinder is that of the PEC cylinder times $\Gamma_0$ in **both** co-pol channels:

* $Z_{DR} = |S_{HH}|^2/|S_{VV}|^2 = 0$ dB and $\angle(S_{HH}S_{VV}^*) = 0°$, as for PEC;
* no cross-pol (mirror symmetry of the cylinder in the plane of incidence);
* Pauli: pure $|a|^2$ (odd bounce, surface-like), entropy 0, as for PEC.

The only first-order difference is the **level**, $|\Gamma_0|^2$: −13 dB for plastic (εr 2.5),
−15 dB dry wood (2.0), −7 dB green wood (6.0, tanδ 0.4), −8 dB concrete (5.5). Without the
target's size, a level is no material signature (a thinner metal pole gives the same RCS as a
thicker trunk: σ ∝ a for a cylinder).

**The exact series solution confirms it beyond GO** (`theory.py`, radius 300 mm, 73-85 GHz,
ka ≈ 460-530): $Z_{DR}$ within ±0.001 dB and phase within 0.1° of 0 for PEC, plastic, dry and
green wood and concrete (`theory/theory.csv`). Creeping waves, which do differ between E ∥ axis
and E ⊥ axis, are negligible at this ka.

### 1.2 Where a dielectric does differ

1. **Transmitted (internal) echoes.** Part of the wave enters the cylinder, reflects off the
   back wall and leaves again. The central ray returns $2a\,\mathrm{Re}(n)$ behind the front
   echo with amplitude $T T' \Gamma' e^{-2 k_0 |\mathrm{Im}\,n|\,2a}$ relative to the incident
   wave. At 77 GHz the loss along the 4a round trip decides everything: for a = 300 mm it is
   −69 dB re front for plastic (tanδ 0.005) but −7 dB for polyethylene (tanδ 0.0005); wood
   and concrete give nothing. Off-axis internal rays meet the walls obliquely, so **their
   Fresnel coefficients differ between H and V**: the higher-order internal echoes are
   polarization-dependent (the series solution of polyethylene shows HH and VV internal
   echoes at different delays, ~1.9 m and ~2.2 m behind the front, `theory/series_profiles.png`).
   A late echo is therefore a dielectric indicator only for **low-loss and/or thin** objects:
   plastic bollards, pipes, hollow plastic posts; not trunks.
2. **Oblique incidence (Brewster).** $\Gamma_s$ and $\Gamma_p$ separate only at oblique
   incidence, strongly near the Brewster angle $\theta_B = \arctan\sqrt{\varepsilon_r}$
   (54-68° here), and the phase of $\Gamma_p/\Gamma_s$ jumps by 180° there
   (`theory/fresnel.png`). A monostatic radar never sees the cylinder's own specular at oblique
   incidence. The geometries that do are (a) a large bistatic angle (incidence β/2: ~110° for
   Brewster; automotive MIMO arrays have β of order 1°, which gives Fresnel differences of
   order β⁴ ≈ nothing), and (b) **double bounce with the ground**, where the ground is hit at
   grazing incidence (80-87° for a radar 0.5 m high at 3-10 m) and the trunk at near-normal
   incidence. In the trunk-ground dihedral the H/V asymmetry and the deviation of
   $\angle(S_{HH}S_{VV}^*)$ from 180° come from the **ground's** Fresnel coefficients, while the
   trunk contributes $\Gamma_0$ to both: the dielectric-dihedral phase in automotive geometry
   is a property of the road, not of the pole. (In SAR, at 30-45° incidence, both faces are
   oblique and the trunk does matter.)
3. **Small cylinders (ka ≲ 1-5).** In the Rayleigh/resonance region the polarizabilities differ:
   a thin PEC wire scatters E ∥ axis only (huge Z_DR), a thin dielectric rod has
   $\alpha_\parallel \propto \varepsilon_r - 1$, $\alpha_\perp \propto 2(\varepsilon_r - 1)/(\varepsilon_r + 1)$.
   At 77 GHz this is radius ≲ 1 mm (wires, twigs): outside SBR+ and outside this task.
4. **Edges and ends.** The top/bottom rims diffract; SBR+ applies PTD only to metallic wedges,
   so dielectric end diffraction is not modelled (manual, "PTD wedge correction"). The ends lie
   ≥ 1 m behind the front echo in range and are kept out of the front gate.

### 1.3 Coherent vs power-only

For a monostatic (reciprocal) S, the power-only Pauli powers from the H, V and ±45° states
(`power_only_pauli_powers`, both cross-pol channels) are exact, so in noise-free monostatic
simulation they equal the coherent ones by construction; S4 checks the implementation, not
the physics. What the linear-basis powers cannot give is the **sign** of ∠(S_HH S_VV*): they
fix |S_HH|, |S_VV| and Re(S_HH S_VV*) (from |a|² − |b|²), so the phase is known only up to
±. For the cylinder alone (phase 0°) nothing is lost; for a dielectric dihedral whose phase
departs from 180° the sign is lost.

### 1.4 Predictions to test

* P1: front echo of every material: $Z_{DR} = 0$ dB, phase 0°, no cross-pol; level re PEC =
  $|\Gamma_0|^2$ (−13, −14, −15, −7, −8 dB).
* P2: internal echo only for polyethylene at a = 300 mm (−7 dB re front, 0.91 m behind), and
  at a = 100 mm for polyethylene (−2.6 dB, 0.30 m behind) and plastic (−23 dB, 0.32 m
  behind; GO central ray, `theory_r100/theory.csv`). Wood and concrete: none at either radius.
* P3: higher-order internal echoes differ between HH and VV.
* P5 (ground dihedral, radar 0.5 m above asphalt εr 3.2, cylinder at 2.7 m: ground hit at
  79.5°, above its Brewster angle 60.8°; cylinder at 10.5°). Per-bounce Fresnel products,
  phase relative to the PEC dihedral's 180°:

  | Ground | Cylinder | |HH|² | |VV|² | Z_DR | ∠(S_HH S_VV*) |
  | --- | --- | --- | --- | --- | --- |
  | PEC | PEC | 0 dB | 0 dB | 0 dB | 180° |
  | PEC | any dielectric | −7...−15 dB | ≈ same | 0.2-0.4 dB | 180° |
  | asphalt | PEC | −2.1 dB | −7.2 dB | +5.0 dB | −0.5° |
  | asphalt | green wood | −9.0 dB | −14.3 dB | +5.3 dB | −0.2° |
  | asphalt | plastic / dry wood | −15...−17 dB | −20...−23 dB | +5.4 dB | −0.5° |

  Above Brewster the ground's p coefficient has the opposite sign to a PEC's, so the dihedral's
  co-pol phase flips from 180° to ≈ 0° and V is weaker by ~5 dB: the double bounce over a real
  road looks like an odd bounce with Z_DR ≈ +5 dB **whatever the pole is made of**. The pole
  material moves Z_DR by ≤ 0.4 dB and the phase by < 0.5°; it changes only the level.
* P4: ungated (band) Z_DR of low-loss dielectrics oscillates with frequency (front and internal
  echoes interfere differently per polarization), PEC and lossy dielectrics stay flat.

## 2. Model: what SBR+ does with dielectric targets

From the HFSS 2025 R2 manual ("Assigning a Dielectric or Conducting Material to Volumetric
Region", "PTD wedge correction", SBR+ limitations):

* Solid objects with a dielectric material are **penetrable regions**: rays refract and reflect
  by Snell's law with polarization-dependent (TE/TM) Fresnel coefficients, and are traced
  through multiple internal bounces; only currents on the free-space side radiate.
* Materials must be homogeneous, isotropic, with **zero conductivity**; the loss is a
  frequency-independent loss tangent (no Debye water model: green wood's dispersion over
  73-85 GHz is ignored, which is small over a 15 % band).
* **Conformal mesh only** (no tolerant, lightweight or dynamic mesh). The reference design
  `Cylinder` uses the tolerant mesh; `DD_*` designs switch it off.
* No PTD on dielectric wedges; PTD/UTD only on directly illuminated metallic edges.
* Max bounces (5) counts every interaction, so internal paths beyond ~4 interfaces are cut.
* Faceting: the curved surface is a faceted mesh (slider 5 by default); facets change the
  focusing of internal rays and the specular amplitude (cf. the sphere at slider 5 in the
  bistaticity work, T6).

## 3. Investigation plan

Scene (`build_scene.py`, after the user's `Cylinder`): vertical cylinder, axis on boresight at
3 m, height 5 m (ends at ±40° elevation, ≥ 1 m behind the front echo in range), dual-polarized
co-located Tx and Rx parametric beams 60° × 60° (monostatic, BSA, H along y, V along z, i.e.
V ∥ cylinder axis), 73-85 GHz in 20 MHz steps (12.5 mm range resolution before windowing,
7.5 m unambiguous), 4 rays/λ, 5 bounces, PTD + UTD, conformal mesh slider 5.

| Step | What | Tests |
| --- | --- | --- |
| S1 | PEC, polyethylene, plastic, green wood, concrete, dry wood at a = 300 mm | P1, P2, P4 |
| S2 | PEC, polyethylene, plastic, green wood at a = 100 mm (lamp-post/bollard size) | P2, P3 |
| S3 | SBR+ vs the exact series: level re PEC, Z_DR(f), internal-echo delay and level | model trust |
| S4 | power-only Pauli (H, V, ±45°) vs coherent at the front echo | done-criterion |
| S5 (next) | ground plane + cylinder at radar height 0.5 m: trunk-ground dihedral, PEC/asphalt ground | 1.2 (2) |
| S6 (next) | bistatic receiver at 10-60°: where H/V asymmetry appears | 1.2 (2a) |
| S7 (next) | mesh slider and max-bounce convergence of the internal echoes | model trust |

Analysis (`analyze.py`): range profiles; front echo (first co-pol peak within 20 dB of the
strongest) per channel:
level re PEC, Z_DR, co-pol phase, cross-pol, coherent and power-only Pauli fractions; the late
window (front + 10 cm ... + 0.9 m by default, between the front echo's window sidelobes and
the end-cap rims; 0.95 m at r300, 0.85 m at r100) per co-pol channel; ungated Z_DR(f) and
phase(f).

### Materials (77 GHz values, SBR+ form εr, tanδ)

| Case | εr | tanδ | Why |
| --- | --- | --- | --- |
| pec | — | — | lamp post (steel/aluminium) |
| plastic | 2.5 | 0.005 | PVC/ABS bollard, pipe |
| polyethylene | 2.3 | 0.0005 | HDPE/PP: the low-loss extreme |
| wood_dry | 2.0 | 0.05 | seasoned timber post |
| wood_green | 6.0 | 0.4 | living trunk (moist sapwood; free water at 77 GHz ≈ 8.4 − j15.9 from Debye, diluted) |
| concrete | 5.5 | 0.1 | concrete pole |

Wood is anisotropic (εr along and across the grain differ by ~10-30 %) and its moisture spans a
wide range; SBR+ takes isotropic materials only, so these are representative points, and the
level conclusions should be read as a band, not a value.

---

## 4. Log

### 2026-10-29

* Read the task note, the bistaticity investigation's tooling and the HFSS manual's SBR+
  dielectric sections (§2). Decision: reuse the bistaticity `create_antennas`, `assign_tx_rx`,
  `create_setup`, and build own designs `DD_*` instead of editing `Cylinder`.
* `Cylinder` (user's) has a 600 mm × 5 m PEC cylinder at 3 m, four parametric beams all-to-all,
  tolerant mesh. `DD_*` scenes match it but with Tx → Rx only and a conformal mesh.
* Built `DD_Pec`; bounding box checked: x 2.7-3.3 m, z ±2.5 m (axis vertical, V ∥ axis).
* `theory.py`: exact series confirms P1 at a = 300 mm (table in §1.1); polyethylene shows the
  internal echo at −7 dB re front and polarization-dependent higher-order internal echoes.
* `DD_Pec` solved in 8.4 min (601 frequencies; the solver used ~4 cores). Front echo at
  2.699 m; Z_DR −0.10 dB, ∠(S_HH S_VV*) −0.9°, no cross-pol (< −180 dB), Pauli |a|² = 1:
  P1 holds for PEC. Range profile: a tail behind the front echo (2.7-3.0 m, HH ~5-10 dB above
  VV at −35...−45 dB, the off-specular parts of the vertical line), end-cap rims at 3.68 m
  (VV −44 dB, HH −57 dB re front). Ungated Z_DR stays within −0.56...+0.17 dB and the phase
  within ±5° over the band. The late window of `analyze.py` is front + 0.1 ... 0.9 m.
* Solve times force a priority order (`run_core.sh`; ~10 min per case was the estimate then,
  dielectric cases turned out to take 1-1.5 h): polyethylene r300,
  PEC/polyethylene/plastic r100, then the ground dihedral (PEC and green wood on asphalt),
  then green wood, plastic r300, green wood r100, concrete, dry wood.
* Added `--ground-height` to `build_scene.py`: a 100 mm asphalt slab (εr 3.2, tanδ 0.02)
  0.5 m below the antennas, from x = 1.5 m to 4.5 m, 2.4 m wide, with the cylinder standing on
  it (S5). Its leading edge (~1.58 m) and far corners (~4.2 m) lie outside the target gate; the
  double bounce is expected at the base's range, √(2.7² + 0.5²) = 2.746 m, 46 mm behind the
  direct front echo (resolvable: 12.5 mm resolution before windowing).
* 16:43: `DD_Polyethylene` still solving after 34 min (PEC: 7.7 min, 10.3 M rays launched,
  savant on 4 cores, the HPC "Auto" default). Every dielectric interface splits a ray into a
  reflected and a refracted branch, so the dielectric solves cost several times the PEC one.
  Decision: keep the settings of the PEC reference (4 rays/λ, 5 bounces) for comparability and
  let the queue run past the hour; cheaper settings (3 bounces, 2 rays/λ) would first need
  their own PEC reference and a convergence check (S7).
* P5 (ground dihedral) worked out from per-bounce Fresnel products (§1.4).
* 17:34: `DD_Polyethylene` solved in **85.2 min** (11× PEC). `save_project` then failed with a
  transient gRPC error (no dialog open; the next build saved fine), which skipped the export;
  exported afterwards with `solve.py --no-solve`. `solve.py` now exports even when the save
  fails.
* **Polyethylene r300 (S1, S3)** (`r300/summary.csv`, `r300/theory_comparison.*`):
  * Front echo: VV −13.64 dB, HH −13.98 dB re PEC; exact series −13.75 dB (|Γ₀|²). Z_DR
    −0.03 dB, ∠ +0.05°, cross-pol −96 dB, Pauli |a|² = 1 (coherent and power-only). **P1 holds;
    SBR+ gets the dielectric front reflection right to 0.2 dB.**
  * Internal echo: at **0.911 m** behind the front echo in SBR+, 0.910 m in the series
    (2a·Re n = 0.91 m), the same for HH and VV. **The delay agrees; the level does not.** SBR+
    puts it **+11.4 dB (VV) / +11.7 dB (HH) above** the front echo; the series gives −3.6 dB
    for a line source at the radar's 3 m (`theory.py` `source_distance`, the horizontal
    curvature of the radar's wave) and −1.4/+0.1 dB for a plane wave. SBR+ overestimates it by
    ~15 dB. (An earlier version of this entry gave +6.8 dB vs −7.3 dB: the late window then
    ended at 0.90 m and caught only the peak's flank.) The 3D vertical spreading (a flat slab
    in the vertical plane: image distance 2R + 2·2a/n instead of 2R) is worth ~1 dB, so it is
    not the 2D/3D difference. A likely cause is the GO treatment of the cylinder lens: the
    front face converges the refracted rays, the concave back wall refocuses them to a focal
    line ~0.1 m in front of the back wall, and SBR+ ray tubes through such focusing
    (caustics) lose the diffraction-limited amplitude the series keeps. SBR+ also shows
    internal echoes at 0.74 m (−16 dB re PEC) and 1.16 m (−27 dB) that the series lacks at
    these levels (1.16 m ≈ the triangular three-chord path, 3√3 a n / 2 = 1.18 m).
  * Front echo with the corrected front detection (`analyze.py`): Z_DR −0.35 dB, ∠ −3.6°,
    Pauli |a|² 0.999 (PEC: −0.10 dB, −0.9°).
  * Ungated: Z_DR −12.6...+6.3 dB, co-pol phase over the full ±180° (PEC: ±0.6 dB, ±5°). **P4
    holds:** front and internal echoes interfere differently per frequency and polarization.
  * Consequence: SBR+ is trustworthy for the front (specular) reflection of dielectrics. For
    **internal echoes it gives the right delays but not always the right levels** (here
    ~15 dB too strong; at r100 within 3 dB, see below). Their visibility should be taken
    from the exact series (or full-wave), not SBR+.
    S7 (mesh slider, bounces) was not run: at 85 min per solve it doesn't fit the remaining
    queue.
* 17:41: `DD_PecR100` solved in 6.0 min. Its `solve.py` process had started before the
  save fix, so the same save error skipped its export; re-exported with `--no-solve`. The
  save after a solve fails every time so far (the builder's saves succeed), so it isn't a
  one-off.
  PEC r100: front at 2.900 m, Z_DR +0.03 dB, phase 0.0°, Pauli |a|² = 1; ungated within
  ±0.1 dB and ±1.3° (cleaner than r300, whose ±0.6 dB / ±5° came from the larger
  off-specular tail). P1 holds.
* 18:40: `DD_PolyethyleneR100` still solving after 59 min, though its cylinder has a third of
  the r300 area (PEC r100 took 6.0 min, against 7.7 min at r300). The dielectric's cost doesn't
  scale with the illuminated area, so expect ~1-1.5 h per dielectric case: the rest of the
  queue (8 cases incl. the two ground slabs, which are dielectric too) needs ~10 h.
* 18:46: `DD_PolyethyleneR100` solved in 65.2 min. After the solve, the failed save was followed
  by a failed export (`GetSetups`): the gRPC connection of that process was broken, while a
  new process works. (Cause found at 19:51, see below: not the long solve.) Exported with
  `--no-solve`; `solve.py` now saves
  and exports every solved design from a new `solve.py --no-solve --save` process. (The
  running `DD_PlasticR100` process predates this and will need a manual export.)
* `analyze.py` took the strongest co-pol peak as the front echo, which for polyethylene r100
  was a late internal echo at 4.10 m. It now takes the first co-pol peak within 20 dB of the
  strongest. r300 rerun.
* **Polyethylene r100** (`r100/summary.csv`, `r100/theory_comparison.*`, line-source series
  at 3 m):
  * Front echo at 2.900 m: VV −13.78 dB, HH −13.69 dB re PEC (series −13.75 dB); Z_DR
    +0.08 dB, ∠ +0.27°, Pauli |a|² = 1. P1 holds.
  * Internal echo at **0.301 m (VV) / 0.304 m (HH)** behind the front (series 0.309 / 0.315 m,
    GO 0.30 m): SBR+ **+1.1 dB (VV) / +2.6 dB (HH) re front**, series +4.2 / +3.0 dB. At this
    radius SBR+ and the series agree within ~3 dB, and both put the internal echo above the
    front echo; P2 holds. So the r300 overestimate is not a general SBR+ dielectric bias; it
    grows with the size of the focusing lens (or depends on where its focal line falls),
    which a mesh/ray-density study (S7) would have to pin down.
  * A further SBR+ echo 1.20 m behind the front (4.10 m), stronger than the front echo, has
    no counterpart in the series within the late window (≤ 0.85 m); not yet identified (a
    multiple internal path, or a path via the end caps: the rims lie at √(2.9² + 2.5²) = 3.83 m).
  * Ungated: Z_DR −14.3...+14.0 dB, phase over ±180° (PEC r100: ±0.1 dB, ±1.3°). P4 holds.
  * SBR+ has an extra echo at **0.24 m** (−22 dB re PEC front) that the series lacks; at r300
    the unexplained echo sat at 0.74 m. Both lie at **0.80 × the back-wall delay**, so one
    mechanism scales with the radius: an SBR+ internal path absent from the 2D exact solution.
    It could be a skew (out-of-plane) 3D ray or a GO artifact; not identified. The three-chord
    echo near 1.15 m shows in both (SBR+ −38 dB, series −45 dB re PEC). Off the main echoes
    SBR+ has a −40...−60 dB floor of internal clutter where the series is below −80 dB.
* 19:51: **Cause of every failed save/export found: a second PyAEDT client.** Each failing
  queue process had one of my own clients connect and release while it was attached:
  `messages.py` at 16:42 during `DD_Polyethylene`, and each later manual `--no-solve` export
  while the next queued process ran (`DD_PecR100`, `DD_PolyethyleneR100`, `DD_PlasticR100`,
  and at 19:51 `DD_PecGround`, whose fresh process failed at its first `GetSetups`). `DD_Pec`,
  with no second client, saved fine. Rule: **no second PyAEDT client while a queued process is
  attached** (the GUI session serves one client at a time in practice; `release_desktop` of
  one client apparently breaks the other's channel). The new-process export in `solve.py`
  stays (harmless). `DD_PecGround` is built but unsolved; `run_after_core.sh` solves it once
  `run_core.sh` has finished.
* **Plastic r100** (64.4 min; exported manually at 19:51):
  * Front echo: VV −12.97 dB, HH −12.90 dB re PEC (series −12.95 dB); Z_DR +0.07 dB,
    ∠ +0.26°, Pauli |a|² = 1. P1 holds.
  * Internal echo at 0.32 m (window 0.29-0.36 m): **VV −25.5 dB re PEC (series −24.5 dB),
    HH −33.1 dB (series −26.6 dB)**; i.e. ~12.5 dB below the front echo for VV. The GO
    central-ray estimate (−23 dB re front) is ~10 dB too pessimistic: the cylinder lens
    focuses. P2 holds (visible ~12-20 dB below the front echo for a 0.2 m plastic pole).
  * SBR+ makes the HH internal echo 6.5 dB too weak and keeps the 0.8× echo (0.2-0.28 m:
    −33...−37 dB re PEC; series −70 dB).
  * Ungated: Z_DR −3.1...+2.6 dB, ∠ −34...+36° (series: ±5 dB, ±30°). P4 holds for plastic
    (tanδ 0.005) at r100.
* 21:53: `DD_WoodGreenGround` still solving after 2 h (started 19:51). The asphalt slab is a
  second dielectric volume (2.4 m × 3 m), so every ray hitting the ground splits as well;
  expect the ground runs to take several hours each.
* 23:49: the user aborted `DD_WoodGreenGround` after 3 h 58 min (no export). `run_core.sh`
  went on to `DD_WoodGreen` (built, its solve started); stopped `run_core.sh`,
  `run_after_core.sh` and that solve (`ansys-vnc kill`). Wrap-up on request.

### 2026-11-03

* **Decision: no more dielectric volumes.** They cost 1-1.5 h each (a dielectric ground slab
  > 4 h), and for the lossy materials the only thing they add over a reflecting surface is the
  internal echo, which the loss removes anyway (series: none for wood or concrete at either
  radius). So the remaining runs use a **one-sided Layered Impedance boundary of one layer of
  infinite thickness**: a half-space that reflects with the material's Fresnel coefficients and
  transmits nothing, at PEC cost (no ray splitting). It is the Ansys SBR+ road example's
  asphalt model. Valid for lossy materials only; it cannot show an internal echo by
  construction.
  * Pole: `build_scene.py --coating` keeps the cylinder PEC and puts the half-space boundary
    (`TargetHalfSpace`) on it.
  * Ground: `--ground-model sheet`, a rectangle at z = −0.5 m (x from 1.5 m, y ±1.2 m) with a
    hole under the pole, either `assign_perfect_e` or the asphalt half-space (`GroundHalfSpace`).
  * PyAEDT pitfall: `assign_layered_impedance(..., thickness="Infinite")` fails ("Thickness and
    material must have the same number of elements"); pass `thickness=["Infinite"]`.
* Queue `run_final.sh` (one PyAEDT client at a time; no inspection while it ran):

  | Design | Solve |
  | --- | --- |
  | `DD_WoodGreenCoat` | 7.2 min |
  | `DD_PecGroundAsphalt` (built earlier with the sheet ground) | 25.9 min |
  | `DD_PecGroundPec` | 47.0 min |
  | `DD_WoodGreenCoatGroundAsphalt` | 28.5 min |
  | `DD_WoodDryCoat` | stopped at 6.5 min on the user's request, no export |
  | `DD_ConcreteCoat` | not started |

  The ground scenes cost 3.5-6.5× the pole alone (the sheet is large and the double-bounce
  rays bounce twice), still far below the slab's > 4 h.
* **Coating check, `DD_WoodGreenCoat`** (`r300_coat/`): front echo VV −7.00 dB, HH −7.16 dB re
  `DD_Pec` (|Γ₀|² = −7.03 dB); Z_DR −0.16 dB (PEC −0.10 dB), ∠ −1.7° (PEC −0.9°), no
  cross-pol, Pauli |a|² = 1, no late echo above −35 dB. The half-space coating reproduces the
  theory: green wood looks like PEC 7 dB down. This checks the set-up, not P1: the boundary is
  a Fresnel table and can only return Γ₀ at normal incidence (the result is circular).
* **Ground dihedral** (`ground/`, `analyze_ground.py`; complex peak within ±1 cm of the direct
  echo at 2.70 m and of the double bounce at √(2.7² + 0.5²) = 2.746 m; levels re the `DD_Pec`
  front echo, VV):

  | Scene | Echo | VV | HH | Z_DR | ∠(S_HH S_VV*) | X-pol | Pauli a / b |
  | --- | --- | --- | --- | --- | --- | --- | --- |
  | PEC on PEC ground | direct | +0.03 | −0.14 | −0.17 | −0.5° | −88 | 1.000 / 0.000 |
  | | double | −2.29 | −1.87 | +0.42 | −179.6° | −38 | 0.001 / 0.999 |
  | PEC on asphalt | direct | −0.01 | −0.13 | −0.11 | −0.8° | −75 | 1.000 / 0.000 |
  | | double | −8.85 | −3.93 | **+4.91** | **−0.3°** | −23 | 0.927 / 0.070 |
  | green wood on asphalt | direct | −7.01 | −7.19 | −0.18 | −1.6° | −75 | 1.000 / 0.000 |
  | | double | −16.10 | −10.81 | **+5.30** | **−0.3°** | −23 | 0.918 / 0.080 |

  (dB unless degrees.) **P5 holds** in every entry:
  * PEC ground: the classic dihedral, 180°, Z_DR ≈ 0, pure even bounce (Pauli b).
  * Asphalt: past Brewster (ground hit at 79.5°, Brewster 60.8°) the phase flips to ≈ 0° and
    Z_DR = +4.9 dB (predicted +5.0 dB, −0.5°); the double bounce looks like an odd bounce.
  * The pole material moves the double bounce's Z_DR by +0.39 dB (predicted +0.3 dB) and its
    phase by 0.0°, and both of its levels by the pole's own |Γ₀|² (−7.25/−6.87 dB vs the direct
    echo's −7.0/−7.06 dB). **Double bounce re direct echo, per polarization, is the same for
    PEC and wood** (VV −8.8 vs −9.1 dB, HH −3.8 vs −3.6 dB): it describes the road.
  * The double bounce over PEC ground is 2 dB below the direct echo (2D theory: equal); the
    finite sheet and the 3D spreading of the two paths differ. Not pursued.
* **SBR+ is non-reciprocal at the double bounce over asphalt:** VH −25.2 dB vs HV −46.7 dB re
  the PEC front echo (monostatic S must be symmetric), hence the −23 dB "cross-pol" there; over
  PEC ground both stay below −38 dB. SBR+'s cross-pol of an impedance-boundary bounce is not
  trustworthy; the co-pol values above are.
* The finite ground sheet's near edge (x = 1.5 m, range √(1.5² + 0.5²) = 1.58 m) diffracts:
  HH −15 dB re PEC front over PEC ground, −35 dB over asphalt. It is well clear of the
  pole's echoes; a scene artefact.
* 14:00: the user stopped the simulations (dry wood was 6.5 min into a ~7 min solve). Stopped
  `run_final.sh` and the solve (`ansys-vnc kill`); the GUI session (pid 396) stays.
  `DD_WoodDryCoat` is built but unsolved; `DD_ConcreteCoat` was never built. Both would only
  confirm the |Γ₀|² scaling (−15.3 and −7.9 dB) that green wood just confirmed.
* Wrap-up: no further runs needed to close this campaign (dry wood and concrete as coatings
  would be circular, see §5). Deleted `run_after_core.sh` (never ran) and the sandbox
  scratch files; scripts pass `ruff check` and `ruff format --check`.
* Deleted the superseded designs `DD_PecGround`, `DD_WoodGreen`, `DD_WoodGreenGround` and
  `DD_WoodDryCoat` from the AEDT project (after removing the stale lock of the old GUI, pid
  396); it keeps `Cylinder` and the nine solved `DD_*` designs (66 MB).

---

## 5. Distillation (status 2026-11-03)

### Runs

| Design | Radius | Material | Solve | Export | Analysed |
| --- | --- | --- | --- | --- | --- |
| `DD_Pec` | 300 mm | PEC | 8.4 min | yes | `r300/`, `r300_coat/` |
| `DD_Polyethylene` | 300 mm | εr 2.3, tanδ 0.0005 (volume) | 85.2 min | yes | `r300/`, `r300_planewave/` |
| `DD_PecR100` | 100 mm | PEC | 6.0 min | yes | `r100/` |
| `DD_PolyethyleneR100` | 100 mm | εr 2.3, tanδ 0.0005 (volume) | 65.2 min | yes | `r100/` |
| `DD_PlasticR100` | 100 mm | εr 2.5, tanδ 0.005 (volume) | 64.4 min | yes | `r100/` |
| `DD_WoodGreenCoat` | 300 mm | εr 6, tanδ 0.4 (half-space coating) | 7.2 min | yes | `r300_coat/` |
| `DD_PecGroundPec` | 300 mm, on PEC sheet | PEC | 47.0 min | yes | `ground/` |
| `DD_PecGroundAsphalt` | 300 mm, on asphalt sheet | PEC | 25.9 min | yes | `ground/` |
| `DD_WoodGreenCoatGroundAsphalt` | 300 mm, on asphalt sheet | green wood (coating) | 28.5 min | yes | `ground/` |
| `DD_WoodDryCoat` (deleted) | 300 mm | εr 2, tanδ 0.05 (coating) | stopped | — | — |
| `DD_WoodGreenGround` (deleted) | 300 mm, on asphalt slab | εr 6, tanδ 0.4 (volume) | aborted at 3 h 58 min | — | — |

Deleted from the project on 2026-11-03: `DD_PecGround`, `DD_WoodGreen`, `DD_WoodGreenGround` (volume
versions) and `DD_WoodDryCoat`. Never built:
plastic r300, green wood r100, concrete, the bistatic receiver (S6) and the convergence study
(S7). Dry wood and concrete have theory only; green wood shows that their front echo is PEC
scaled by |Γ₀|².

### Findings

1. **A smooth vertical pole's single-bounce signature is material-blind.** At the
   automotive line of sight the cylinder is always hit at normal incidence, where Γ_s = Γ_p.
   PEC, polyethylene, plastic and green wood all give Z_DR = 0 ± 0.35 dB,
   ∠(S_HH S_VV*) = 0 ± 3.6°, no cross-pol, Pauli |a|² ≥ 0.999 at the front echo (exact series,
   all materials at both radii: within 0.004 dB / 0.35°). The material shows only in the level
   |Γ₀|² (−7 to −15 dB re PEC; SBR+ within 0.35 dB), which without the target's size is no
   signature. Power-only Pauli = coherent here (monostatic).
2. **The dielectric indicator is the internal (transmitted) echo**, 2a·Re(n) behind the
   front echo, and with it a strongly frequency-dependent ungated Z_DR and co-pol phase
   (PE r300: Z_DR −12.6...+6.3 dB, phase ±180°; PE r100 ±14 dB; plastic r100 ±3 dB, ±35°;
   PEC ±0.6 dB, ±5°). It exists only when the round trip 4a is short against the loss length:
   low-loss plastics (PE at both radii; plastic tanδ 0.005 at r100, ~12.5 dB below the front
   echo; not at r300, −69 dB GO), never wood or concrete (series). The cylinder lens focuses,
   so the internal echo is up to ~10 dB stronger than the GO central-ray estimate. Its
   higher orders differ between H and V (series), so a range-resolved late echo with H/V
   differences marks a low-loss dielectric; trunks and concrete posts look like weak metal.
3. **The pole-ground double bounce describes the road, not the pole (simulated, P5).** Over
   PEC ground it is the classic dihedral (∠ = 180°, Z_DR ≈ 0, Pauli b). Over asphalt the
   ground is hit past its Brewster angle (79.5° vs 60.8° at 0.5 m radar height and 2.7 m),
   so the co-pol phase flips to ≈ 0° and Z_DR = +4.9 dB: it looks like an odd bounce with
   H > V. A green-wood pole changes Z_DR by +0.4 dB and the phase by 0°; the double bounce
   relative to the direct echo is the same for PEC and wood to 0.3 dB per polarization. So
   neither the "dielectric dihedral" phase nor the double-to-direct ratio separates the pole
   materials; both separate road surfaces.
4. **SBR+ trust.** Surface reflection (PEC, dielectric volume front, half-space coating) right
   to 0.1-0.35 dB and the ground dihedral right to 0.1 dB / 0.3° in Z_DR and phase. Not
   reliable: internal-echo levels of dielectric volumes (+15 dB too strong at PE r300, HH
   6.5 dB too weak at plastic r100, an SBR+-only echo at 0.80 × the back-wall delay) and the
   cross-pol of impedance-boundary bounces (VH and HV differ by 21 dB). Cost: dielectric
   volumes 8-11× PEC (1-1.5 h; slab ground > 4 h); half-space coatings at PEC cost; the ground
   sheet 3.5-6.5× the pole alone.

### What this means for any polarimetric radar architecture

**Scope.** Everything below holds within the model: a smooth, homogeneous, isotropic circular
cylinder (and a smooth half-space road) seen by ray optics (SBR+) and the 2D exact series. Both
tools contain the same physics as the predictions (Fresnel reflection, transmission, GO), so
their agreement shows the predictions are worked out right, not that nothing else exists.
Mechanisms outside the model (anisotropy, roughness, layering, inhomogeneity, structure) are
open, not excluded.

B (coherent dual-pol, full S), A (power-only, several linear bases: H, V, ±45°) and single-pol
differ only in which of the observables below they can form. Ranked by what the simulations and
theory support:

| Observable | Separates metal from dielectric? | Single-pol | A (power-only) | B (coherent) |
| --- | --- | --- | --- | --- |
| Single-bounce Z_DR, co-pol phase, x-pol, Pauli, H/A/ᾱ | **no** (normal incidence: S = Γ₀·I) | — | yes, useless | yes, useless |
| Level re a metal of the same size, \|Γ₀\|² | only with the size known; −7 (wet wood, concrete) to −13...−15 dB (plastics, dry wood) | yes | yes | yes |
| Internal echo (range-resolved, 2a·Re(n) behind) | **yes, low-loss plastics only** (bollards, PE pipes); never wood, concrete | yes (presence) | + H/V difference in level | + H/V phase |
| Z_DR / phase across the band (ungated) | same objects as the internal echo (its interference) | — | Z_DR only | Z_DR and phase |
| Pole-ground double bounce (0° vs 180°, Z_DR +5 dB) | **no**: set by the road | — | 0° vs 180° yes (sign of Re), sign of the phase no | yes |
| MIMO bistatic angles | no: virtual-array bistatic angles ≲ 1° at metres, Brewster contrast needs tens of degrees | — | — | — |

* **Polarimetry adds nothing over a calibrated single-pol RCS for poles of wood or concrete.**
  What remains is the absolute level, which needs the radius (and length) from imaging; at
  77 GHz automotive cross-range resolution (≈ 10-20 cm at 10 m) the radius is barely
  resolved, and the 7 dB contrast of wet wood is within the RCS spread of real lamp posts.
* **Low-loss plastics are the one case where the material shows**, through a resolvable
  internal echo (0.3 m behind the front for a 0.2 m pole; 4 GHz of bandwidth resolves 3.75 cm)
  and its polarization-dependent spectrum. A dual-pol radar sees H/V differences there that a
  single-pol radar can only see as a late echo.
* **The ground dihedral is a road sensor.** Its range offset from the direct echo is
  Δr ≈ h²/(2R) (4.6 cm at 2.7 m and 0.5 m height, 1.3 cm at 10 m), so beyond a few metres
  it merges with the direct echo in range and needs elevation resolution (atan(h/R): 2.9° at
  10 m) to be separated; merged, it only biases Z_DR towards positive values over asphalt.
* **Hypothesis, not simulated:** trees and lamp posts will separate, if at all, by structure
  and surface rather than by εr: bark roughness at λ ≈ 3.9 mm (diffuse, depolarizing:
  cross-pol and entropy up), non-circular trunks, branches and foliage (volume scattering,
  Doppler from sway) against a smooth metal pole with deterministic features (luminaire arm,
  base flange, door hatch: dihedrals and trihedrals). These are polarimetric (x-pol, H/A/ᾱ)
  and would favour B and A over single-pol, but they test roughness and structure, not the
  material.

* **Candidate outside the model: grain anisotropy.** Wood is uniaxial along the grain; for a
  uniaxial cylinder with its axis along z the 2D problem separates exactly: TM (V) sees ε∥,
  TE (H) sees ε⊥. At normal incidence, with ε∥/ε⊥ = 1.1-1.3 (assumed, to be checked against
  measured 77 GHz data), the front echo has Z_DR = −1.1...−2.7 dB (dry wood, εr⊥ 2.0) and
  −0.4...−0.9 dB (green wood, εr⊥ 6.0), phase ≤ 1.6°; metal gives 0 dB. This is a
  frequency-flat, single-bounce, material-only polarimetric signature that SBR+ (isotropic
  materials only) cannot show. Bark may mask it.

### Limitations

* Isolated smooth homogeneous isotropic cylinders: no bark, roughness, grain anisotropy,
  moisture gradient, hollow (pipe) poles or clutter; one ground geometry (0.5 m radar height,
  2.7 m range, finite sheet); ideal parametric beams (no antenna cross-pol, monostatic
  co-located Tx/Rx).
* Constant εr and tanδ over 73-85 GHz (SBR+ allows nothing else); material values are
  representative, not measured.
* The half-space coating has no internal echo by construction: valid for lossy materials only.
* The series is 2D (infinite cylinder, line source); SBR+ is 3D (5 m cylinder, 3 m range).
  No mesh, ray-density or bounce convergence for dielectric volumes (S7).

### Next steps

* Grain anisotropy first (cheap, analytic): measured ε∥, ε⊥ of wood at 77 GHz from the
  literature, then `theory.py` with one permittivity per polarization; bark as a layer.
* Rough and structured targets, which the hypothesis above points to: a cylinder with a rough
  (bark-like) surface or a corrugated impedance, a lamp post with arm and base; cross-pol and
  H/A/ᾱ against the smooth cylinder. This is where polarimetry might discriminate.
* Hollow plastic pipes/bollards (thin wall: strong, frequency-dependent internal echo through
  air) and lamp-post radii 50-100 mm, where the dielectric indicator is strongest.
* S7 on a cheaper case (PE r100) if internal-echo levels from SBR+ are ever needed; otherwise
  take them from the series or full-wave.
* Ground dihedral at automotive ranges (10-30 m) with a realistic beam and elevation
  resolution: when does it merge with the direct echo, and how much Z_DR bias does it give.
* Optional: solve `DD_WoodDryCoat` (built, ~7 min) and `DD_ConcreteCoat` to complete the
  |Γ₀|² table in simulation.
* Operational: never attach a second PyAEDT client while a queued process is connected.

---

## 6. Plan for the next phase (drafted 2026-11-03)

### Why the next phase is different

Phase 1 (sections 1-5) tested predictions with tools that contain the same physics as the
predictions (Fresnel reflection and transmission, ray optics), on an idealized target (smooth,
homogeneous, isotropic circular cylinder). It shows that this idealization is polarimetrically
material-blind. It does not answer the research question (can polarimetry separate a tree
from a metal lamp post?), because a real trunk differs from that cylinder in exactly the ways
the model left out. The next phase is built the other way round:

1. **List the mechanisms first, independent of any tool**, and estimate each one analytically.
2. **Use a tool that contains the mechanism** (full-wave where nothing else does) and check
   it against an independent result before trusting it.
3. **Measure against a threshold**: a difference counts only if a realistic radar can measure
   it (calibration, antenna cross-pol, SNR), and only if polarimetry adds separability over a
   single-pol baseline (level, extent, Doppler).
4. **Close with measurement.** Simulations give a model-conditional answer; the X-band
   experiments (ASTAP) are what validates the model chain.

### Candidate mechanisms (tree vs lamp post at 77-81 GHz)

| # | Mechanism | Expected polarimetric effect | First estimate | Tool that contains it |
| --- | --- | --- | --- | --- |
| M1 | Wood grain anisotropy (uniaxial, axis along the trunk) | Z_DR ≠ 0 at normal incidence, frequency-flat | −0.4...−2.7 dB for ε∥/ε⊥ = 1.1-1.3 (§5) | exact series per polarization (TM: ε∥; TE: ε⊥, non-integer Bessel orders if ε_ρ ≠ ε_φ) |
| M2 | Bark roughness (random, 3D) | specular collapses, diffuse backscatter, cross-pol and entropy up | coherent power factor exp(−(2kσ)²): −0.5 dB at σ = 0.1 mm, −4 dB at 0.3 mm, −12 dB at 0.5 mm, −48 dB at 1 mm | full-wave (FEM Floquet cell, Monte Carlo); IEM/SSA as a cross-check |
| M3 | Bark fissures along the trunk (anisotropic roughness, ridges) | H/V difference of the diffuse part (corrugation), Z_DR ≠ 0 | none yet | 2D full-wave (z-invariant profile), then 3D |
| M4 | Layering (bark over moist sapwood over heartwood) | frequency-dependent level; Z_DR only together with M1 | none yet | exact multilayer cylinder series |
| M5 | Lamp-post structure (taper, base flange, door hatch, arm, luminaire) | deterministic dihedral/trihedral returns, aspect-dependent co-pol phase | none yet | SBR+ (metal, electrically large: its home ground) |
| M6 | Canopy, branches | volume scattering, high entropy, Doppler from sway | out of scope for a trunk-height beam at short range | later |

Consequence of M2: a rough-bark trunk (σ ≳ 0.5 mm, e.g. oak, pine) has practically no
specular echo at 77 GHz; it is a diffuse scatterer, not a cylinder, and the Phase 1 results
apply only to smooth-bark trees (beech, young birch; σ ≲ 0.2 mm). The bark statistics (σ,
correlation length, anisotropy) therefore matter more than εr, and they are the biggest
unknown.

### Steps

| Step | What | EM runs | Gate |
| --- | --- | --- | --- |
| N0 | Thresholds and inputs: radar Z_DR calibration accuracy (assume ±0.3...0.5 dB), antenna cross-pol floor (−20...−25 dB), SNR vs range (5-30 m); literature for wood εr tensor at W-band, bark roughness statistics, 77 GHz RCS of poles and trees; bark profiles of real trees (photogrammetry or a phone 3D scan of 3-5 species) | 0 | — |
| N1 | Analytic: extend `theory.py` to uniaxial (and cylindrically anisotropic) and multilayer cylinders; sweep ε∥/ε⊥, tanδ, bark thickness, radius, moisture | 0 (hundreds of evaluations) | M1/M4 above the N0 threshold over the plausible range? |
| N2 | Verify N1 full-wave: HFSS FEM, z-invariant (2D-equivalent) cell, plane wave, TM and TE: PEC, isotropic dielectric (method check against the existing series), uniaxial, layered; small radius (25-50 mm) to keep the mesh small | 4-6 | series and FEM agree to 0.2 dB |
| N3a | 2D rough profiles (z-invariant ridges, M3): Floquet cell ~50 mm wide, 3 roughness classes (smooth bark, moderate, deeply fissured) × 20 realizations; both polarizations per solve | ~60 small | H/V difference of the diffuse return above threshold? |
| N3b | 3D rough patches (M2, M2+M3): Floquet cell 15-20 mm (RAM-bound: 30 GB, check feasibility on the first cell), green-wood skin over an absorbing half-space; 2 roughness levels × 2 anisotropies (isotropic, ridged) × 10 realizations; incidence swept over ±10° in the cell for more independent looks; 3-5 convergence runs (cell size, mesh, depth) | ~45 heavy | LDR and entropy of trees above the antenna cross-pol floor? |
| N4 | Object level. Lamp post in SBR+ (PEC): plain tapered pole, with base flange and hatch, with arm and luminaire; 4 ranges (5, 10, 20, 30 m); aspect around the axis as a parametric sweep; with and without ground. Tree: facet model in NumPy fed by N1 (coherent part) and N3 (diffuse backscatter per area), over trunk radius, species class and realization | ~15-20 SBR+ | — |
| N5 | Discrimination, processing only: add radar non-idealities (cross-pol floor, channel imbalance, calibration error, noise at the range's SNR); form the features per architecture (single-pol: level, range extent; A: + Z_DR, power-only Pauli; B: + co-pol phase, H/A/ᾱ); separability (ROC/AUC or error rate) of tree vs lamp post over the N4 ensembles, with the parameter uncertainty as an envelope | 0 | polarimetric gain over single-pol? |
| N6 | Measurement (ASTAP, X-band): a smooth- and a rough-bark tree, a metal pole, a wooden pole; rerun the N1-N4 chain at 10 GHz (cells are 8× larger in λ there, so cheaper) and compare; optionally W-band free-space εr of wood samples along and across the grain if a setup is available | — | model chain validated |

### How many simulations, and what "solid" means

* EM runs: N2 ~5, N3a ~60, N3b ~45, N4 ~15-20, i.e. **~125-130 runs, of which ~45 heavy
  full-wave cells**. Everything else is analytic or processing. Compute is dominated by N3b
  (first cell decides: if a 20 mm cell does not fit 30 GB, fall back to 15 mm cells and more
  realizations, or an impedance boundary on the rough surface).
* The count is set by Monte Carlo statistics, not by the mechanisms: a diffuse return's
  intensity is speckle, so ±0.5 dB on a mean needs ~70-100 independent looks per case
  (realizations × incidence angles).
* The estimate is **solid** when (1) each mechanism's tool agrees with an independent check
  (N2, convergence in N3), (2) the separability conclusion of N5 does not flip anywhere inside
  the plausible parameter range from N0, and (3) one X-band measurement (N6) agrees with the
  chain run at 10 GHz. Without (3) the answer stays model-conditional.
* Gates let it stop early: if N1 and N3a show nothing above threshold and N3b shows tree
  cross-pol below the antenna floor, polarimetry adds nothing over single-pol for this
  question, and N4-N5 shrink to quantifying the single-pol baseline.

### Order and rough effort

N0 and N1 first (no AEDT; days), N2 (one design, a day), then N3a (cheap, a day of compute)
before committing to N3b (several days of compute), N4 alongside (SBR+ queue), N5 last.
N6 follows the ASTAP schedule.
