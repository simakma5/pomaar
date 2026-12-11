# ULA layout comparison: running plan and log

Working notes of the SBR+ comparison of two layouts of a single-polarized MIMO ULA for the
first X-band prototype (8 Tx at λ/2, 4 Rx at 4λ, a hole-free 32-element virtual ULA):

* **inline**: Tx and Rx arrays side by side along y (azimuth): a long, flat board;
* **stacked**: the Rx array on top of the Tx array (both centred in y), the rows
  `gapTxRxElevation` apart: a shorter, taller board with the same virtual array.

The question is what the larger Tx–Rx displacement of the inline layout costs. The method and
the pitfalls come from the bistaticity investigation (`../bistaticity/investigation_log.md`,
`../bistaticity/README.md`).

## Where everything lives

| What | Where |
| --- | --- |
| AEDT project | `~/Projects/AEDT/ula_comparison/ula_comparison.aedt`, the user's design `ula_comparison` (template) and the investigation's designs |
| Scripts, this log, README | `src/pomaar/simulator/investigations/ula_comparison/` (until 2026-11-12 `src/pomaar/simulator/investigation/ula_comparison/`); shared code in `src/pomaar/simulator/tools/` |
| Exports (.npz), run logs | `data/interim/ula_comparison/` |
| Figures, CSVs | `data/processed/ula_comparison/` |
| Throwaway scripts | `sandbox/ula_comparison/` (gitignored) |

## Plan (user's steps, 2026-11-12)

* [x] 1. Parametric beams (V and H) in every element CS, Tx/Rx assignment.
* [x] 2. Check the simulation setup (centred at 9.4 GHz).
* [x] 3. Scattering target at a reasonable distance (lessons of the bistaticity study).
* [x] 4. Investigation runs per target type, always inline against stacked.
* [x] 5. Exports, processing, comparison figures.
* [x] 6. Patterns, severity, design rules.

## Log

### 2026-11-12

* Project backed up before any edit (scratchpad copy `ula_comparison_before_beams.aedt`).
* Step 1 (`complete_beams.py`): 22 parametric beams added, V then H in `Tx2CS` ... `Tx8CS` and
  `Rx1CS` ... `Rx4CS`, in the form of the user's GUI-made `Tx1V`/`Tx1H`. The beam widths are
  component-local design parameters `beamWidthV`/`beamWidthH`, mapped to the design variables
  of the same name. PyAEDT's `create_sbr_antenna` writes the expressions into the definition
  without that mapping, so it was not used. Each definition gets a fresh identifier, as the GUI
  and PyAEDT do: the first trial pair (`Tx2CS`) had none, and it was deleted (no definition
  lingered) and re-created. Checked in the saved `.aedt`: every definition and instance equals
  `Tx1V`/`Tx1H` up to names and IDs, and every instance sits in its own CS.
* Tx/Rx: the 16 Tx ports (`Tx<k><P>1_p1`) transmit to the 8 Rx ports, 128 pairs. This replaces
  the GUI default Tx1V <-> Tx1H. The saved matrix stores one row per receiver (the known-good
  form of the bistaticity project). Ports parse with `parse_port`: `Tx3V1_p1` ->
  ('Tx', 'V', 'Tx3').
* Step 2, setup check:
  * centre: `centreWavelength` = 31.893 mm gives 9.3999 GHz. The sweep 7.4–11.4 GHz is
    centred on it; 4 GHz is 42.6 % fractional bandwidth. 201 points at 20 MHz: range
    resolution c/2B = 37.5 mm, unambiguous range c/(2Δf) = **7.49 m**. A target farther away
    aliases in the range profiles (the frequency-domain products are unaffected). At 11.4 GHz
    the λ/2 spacing is 0.61 λ, so grating lobes enter the visible region only when steering
    beyond about 40°;
  * SBR+: 4 rays/λ, 5 bounces, PTD + UTD, the same as the bistaticity study (T4: converged
    above about −55 dB re co-pol). The mesh slider is 5: a sphere needs 9 (bistaticity T6);
  * frame: beams look along +x with H along y and V along z (ISO 8855, as the processor
    assumes). 'Phase Center Mode' is SinglePhaseCenter, which did not collapse the antennas'
    own phase centres in bistaticity T3;
  * **geometry bug**: `TxArrayCS`/`RxArrayCS` sit at ∓((countTx−1)·spacingTx + gapTxRxAzimuth
    + (countRx−1)·spacingRx)/2. That distance between the array centres adds the full lengths
    instead of the half lengths, so the last Tx and the first Rx are **295.0 mm** apart instead
    of gapTxRxAzimuth = 47.8 mm. The extent is 789.4 mm = 24.75 λ instead of 542.2 mm = 17.00 λ.
    The virtual array is right either way (32 elements t + r at 15.95 mm, centred on y = 0);
  * `gapTxRxElevation` exists but no CS uses it (both array CSs at z = 0). There is no
    TargetCS or target yet.
* Size of the effect, from the geometry alone. The two-way path to a target at range R along
  û is |t − p| + |r − p| ≈ 2R − û·(t + r) + |v⊥|²/(4R) + |d⊥|²/(4R), with v = t + r and
  d = r − t. The virtual-array model keeps the first two terms. The |v⊥|² term is the virtual
  array's own Fresnel term and is the same in both layouts. The |d⊥|²/(4R) term is the
  phase-centre approximation's error and depends on the layout. Largest values with the gap
  fixed:

  | Layout | Tx–Rx baseline \|d\| | k d²/(4R) at 3 m / 7 m | β_max at 3 m |
  | --- | --- | --- | --- |
  | inline (as built, bug) | 295–789 mm | 586° / 251° | 15.1° |
  | inline (fixed) | 48–542 mm | 277° / 119° | 10.4° |
  | stacked, h = 1.5 λ | 49–252 mm | 60° / 26° | 4.8° |

  Within each Rx block the baseline falls linearly with the Tx index while v rises. The error
  is therefore periodic over the virtual array, with the Rx spacing (8 virtual elements) as
  its period, and should produce paired-echo or grating-like sidelobes at sin θ ≈ ±m/4. The
  target's bistatic lobe (bistaticity study: β₀ ≈ λ/D) comes on top. At 9.4 GHz, β₀ is about
  17° for a 15 cm trihedral and 9° for a 30 cm one, so the inline layout reaches past the
  first null of a 30 cm trihedral at 3 m.
* Decisions (user, after the check): fix the gap and add a layout switch; stacked row pitch
  h = 2 λ and 4 λ; targets sphere r = 100 mm, trihedral a = 300 mm, dihedral 300 mm at roll
  0° and 90°; ranges 3, 5, 7 m at azimuth 0° and 20°.
* Template fixed (`build_designs.py --fix-template`; backup `ula_comparison_after_beams.aedt`):
  `layoutStacked` (0 inline, 1 stacked), `baselineInline` = (countTx−1)·spacingTx/2 +
  gapTxRxAzimuth + (countRx−1)·spacingRx/2 (the distance between the array centroids), and
  `gapTxRxElevation` = 2·centreWavelength (was 0 mm and unused). The array CSs are now at
  y = ∓(1−layoutStacked)·baselineInline/2, z = ∓layoutStacked·gapTxRxElevation/2. The virtual
  array t + r is centred on the origin in every layout, so TargetCS's range and azimuth are
  measured from its centre. `check_geometry.py`: every beam footprint as AEDT places it equals
  `geometry.element_positions` to < 1 µm for inline and for stacked at 2 λ and 4 λ. Inline: Tx8
  at y = −91.69 mm, Rx1 at −43.85 mm (gap 47.84 mm), extent −203.32 … 338.86 mm. Stacked:
  Tx ±55.81 mm, Rx ±191.36 mm.
* Per-target designs `ULASphere` (r = 100 mm, mesh slider 9), `ULATrihedral` (a = 300 mm) and
  `ULADihedral` (300 mm), built by `build_designs.py --build` as replicas of the template:
  variables, CSs (in reference order), beams, Tx/Rx and setup copied, plus TargetCS and the
  target from `sbr_simulator`. AEDT design copy/paste was not used: it is untested on this
  headless display, where object copy/paste hangs. Checked against the template: the
  `inspect_design` outputs differ only in the target, its variables and the setup name
  (`Setup` against `Setup1`; the scripts read the names back). In the saved file the 24 beam
  definitions, the Tx/Rx matrix and port order, the setup (7.4–11.4 GHz at 20 MHz, 4 rays/λ,
  5 bounces, PTD + UTD), the mesh settings and the phase-centre mode are identical. The
  template has no target and is not solved; it is the master of the scene.
* Trust checks (inline, 3 m, boresight; the largest baselines), exports `t_*`:
  * T1 level (sphere): |S|² against the radar equation (σ = πa², G = 41253/(30·60), exact
    ranges): mean −0.40 dB (HH) and −0.37 dB (VV), over the band −1.14 … +0.22 dB and −0.56 …
    −0.09 dB. Pass.
  * T3 paths (sphere): each channel's residual against its exact specular path
    |t − c| + |r − c| − 2a cos(β/2), from the phase slope over the band, is −0.14 … +0.20 mm,
    and the phase at 9.4 GHz is within ±1.2°. Against the far-field model the residual is
    1.8 … 27 mm, wrapping through ±180°. SBR+ resolves every channel's own near-field path, so
    the effect under study is in the data. Pass.
  * T4 ray density, 8 against 4 rays/λ (trihedral 93 / 52 s, dihedral 136 / 54 s, sphere 32 /
    31 s): beamforming metrics (far field, Taylor, band) within 0.04 dB and 0.04°; the
    per-channel amplitude profile within 0.26 / 0.29 dB (trihedral HH / VV) and 0.05 dB
    (dihedral); the target phase within 2.0° (trihedral) and 0.5° (dihedral). The trihedral's
    worst single channel and frequency differs by −11.6 dB re |S| (median −42 dB at 9.4 GHz).
    The sphere is identical at both densities (−210 dB): its convex, fully lit facets take
    analytic PO currents and the rays only decide visibility. A repeated 4-ray solve agrees to
    −212 dB (rounding). Pass; production runs at 4 rays/λ.
  * Per-channel look (inline, 3 m, HH; `sandbox/ula_comparison/trust_channels.png`):
    * sphere: amplitude flat (±0.4 dB); phase on the exact path. Against the far-field model
      it is the predicted sawtooth with the period of the Rx blocks on top of a quadratic.
    * trihedral: phase on the exact path within about ±20° in the strong channels. The
      amplitude falls block by block with the Rx index, i.e. with the baseline: Rx1 0 … −2 dB,
      Rx2 −2 … −7 dB, Rx3 −9 … −21 dB, Rx4 about −20 dB. β reaches 10.4°, past the bistatic
      lobe (β₀ ≈ 9°), and in the Rx4 block the phase leaves the exact path (+70 … +140°).
      Far-field beamforming then loses only about 1 dB, because the far half of the aperture
      hardly counts: the target trades phase-error loss for a shorter effective aperture.
      The −3 dB width has to be read next to the peak loss.
    * dihedral, roll 0° (seam along y): amplitude a smooth taper symmetric in t + r, −10 dB at
      the ends. That is the 300 mm face's specular aspect pattern along y (first null
      λ/(2L) ≈ 3°), which depends on t + r, not on the baseline. Phase on the exact path
      within ±25°.
    * A hypothesis tested and dropped: that a large trihedral in its near field returns along
      the image path |2c − t − r| (a function of t + r only, i.e. the virtual-array model). Its
      strong channels follow the exact point path |t − c| + |r − c| instead.
* Production launched (`run_production.sh`, log `logs/production.log`): per design
  `InlineSweep` (layoutStacked 0) and `StackedSweep` (layoutStacked 1, h = 63.786 and
  127.572 mm), over targetRange 3/5/7 m and targetAzimuth 0/20° (and targetRoll 0/90° for the
  dihedral); 72 solves; exports `<design>_<inline|stacked2|stacked4>_az<0|20>[_roll<r>]`.
* Production finished: 72 solves, 24 exports, no errors; every export at target ranges 3, 5,
  7 m and its footprints on the formula (export.py's 1 µm check).
* `analyse.py` (focused range, cuts, tables, figures; 7 min). Metrics are for the uniform and
  Taylor (n̄ = 5, −35 dB) weights, at 9.4 GHz and coherent over the band, with far-field
  (virtual-array, a = e^{+jk û·(t+r)}) and exact-path (|t − p| + |r − p|) steering, each cut at
  the range where the band-coherent beam peaks. HH and VV agree to 0.3 dB and 0.3° (the PSL
  details differ by up to 7 dB in one case: dihedral 90°, inline, 3 m, Taylor, 9.4 GHz), so the
  log quotes HH. Azimuth 20° behaves like 0°: the same bias, the beam 1/cos 20° wider.
* Figure fixes after viewing: overlapping labels in `layouts.png` and `metrics_vs_range_*.png`,
  cut-off suptitles, and a 1e−12 offset on the exact-path bias axis (values rounded to 0.001,
  minimum axis spans).

#### Results (HH, band-coherent unless noted)

| Target, steering | Layout | Peak (unif.) 3 / 5 / 7 m | Bias 3 / 5 / 7 m | PSL Taylor 3 / 5 / 7 m | −3 dB width 3 m (unif.) |
| --- | --- | --- | --- | --- | --- |
| sphere, far | inline | −4.1 / −1.2 / −0.6 dB | −2.45 / −1.50 / −1.05° | −5.1 / −11.5 / −15.2 dB | 3.50° |
| sphere, far | stacked | −1.3 / −0.5 / −0.2 dB | 0 | −18.7 / −23.6 / −26.7 dB | 3.20° |
| sphere, exact | inline | 0 dB | 0 | −25.2 / −28.5 / −31.2 dB | 3.20° |
| sphere, exact | stacked | 0 dB | 0 | −44 dB | 3.20° |
| trihedral, far | inline | −1.1 / −1.0 / −0.6 dB | −0.80 / −1.20 / −1.00° | −8.6 / −12.0 / −15.2 dB | 4.40° |
| trihedral, far | stacked | −1.2 / −0.5 / −0.3 dB | 0 | −18.9 / −23.3 / −26.5 dB | 3.50° |
| trihedral, exact | inline | −0.7 / 0 / 0 dB | +0.70 / +0.05 / 0° | −13.3 / −22.6 / −28.4 dB | 4.60° |
| trihedral, exact | stacked | 0 dB | 0 | −23.8 / −32.3 / −36.6 dB | 3.30° |
| dihedral 0°, far | inline | −2.8 / −1.2 / −0.6 dB | −2.45 / −1.50 / −1.05° | −5.3 / −11.5 / −15.2 dB | 4.00° |
| dihedral 0°, far | stacked | −0.8 / −0.4 / −0.2 dB | 0 | −20.0 / −23.8 / −26.6 dB | 3.90° |
| dihedral 90°, far | inline | −1.0 / −0.3 / −0.3 dB | +0.15 / 0 / −0.35° | −16.8 / −15.0 / −15.3 dB | 3.75° |
| dihedral 90°, far | stacked | −0.3 / −0.3 / −0.2 dB | 0 | −18.8 / −22.1 / −25.2 dB | 3.40° |
| dihedral 90°, exact | inline | −2.0 / −0.7 / −0.3 dB | +2.10 / +1.30 / +0.40° | −7.6 / −13.0 / −17.5 dB | 3.70° |
| dihedral 90°, exact | stacked | −1.3 / −0.1 / 0 dB | 0 | −13.6 / −22.1 / −28.0 dB | 3.50° |

"stacked" is h = 2 λ; h = 4 λ agrees to 0.05 dB, 0.05° and 0.6 dB PSL everywhere.

#### Patterns and their explanations

1. **The row pitch h does not matter** (2 λ against 4 λ: ≤ 0.05 dB, ≤ 0.05°, ≤ 0.6 dB PSL, the
   same amplitude and phase per channel). The vertical part of d = r − t is h for every channel,
   so its |d⊥|²/(4R) term is a common phase, and h/R ≤ 2.4° adds a common bistatic angle. (For a
   target at elevation 0 only; coupling between the rows is not modelled.)
2. **Inline + far-field steering: a bias that the geometry predicts exactly.** The sphere and the
   roll-0° dihedral (specular in azimuth) peak at −2.45 / −1.50 / −1.05° at 3 / 5 / 7 m (bias × R
   = 7.4° m), towards the Tx side, at both target azimuths. The phase-centre error
   k|d_y|²/(4R) has a part linear in the virtual position v; its slope gives the bias
   −2.47 / −1.48 / −1.06°. In closed form, with b the distance between the Tx and Rx centroids
   and σ_t², σ_r² the variances of the Tx and Rx positions along y:
   bias ≈ (b / 2R) · (σ_r² − σ_t²)/(σ_r² + σ_t²). Inline b = 295 mm and the ratio is 0.88, so
   this gives 2.47° at 3 m. **The stacked layout has b = 0: no bias at any range, by
   symmetry** (d_y² is even in v). The rest of the error is a sawtooth with the Rx-block period
   (8 virtual channels): it puts sidelobes at sin θ ≈ ±1/4 (±13 … 15° in the far-field cuts).
3. **Point-model numbers.** A point at the target and the exact element positions reproduce the
   SBR+ sphere (peak 0.3–0.7 dB, bias 0.05°). That model separates the two terms of the
   far-field error. The virtual array's own Fresnel term |v⊥|²/(4R) alone costs 0.4 dB and
   leaves the Taylor PSL at −33 dB at 3 m. **Almost all of the error is the Tx–Rx displacement**
   (the phase-centre approximation), even in the stacked layout, whose lateral baselines reach
   247 mm (the Rx array is 12 λ wide, the Tx array 3.5 λ). Far-field Taylor PSL from the point
   model:

   | R | 3 m | 5 m | 7 m | 10 m | 15 m | 20 m |
   | --- | --- | --- | --- | --- | --- | --- |
   | inline | −3.6 | −9.8 | −13.3 | −16.7 | −20.1 | −22.4 dB |
   | stacked | −17.1 | −21.9 | −24.8 | −27.8 | −30.8 | −32.3 dB |

   The error scales as Δ(d_⊥²)/R, with the spread of the squared baselines over the channels
   Δ = 0.292 m² (inline) against 0.061 m² (stacked). **Inline needs about 4.8 times the range
   for the same error**: inline at 15 m ≈ stacked at 3 m.
4. **Exact-path focusing removes the geometric error for point-like and specular targets in
   both layouts** (sphere: 0 dB, 0°, 3.2°; Taylor −44 dB stacked, −25 … −31 dB inline, the
   inline remainder being the sphere's specular point moving with β: per-channel residual
   ±4°). **It does not for a corner in the plane of the array.** The roll-90° dihedral (seam
   vertical) is a 2D retroreflector in azimuth. Its double bounce returns along the image path
   |2c − t − r|, a function of t + r alone, i.e. the virtual-array model, Fresnel term
   included. The channel phases show it: inline far-field error 15° rms at 5 m against the
   geometric 52° rms. Point focusing then adds the |d⊥|²/(4R) term that the target does not
   have: an inline bias of +2.1 / +1.3 / +0.4° and a Taylor PSL of −7.6 dB at 3 m, worse than
   far-field steering (+0.15°, −16.8 dB). The trihedral lies between the two. So **for the
   inline layout no single focusing model is right for every target**: the right model differs
   by k|d⊥|²/(4R), up to 277° at 3 m. For the stacked layout it differs by 60° at most, with
   no bias in either model.
5. **Corner reflectors lose the large-baseline channels.** Mean channel amplitude by Tx–Rx
   baseline (HH, 9.4 GHz, boresight):

   | Baseline | 0–150 | 150–250 | 250–350 | 350–450 | 450–600 mm |
   | --- | --- | --- | --- | --- | --- |
   | dihedral 90°, inline 3 / 5 / 7 m | −1.8 / −0.9 / −0.4 | −4.4 / −4.3 / −2.0 | −4.6 / −9.8 / −4.9 | −12.2 / −11.5 / −10.1 | −12.6 / −9.7 / −16.6 dB |
   | trihedral, inline 3 / 5 / 7 m | −0.8 / −0.3 / −0.2 | −3.4 / −1.0 / −0.5 | −8.3 / −2.5 / −1.2 | −17.6 / −4.9 / −2.3 | −19.9 / −8.4 / −3.8 dB |

   For the dihedral the loss depends on the baseline, not the range. That fits ray optics: a
   ray pair from t to r double-bounces only if it enters at d/2 from the seam, independent of
   R, within the half aperture of 212 mm (two 300 mm faces at 45°). Above |d| ≈ 424 mm only
   edge diffraction is left. This is a hypothesis consistent with the numbers, not yet tested
   separately. The trihedral recovers with range (its bistatic lobe in β; the target's far
   field starts sooner for its smaller effective aperture). In the inline layout the outer Rx
   blocks drop out: a shorter effective aperture and a wider beam (trihedral, 3 m: 4.6°
   against 3.3°), with higher sidelobes. This is an amplitude effect, so focusing cannot undo
   it. In the stacked layout the baselines stay ≤ 278 mm (3D), and the vertical offset of the
   roll-90° dihedral lies along its seam, where it is specular.
6. Range-image extras, common to both layouts: the trihedral and the roll-0° dihedral show a
   second, weaker return about 0.2 m in front of the target (the faces' front edges), and the
   sphere peaks at its front surface (2.90 m at 3 m).

#### Severity (this X-band prototype, 3–7 m)

* Inline with far-field processing: **severe.** A bias of 0.3–0.8 beamwidths, which is
  systematic, so it would need range-dependent correction. 4 dB loss at 3 m. Taylor sidelobes
  at −5 dB (3 m) to −15 dB (7 m), which act as ghost targets at ±13 … 15°.
* Inline with exact-path focusing: **severe for corners, fine for specular targets.** The
  correction is target-dependent (bias 0 for the sphere, +2.1° for the vertical dihedral at
  3 m), and the corners' amplitude loss on the far Rx blocks cannot be corrected.
* Stacked with far-field processing: **moderate.** No bias, ≤ 1.3 dB loss, Taylor PSL −19 dB
  (3 m) to −27 dB (7 m). The −35 dB design level is out of reach even at 20 m (−32 dB in the point model).
* Stacked with exact-path focusing: **mild.** −24 … −44 dB Taylor PSL for the sphere, the
  trihedral and the roll-0° dihedral, but −13.6 dB at 3 m (−22 dB at 5 m) for the vertical
  dihedral, whose image path the point model does not hold.

#### Design rules (distilled)

1. **Centre the Tx and Rx arrays on each other laterally** (centroid distance b = 0): it removes
   the far-field bias entirely. Otherwise bias ≈ (b/2R)(σ_r² − σ_t²)/(σ_r² + σ_t²).
2. **Minimize the spread of the squared lateral baselines, Δ(d_⊥²)**: it sets the phase-centre
   error k Δ(d_⊥²)/(4R), and the target-dependent part of any near-field correction. For an
   equal error, the minimum range scales with Δ (stacked 0.061 m², inline 0.292 m²).
3. **The vertical offset between the rows is free for azimuth processing** at elevation 0 (2 λ
   and 4 λ identical). Choose it for isolation and routing. Keep it well below the aperture of
   the smallest corner reflector of interest, so that the double bounce in elevation survives
   (offset/2 under its half aperture).
4. **Keep the largest Tx–Rx distance below the aperture of the corner reflectors you want to
   see whole** (here ≈ 424 mm for the 300 mm dihedral; the inline layout reaches 542 mm).
5. **Focus with exact paths wherever k Δ(d_⊥²)/(4R) is not small** (for the stacked layout,
   below about 10 m for −25 dB sidelobes), and keep in mind that the error left after focusing
   is target-dependent, up to k Δ(d_⊥²)/(4R).
6. For this prototype: **stacked, h = 2 λ** (the smaller board; 4 λ brings nothing here), with
   exact-path focusing below about 7–10 m when sidelobes under −25 dB matter (far-field
   Taylor PSL −27 dB at 7 m in SBR+, −28 dB at 10 m in the point model).

Caveats: idealized parametric beams (no embedded patterns, no coupling, no calibration errors),
a single isolated PEC target at elevation 0, one target size per type, and ranges ≤ 7 m (the
range ambiguity at 7.49 m). The corner aperture mechanism (pattern 5) is inferred, not isolated.

### 2026-11-12, later: code moved

* The folder moved to `src/pomaar/simulator/investigations/ula_comparison/`, next to
  `bistaticity/` and `dielectric_discrimination/`. The code this study took from the bistaticity
  scripts (session, `create_setup`, `sweep.py`) and its own copies of shared logic
  (`replace_design`, `assign_tx_rx`, the AEDT value parser) now come from
  `src/pomaar/simulator/tools/`; `run_production.sh` calls `tools/sweep.py`. Checked on a project
  copy: `build_designs.py --build` (and `--overwrite`) gives a design whose beam definitions,
  Tx/Rx matrix and port order, setup and CSs equal `ULASphere`'s; `analyse.py` and its imports
  load unchanged.

### 2026-11-12, later: single polarization, figure quantities

* Decision (user): no polarimetry. The array is single-polarized and the analysis only used the
  co-pol channel (HH and VV agreed to 0.3 dB and 0.3°). `complete_beams.py --remove V` deleted
  the 12 V beams of the template and of `ULASphere`, `ULATrihedral` and `ULADihedral` (no V
  definition left in the saved file), `assign_tx_rx` set 8 Tx -> 4 Rx, and `check_geometry.py`
  passed (< 1 µm, 12 beams). The solutions were deleted (`DeleteFullVariation`) so that
  everything is solved again, and `run_production.sh` re-ran (log `logs/production.log`; the
  dual-pol run's in `logs/production_dual_pol.log`). The dual-pol exports are kept in
  `data/interim/ula_comparison/dual_pol/` for the check that the H channels did not change;
  backup of the dual-pol project in the session scratchpad (`ula_comparison_dual_pol_solved.aedt`).
  The trust checks T1–T4 were made on the dual-pol designs; they carry over if that check holds.
* Analysis without polarization: `channels.load` refuses an export with more than one beam per
  element; `channel_matrix(export, variation)`; no `pol` column in the CSVs; the targets' labels
  say "seam horizontal/vertical" (not H/V).
* Figures (user's questions):
  * the cuts are the usual beampattern, normalized to its peak. The peak of the coherent sum
    against its ideal value is kept as one metric, the **mismatch loss** (dB, positive;
    `metrics.csv` column `mismatch_loss_db`, formerly `peak_db` with the opposite sign);
  * one y scale per figure for the channel plots (all targets and ranges) and per metric row
    for the metric plots (all targets, both steering models), so that small variations look
    small;
  * in-array positions and baselines in λ at 9.4 GHz; ranges in metres.
* Naming: the exact-path processing is frequency-domain back-projection (per image point, every
  channel's data compensated by its exact two-way delay and summed over channels and
  frequencies; Taylor-weighted where noted), so the figures call it back-projection, with
  "exact two-way paths" in parentheses. Files `*_backprojection*`, CSV column `processing`
  (`far`, `backprojection`). Older entries say "exact-path steering" or "near-field focusing"
  for the same thing.
* Single-pol production done (72 solves, 6 parametric setups in 1.4–7.2 min, against 2.3–19.3
  min with both beams; 24 exports of 32 channels, ranges 3/5/7 m). Check against the dual-pol
  exports' H->H channels (`sandbox/ula_comparison/compare_single_dual.py`): identical in 14 of
  24 exports, otherwise max |ΔS| / max |S| ≤ −206 dB (rounding). So the V beams never touched
  the H channels, the trust checks T1–T4 hold as they are, and every number above stands.
  `analyse.py` re-run (3.8 min); figures checked by eye.

### 2026-11-23: row pitch 6 λ in place of 4 λ

* Why: the CST model of the stacked array (`~/Projects/CST/analysis/stripline_aperture_series_patch_array/sim_results/2026-11-22_mimo10_rowgap_r1/`,
  mesh refinement 1) sets the rows `rowSpacingTxRx` = `boardLength` + `rowGapTxRx` apart:
  184.0 + 10 = 194.0 mm (6.08 λ) and 184.0 + 40 = 224.0 mm (7.02 λ). The series-fed columns
  alone are 184 mm long, so h = 2 λ (64 mm) is not buildable with them. Decision (user): run
  h = 6 λ = 191.358 mm (the 194 mm case, 2.6 mm off) and let it replace 4 λ in the outputs.
* The project's lock file was stale (AEDT PID 278 of an earlier container, 2026-11-16); moved to
  the session scratchpad, AEDT GUI started, project opened without prompts.
* Run (`sandbox/ula_comparison/run_stacked6.sh`, log `logs/production_stacked6.log`): per
  design `StackedSweep` replaced by gapTxRxElevation LIN 63.786 … 191.358 mm (2 λ and 6 λ),
  solved in 2.5 / 3.0 / 7.8 min (sphere / trihedral / dihedral), then 8 exports
  `<design>_stacked6_az<0|20>[_roll<r>]`, footprints on the formula (Tx z = −95.68 mm, Rx
  +95.68 mm). The inline and stacked2 exports are the 2026-11-12 ones. `run_production.sh`
  now does 2 λ and 6 λ; the 4 λ exports moved to `data/interim/ula_comparison/superseded_stacked4/`
  (their solutions stay in the project).
* `analyse.py`: layout `stacked6` instead of `stacked4`; `layouts.png` (a) offsets the layouts
  by 8 λ (6 λ overlapped). Re-run (3.9 min), all figures and CSVs replaced.
* Result: **6 λ behaves like 2 λ**, as 4 λ did. Over every target, range, azimuth, processing,
  weighting and band: mismatch loss within 0.07 dB, bias 0.05°, −3 dB width 0.1°, PSL 0.9 dB
  (largest: trihedral, 7 m, back-projection, Taylor, −36.6 against −37.5 dB). Per channel the
  largest 3D Tx–Rx baseline grows from 255 to 313 mm and β_max at 3 m from 4.9° to 6.0°, but
  the amplitude spread (corners included: trihedral 5.5 / 5.7 dB, seam-horizontal dihedral
  9.9 / 9.5 dB at 3 m) and the phase errors agree within 0.5 dB and about 1.5°. Rule 3 holds
  at this pitch: offset/2 = 96 mm stays below the 300 mm dihedral's 212 mm half aperture.
  Pattern 1 and every number of the 2026-11-12 table stand; design rule 6 now reads "stacked,
  at the pitch the boards need".
