# Plan: resolving the open points of the MPLC design

How to settle the open points in the [design README](README.md): beam size, line spacing and
distances; the nonlinear (NL) subsystem; the training model; and the input-data encoding.

*Written 2026-12-10.*

## Order of work

The points depend on each other, so work through them in this order:

```
0. Inputs        laser, table space, task, data encoding
1. Geometry      simulation → beam size, spacing, distances, lenses or not
2. Linear system plain mirror at NL entry: align and check against the simulation
3. NL subsystem  requirements → shortlist → bench test → response curve
4. Model         simulation + measured NL → train → calibrate
```

The distances and beam size (step 1) decide how much detail each SLM mask can carry. That
decides whether the main path needs lenses, which shapes the NL subsystem (step 3). The NL
response then goes into the training model (step 4).

---

## Step 0: collect the inputs

These numbers drive everything after.

**Primary objective:** a working 3-layer system with a **plain mirror at the NL entry** (steps
1–2). It must send the light back exactly as the NL subsystem will later. A task and the NL
subsystem come after that.

- [x] **Laser:** Thorlabs **HRS015B**, stabilized HeNe (see [laser notes](../equipment_setup/laser/README.md)).
  - 632.99 nm, **>1.2 mW**, TEM00, linear polarization **>1000:1**.
  - Beam diameter **0.65 mm**, divergence 1.4 mrad. Its Rayleigh range is only ~0.5 m, so over
    a ~2 m loop it would grow ~4×.
  - **A beam expander is needed** to reach a ~3 mm beam at the SLM (~5×, for example f = 30 mm →
    150 mm). Step 1 sets the exact size, and so the magnification.
  - No polarizer is needed. Set horizontal polarization with a λ/2 (or by rotating the head).
  - It is destabilized by light reflected back into it, so no surface may send light straight
    back into the laser. Tilt surfaces slightly, or add an isolator if the lock is unstable.
  - Backup: NKT SuperK (supercontinuum + VARIA filter). Not used for now.
- [ ] **Table space:** the longest free path you can fold on the table.
- [x] **Task:** MNIST digits, 10 classes, as the **first** task. It comes after the mirror
      system works (step 2).
- [x] **Input-data encoding:** **written onto SLM region 1.** Region 1 shows *data + layer-1
      weights*; layers 2 and 3 are fully free to train. No extra hardware.
  - The SLM is phase-only, so the data enters as a phase pattern.
  - Data and layer-1 weights sit in the same plane, so they simply add up in phase. With no
    propagation between them, the layer-1 mask acts on each point separately, and only
    regions 2 and 3 can mix information across the beam.
  - The model in step 4 must treat region 1 the same way.

---

## Step 1: beam size, line spacing and distances (simulation)

### Why this comes first: a quick estimate

At 633 nm with 8 µm pixels, the grating turns the beam by:

| Grating period | Angle |
|---|---|
| 2 px | 2.27° (limit, low efficiency) |
| 3 px | 1.51° |
| 4 px | 1.13° |
| 6 px | 0.76° |

**The bundles force long paths.** Each bundle of three lines is about 13 mm wide (two ~5 mm
spacings plus a ~3 mm beam). For the incoming and outgoing bundles to clear each other in the
table plane, the PBS, fold mirror and input mirror must sit at least this far from the SLM:

| Angle | Min. distance |
|---|---|
| 1.0° | ≈ 745 mm |
| 1.5° | ≈ 500 mm |
| 2.0° | ≈ 370 mm |

So one layer's loop (SLM → NL → SLM) is about **2 m of free space**.

**Long paths limit how fine the masks can be.** Over a distance z, a mask detail of size δ
spreads by about z·λ/δ. Allowing a 3 mm beam to spread by at most ~1 mm (into the margin before
the next region):

| z | Smallest useful detail | Details across the beam |
|---|---|---|
| 0.3 m | 0.19 mm | ~16 |
| 1 m | 0.63 mm | ~5 |
| 2 m | 1.27 mm | ~2 |

With the current layout, each mask can only shape the beam coarsely, so the network has little
capacity. The simulation needs to confirm this and choose a fix.

### 1a. Build the simulation tool

A new tool, for example `tools/mplc_sim/`, following the repo conventions (its own README,
units in names, a `results/` folder).

- [ ] Angular-spectrum propagation of a complex field: SLM region → NL plane → next SLM region
      → … → output camera.
- [ ] SLM region model: phase mask + blazed grating, 8 µm pixels, region aperture.
- [ ] Apertures at each frameless mirror edge (input mirror, fold mirror, pick-off) and the PBS.
- [ ] Pluggable NL function at the NL plane: identity (mirror) for now, the measured curve later.
- [ ] Outputs: power clipped at each edge, leakage between lines, field size at each plane, and
      how much mask detail survives each hop.
- [ ] Parameter sweeps over grating angle, distances, beam waist and region split. Save the
      results as self-describing files (for example `sweep_633nm_w3mm.csv`).

### 1b. Choose one of the layout fixes

Compare these in the simulation:

| Option | What changes | Effect | Cost |
|---|---|---|---|
| **A. Separate in/out beams vertically** | Incoming beams arrive with a slight upward tilt; the grating sends the +1 order back level. All hits stay at the same height. | In/out separation needs ~1 beam diameter (~4 mm) instead of the whole bundle (~13 mm). Min. distance drops to **~150–230 mm**, ~3× shorter. | Fold mirror and input mirror at a slightly different height; the gratings get a vertical part. |
| **B. Relay lenses in the loop** | Lenses make the NL plane an image or Fourier plane of each SLM region. | Path length no longer blurs the field; masks keep fine detail. | One shared lens focuses all three parallel lines to the same spot. You'd need one lens per line (a lens array at ~5 mm pitch) or a different tilt per region. More alignment. |
| **C. Keep it as is** | Nothing. | Low capacity. | Fine only for a first demo with a small task (2–4 classes). |

A and B can be combined.

- [ ] Choose the option. Update the drawing and the [README](README.md).

### 1c. Fix the numbers

- [ ] Beam waist at the SLM, region widths and centres, and the line spacing.
- [ ] Every distance: SLM → PBS → NL, NL → PBS → fold mirror → SLM, and last NL return → output
      camera.
- [ ] Output camera distance: the output field and the detector regions must fit the Zelux sensor
      (1440 × 1080 px at 3.45 µm ≈ 5.0 × 3.7 mm). There is no lens there, so this distance is part
      of the model.
- [ ] Frameless-mirror edge positions, with clearance margins from the simulation.
- [ ] Monitor arm focal lengths f₁ and f₂ so one SLM region fits on the monitor camera.

---

## Step 2: bring the system up as a plain linear network

Put a **plain mirror at the NL entry**. This gives a 3-layer linear network on the same path, so
everything except the NL element can be checked first.

- [ ] Write a custom 633 nm LUT with [`slm_lut`](../tools/slm_lut).
- [ ] Align the input onto SLM region 1. Steer each region's +1 order onto its line with
      [`beam_steer`](../tools/beam_steer), using the monitor arm on that line.
- [ ] Check the polarization round trip. The return must be reflected by the PBS; measure what
      leaks through.
- [ ] Check the frameless-mirror clearances: no clipping, no light picked up from neighbouring
      lines.
- [ ] Show known test masks (for example a lens phase or a tilt) and compare the monitor and
      output camera images with the simulation. **Only move on when they match.** This shows the
      simulation can be trusted for training.
- [ ] Optional: train a linear 3-layer network and run it, as a baseline before adding the NL.

---

## Step 3: NL subsystem

### 3a. Write down the requirements

- [ ] **Returns light along the line it came in on.**
- [ ] **Works at the intensity you have:** laser power and beam size from step 1 give the
      intensity at the NL plane. Write this budget down first.
- [ ] **The three spots act independently:** no cross-talk between lines (watch out for heat
      spreading).
- [ ] **Response time** suits a static-image task. Slow (ms–s) is acceptable.
- [ ] **Polarization works out.** Light currently arrives at the NL **circular**. Liquid-crystal
      and photorefractive elements need linear polarization. A **Faraday rotator in place of the
      λ/4** fixes this cleanly: it still turns horizontal into vertical over the round trip, and
      the light at the NL element is linear (45°). Check the chosen layout with Jones calculus.
- [ ] **What optics it contains** (imaging or not), consistent with the choice in step 1b.

### 3b. Candidates (633 nm, low-power continuous laser)

| Option | Effect | Pros | Cons |
|---|---|---|---|
| Dye-doped liquid-crystal cell + mirror behind it | Intensity-dependent phase | Strong effect at mW levels | Slow (ms–s); needs linear polarization |
| Photorefractive crystal (SBN, BaTiO₃) | Self-focusing / defocusing | Works at low power | Slow; polarization-sensitive; crystals are costly |
| Thermal lens in an absorbing liquid | Intensity-dependent phase | Simple and cheap | Heat spreads sideways, so the effect isn't local and may couple the lines |
| Optically addressed SLM (light-controlled SLM) | Intensity-dependent phase or amplitude | Built for this; reflective | Costly; needs setup |
| Saturable absorber | Intensity-dependent transmission | Classic neuron-like activation | Usually needs high intensity, so it's hard with a few mW unless tightly focused |

- [ ] Shortlist 1–2 candidates that meet the requirements in 3a.

### 3c. Measure, then model

- [ ] Bench-test a candidate. Measure output against input intensity (and phase if possible)
      with the [`zelux`](../tools/zelux) camera.
- [ ] Fit the response curve as a per-point function f(E). Note how nonlocal and how fast it is.
- [ ] Put f(E) into the simulation. Check that the network trains well with that **real**
      strength of nonlinearity **before** buying or building the final version.
- [ ] Replace the mirror at the NL entry with the NL subsystem. Repeat the step 2 checks.

---

## Step 4: training model

- [ ] The model to train against = the step 1 simulation (real distances, apertures, region
      layout) + the measured NL curve from step 3.
- [ ] Train offline in PyTorch on that model. Output = the detector regions on the output camera.
- [ ] Constrain the masks to the useful level of detail found in step 1. The simulation won't
      match the bench if the masks contain finer detail than survives the propagation.
- [ ] Calibrate the model against the bench: fit the real distances, tilts and aberrations from
      per-layer monitor images (pick-off on each line in turn).
- [ ] Optional: fine-tune on the real system using output camera measurements.

---

## Decisions log

Fill in as decisions are made.

| Date | Decision | Why |
|---|---|---|
| 2026-12-13 | Laser: HRS015B (633 nm, 1.2 mW, 0.65 mm). Expander to ~3 mm. | The lab's stabilized HeNe. |
| 2026-12-13 | First goal: the 3-layer system with a mirror at the NL entry. | Check everything except the NL element first. |
| 2026-12-13 | First task: MNIST, 10 classes, after the mirror system works. | Standard benchmark. |
| 2026-12-13 | Input data written onto SLM region 1, with the layer-1 weights. | No extra hardware or alignment. |
