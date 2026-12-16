# MPLC design: three-layer optical neural network on one SLM

What the planned setup in [`system_design.jpeg`](system_design.jpeg) does, how light moves
through it, and what each part is for.

![System design](system_design.jpeg)

*The drawing is a top view of the optical table and is not to scale. Its angles are much larger
than the real ones (see [Angles](#angles-the-drawing-exaggerates)).*

## In one paragraph

The system is a **multi-plane light conversion (MPLC)** network with a **nonlinear activation
after every layer**. One phase-only SLM is split into **three regions**, one for each layer. The
beam hits the SLM three times. After each hit it leaves along its own horizontal line, passes a
PBS and a λ/4 plate, goes through the **nonlinear (NL) subsystem** and comes back. The PBS then
sends it down through a λ/2 plate and a fold mirror onto the next SLM region. After the third
layer the beam misses the fold mirror and reaches the **output camera**, which reads out the
network's result. The three SLM hits sit **side by side horizontally, all at the same
height**. A **monitor arm** (a 4f relay behind a flip mirror on a translation stage) images the SLM plane onto a second
camera for alignment and debugging.

```
input ─► SLM region 1 ─► NL ─► SLM region 2 ─► NL ─► SLM region 3 ─► NL ─► output camera
         (layer 1)            (layer 2)             (layer 3)
```

Each layer is: **phase mask** (the trainable weights) → **free-space propagation** →
**nonlinear activation** → free-space propagation to the next plane.

**Input data** is written onto SLM region 1 as a phase pattern (the SLM is phase-only), added to
the layer-1 weights. They sit in the same plane with no propagation between them, so the layer-1
mask only changes the phase at each point; mixing across the beam starts with the propagation
after region 1, and regions 2 and 3 are fully free weights.

## Goal and lab constraints

- **Goal:** first, the whole system working with a **plain mirror at the NL entry**. It must
  send the light back the same way the NL subsystem will. Then the NL subsystem, then a task.
- **First task:** MNIST digits, 10 classes.
- **Table:** **100 × 45 cm** for everything, including the beam expander, input mirrors and
  cameras.
- **Laser:** Thorlabs HRS015B (633 nm, >1.2 mW, linear >1000:1, beam 0.65 mm; see
  [laser notes](../equipment_setup/laser/README.md)). It sits **off our table** and is shared
  with another setup, so only part of its power reaches us. Its 0.65 mm beam needs a beam
  expander.

## Components

| Part (label in drawing) | What it does |
|---|---|
| **input source** | The laser: Thorlabs HRS015B stabilized HeNe, 633 nm, 1.2 mW (see [laser notes](../equipment_setup/laser/README.md)), with a beam expander. The input data is written onto SLM region 1. It must be linearly polarized **horizontally**, along the SLM's liquid-crystal axis (see [SLM notes](../equipment_setup/slm/README.md)). |
| Two input mirrors | Steer the input onto SLM region 1. Two mirrors give the angle and position adjustments needed to align the beam. The second one sits close to the beams going from the fold mirror to the SLM, so it is a **square frameless mirror**. |
| **SLM** | Meadowlark 1920×1200 phase-only SLM, split into 3 regions side by side horizontally (all at the same height). Each region shows *layer phase mask + blazed grating*. The grating sends the **+1 order** back along that layer's horizontal line. |
| **PBS** | Polarizing beam splitter. It **transmits** the horizontally polarized light coming from the SLM toward the NL subsystem. It **reflects** the vertically polarized light coming back, sending it down. This lets the outgoing and returning beams share one line. |
| **λ/4** | Quarter-wave plate, fast axis at 45°. The beam passes it twice (out and back), which together act as a λ/2 plate: horizontal becomes vertical, so the PBS reflects the returning beam. |
| **NL entry** | The input to the **separate nonlinear subsystem**, which is not drawn. It applies the activation function and sends the light back along the same line. |
| **λ/2** | Half-wave plate, axis at 45°. It turns the returning light from vertical back to horizontal, because the SLM only modulates horizontal polarization. |
| Fold mirror (lower left) | Sends the beams returning from layers 1 and 2 up to SLM regions 2 and 3. The return from layer 3 must **miss** it, so it is a **square frameless mirror** whose edge sits between beams 2 and 3. |
| **output camera** | Records the intensity after layer 3 + NL. This is the network output (for example, the class is the detector region with the most light). **No lens** in front of it in the current design. |
| Pick-off **flip mirror** → **len** → mirror → **FP** → **len** → **camera** | **Monitor arm**, used only during alignment. The pick-off is a **square frameless mirror** on a **flip mount** and a **translation stage**: it can sample any one of the three beams, or none (flipped out). The arm is a 4f relay that images the SLM plane onto the monitor camera. **FP** is the Fourier plane between the two lenses. An iris there can pass the +1 order and block the 0th order and the other diffraction orders. |

## Light path, step by step

1. **Input.** Horizontally polarized light from the source goes over the two input mirrors and
   hits **SLM region 1** at an angle.
2. **Layer 1 on the SLM.** Region 1 adds the layer-1 phase mask and a blazed grating. The +1
   order leaves along horizontal line 1 toward the PBS. The specular 0th order leaves at the
   mirror angle and is dumped.
3. **To the NL subsystem.** The PBS transmits the horizontally polarized beam. The λ/4 makes it
   circular. The beam enters the NL subsystem.
4. **Activation and return.** The NL subsystem applies the activation and sends the light back
   along line 1. The second λ/4 pass makes it **vertical**.
5. **Fold back to the SLM.** The PBS reflects the vertical beam down. The λ/2 turns it horizontal
   again. The fold mirror sends it up to **SLM region 2**.
6. **Layers 2 and 3.** Steps 2–5 repeat on line 2 (SLM region 2) and line 3 (SLM region 3).
7. **Output.** The beam returning from layer 3 is reflected down by the PBS, passes the λ/2,
   **misses the fold mirror**, and lands on the **output camera**.

### Polarization along one layer

| Where | Polarization |
|---|---|
| Input / onto the SLM | Horizontal (H) |
| SLM → PBS | H (PBS transmits) |
| After λ/4, going out | Circular |
| Back from NL, after λ/4 | Vertical (V) (PBS reflects down) |
| After λ/2 → onto the next SLM region | H |

## The SLM as three layers

- The SLM area is divided into three regions, one per layer, **side by side horizontally**: all
  three hits are at the same height and differ only in horizontal position. So the drawing's
  top view shows the real layout, and each region's grating steers in the horizontal (table)
  plane.
- Each region shows its layer's trained phase mask plus a blazed grating, wrapped modulo 2π.
- Using the **+1 order** separates the useful light from the unmodulated 0th order (specular
  reflection plus whatever the SLM fails to modulate). The 0th order leaves at the specular angle
  and never enters the network.
- Each region's grating period and direction set where its +1 order goes. They are tuned so each
  layer's output follows its own horizontal line and returns at the right spot. This is what
  [`beam_steer`](../onn/hardware/beam_steer.md) does, using a camera as the target.
- With the 1920×1200 panel at 8 µm pitch (15.4 × 9.6 mm) mounted landscape, three equal regions
  along the 1920-px side are about 640 × 1200 px (5.1 × 9.6 mm) each. The exact widths and
  centres follow the beam size and the spacing between the three lines.

## Angles: the drawing exaggerates

The angle between a beam arriving at the SLM and its +1 order leaving is the grating's
deflection angle, `sin θ = λ / Λ`, where Λ is the grating period. At 633 nm and 8 µm pitch:

| Grating period | Deflection θ |
|---|---|
| 2 px (16 µm), the hard limit | ≈ 2.3° |
| 4 px (32 µm) | ≈ 1.1° |
| 8 px (64 µm) | ≈ 0.57° |

So the real angle between incoming and outgoing beams is **a degree or two**, not the ~17°
drawn. As a result, the incoming and outgoing beams separate slowly: at 1° they are only about
17 mm apart after 1 m. That is why the three mirrors that sit next to other beams (the second input mirror, the fold
mirror and the pick-off) are **square frameless mirrors**: with no frame, a mirror's edge can sit
right next to a beam without clipping it. The path lengths still have to give enough space
between beams for those edges.
[`fourier_spatial`](../onn/processing/fourier_spatial.md) converts angle to position for planning this.

## Monitor arm

- The pick-off is a square frameless mirror on a **flip mount** and a **translation stage**.
  The stage moves it across the three lines, so it can sample the SLM output of **any one layer** (line 1,
  2 or 3), before that layer's NL stage. Flipped out, it samples none and costs no light while the network runs.
- When flipped in on line k, it blocks that line, so layers after k get no light. Being frameless,
  it does not clip the neighbouring lines.
- Moving between lines changes the SLM → lens 1 path by the line spacing (a few mm). The image
  may need a small refocus (camera position) when switching lines.
- When in, the pick-off mirror sends the SLM output up through the first lens, over a mirror,
  through the Fourier plane (FP) and the second lens to the monitor camera.
- In a 4f relay, the distances are SLM → lens 1 = f₁, lens 1 → FP = f₁, FP → lens 2 = f₂, and
  lens 2 → camera = f₂. The camera then sees the SLM plane magnified by −f₂/f₁. Choose f₂/f₁ so a
  full SLM region fits on the camera sensor.
- The **FP** has the angular spectrum of the SLM field: the diffraction orders appear as
  separate spots. Put an iris there to keep only the +1 order.
- Uses: checking each layer's output on its own, aligning the layers one by one, and running
  [`slm_lut`](../onn/hardware/slm_lut.md) and [`beam_steer`](../onn/hardware/beam_steer.md) with a
  [`zelux`](../onn/hardware/zelux.md) camera.

## Requirements this design puts on other parts

- **NL subsystem:** it must send the light back along the line it came in on and act like a
  mirror for polarization, so that the second λ/4 pass gives vertical polarization. Light that
  comes back depolarized or horizontal goes back through the PBS toward the SLM and is lost (and
  can add stray light).
- **Input laser:** horizontal polarization, aligned with the SLM's liquid-crystal axis.
- **SLM LUT:** a calibrated 633 nm LUT (planned with `slm_lut`), so that each phase mask gives
  the phase it is meant to.
- **Model:** the training model must include the real free-space distances between planes (SLM →
  NL → SLM, and the last NL return → output camera) and the NL subsystem's response, because
  there are no lenses in the main path.

## Open points

How to resolve them, step by step: see the **[work plan](PLAN.md)**.

- **Laser delivery.** How the beam is brought from the shared laser to our table (beam splitter
  or flip mirror), and how much power reaches us.

- **NL subsystem.** Its design, its activation function, and whether it contains optics (for
  example imaging) that change the free-space propagation the model must use.
- **Beam size and distances.** The beam size, the spacing between the three lines, and the
  free-space distances between planes, including the last NL return → output camera distance
  (there is no lens there, so the camera sees the free-space-propagated field).
