# ops: the function layer behind sim-table's parts

**Use the parts, not these.** `FreeSpace`, `Lens`, `Aperture`, `IdealFilter`, `Ideal4f`
and the rest ([`elements.md`](elements.md)) wrap these functions and are the documented way
to build a setup. Arguments and examples: [reference §6](../../docs/sim_table_reference.md#6-transfer-functions-and-operations-onnsim_tableops).
The [guide](../../docs/simulation_guide.md) covers conventions and
pitfalls.

The functions are here for code inside `onn` and for one-off operations on a field. Their
arguments differ from the parts: an H here is an array on the field's grid, e.g.
`four_f(u, f, pupil=iris_at_fourier(u, R, f))`, while the parts take a function plus its
parameters.

| Function | Does | Part that wraps it |
|---|---|---|
| `filter_H(u, H)`, `convolve_h(u, h)` | U·H; u * h | `IdealFilter` |
| `circ`, `gauss`, `rect`, `iris_at_fourier`, `free_space` | build H(fx, fy) on a field's grid | passed to `IdealFilter` / `Ideal4f` |
| `propagate(u, z)` | angular-spectrum propagation | `FreeSpace` |
| `lens(u, f)` | thin-lens phase | `Lens` |
| `fourier_lens(u, f)`, `fourier_lens_on(u, f, shape, dx, center)` | the 2f focal-plane field | `IdealFourierTransform` |
| `four_f(u, f1, f2, pupil)` | ideal 4f imaging | `Ideal4f` |

`python onn\sim_table\ops.py` runs the checks:
- low-pass pass/block and Parseval;
- Gaussian-beam w(z);
- the 2f spot at `f·sinθ`;
- 4f inversion and magnification;
- Bolduc encoding through an off-axis iris.
