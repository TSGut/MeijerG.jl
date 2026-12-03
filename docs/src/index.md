# MeijerG.jl

`MeijerG.jl` computes the Meijer G-function

```math
G_{p,q}^{m,n}\left(z\;\middle|\;\begin{matrix}a_1,\ldots,a_p \\ b_1,\ldots,b_q\end{matrix}\right)
```

using residue-based expansions through `HypergeometricFunctions.jl`,
Gamma-family arithmetic from `Gamma.jl` and Bessel reductions
from `Bessels.jl`.

## Features

- Supports `Float32`, `Float64`, `BigFloat`, and their complex versions.
- Supports both full-index and split-parameter calling conventions.
- Includes a formatter macro to convert Julia `meijerg()` calls to plaintext, LaTeX and Wolfram Mathematica compatible forms.
- Uses automatic reductions for common special cases and guarded log-ratio jets for supported active-pole confluence, as described in [Gutleb (2026)](https://arxiv.org/abs/2612.03037).
- Evaluates ill-conditioned residue sums in double-double working precision by default (without use of `BigFloat`).
- Exported evaluation modes:
  - `meijerg(...)`: Recommended polyalgorithm API with reductions, log-ratio jets, Slater, and contour fallback
  - `meijerg_slater(...)`: Pure Slater residue evaluation without reductions or confluence handling
  - `meijerg_jet(...)`: Standalone log-ratio jet evaluator for confluent active poles, with a choice of working precision
  - `meijerg_contour(...)`: Numerical contour-integral evaluation of the Mellin-Barnes definition
  - `meijerg_laurent(...)`: Standalone exact-confluence Laurent/log-polynomial evaluator

## Quick usage

```@example
using MeijerG

x = 0.3
v = meijerg((), (), (0,), (), -x)  # Returns exp(x)
v-exp(x)
```

```@example
using MeijerG

y = 0.7
v = sqrt(pi) * meijerg((), (), (0.5,), (0,), y^2/4)
v-sin(y)
```

We support two input modes, one aligning with the mathematical convention and one which aligns with how other software such as Wolfram Mathematica handles Meijer-G function input:

```@example
using MeijerG

# Split form: meijerg((), (), (0,), (), -x)
# Full form:  meijerg(a, b, m, n, z) with a=(), b=(0,), m=1, n=0
x = 0.3
v_split = meijerg((), (), (0,), (), -x)
v_full  = meijerg((), (0,), 1, 0, -x)
v_split - v_full
```

## Real vs. complex inputs

Following Julia conventions like `sqrt` and `HypergeometricFunctions.jl`, this package does not auto-promote real inputs to complex branches.

```@example
using HypergeometricFunctions

try
  HypergeometricFunctions._₂F₁(1/2, 1/2, 1, 2.0)
catch err
  typeof(err)
end
```

```@example
using MeijerG

try
  meijerg((), (1, 0), 2, 0, -1.0)
catch err
  typeof(err)
end
```

Pass complex input explicitly when you want the complex branch:

```@example
using MeijerG

meijerg((), (1, 0), 2, 0, -1.0 + 0im)
```

## Citing

If you use `MeijerG.jl` in your research, please cite the method paper describing the
log-ratio jet treatment of confluent and near-confluent poles:

```bibtex
@misc{gutleb2026meijergjets,
  title         = {Fast and accurate numerical evaluation of {Meijer} {G}-functions at near and exact confluence via log-ratio jets},
  author        = {Timon S. Gutleb},
  year          = {2026},
  eprint        = {2612.03037},
  archivePrefix = {arXiv},
  primaryClass  = {math.NA},
  doi           = {10.48550/arXiv.2612.03037},
  url           = {https://arxiv.org/abs/2612.03037}
}
```

To cite the software itself, use the archived release on Zenodo
([10.5281/zenodo.19430426](https://doi.org/10.5281/zenodo.19430426), which resolves to the
latest version; version-specific DOIs are listed there):

```bibtex
@software{gutleb2026meijergjl,
  title     = {{MeijerG.jl}: Numerical evaluation of the {Meijer} {G}-function in {Julia}},
  author    = {Timon S. Gutleb},
  year      = {2026},
  publisher = {Zenodo},
  doi       = {10.5281/zenodo.19430426},
  url       = {https://github.com/TSGut/MeijerG.jl}
}
```

## Logo

```@example
using MeijerG, ComplexPhasePortrait, ColorSchemes, Images

# Define periodic viridis colormap
function periodic_colormap(colors)
  base = [RGB(c.r, c.g, c.b) for c in colors]
  return vcat(base, base[end-1:-1:2])
end
viridis_colormap = periodic_colormap(ColorSchemes.viridis.colors)

# Evaluation grid and target function
xs = range(-5.0, 5.0; length=1000)
ys = range(-5.0, 5.0; length=1000)
Z  = [x + im*y for y in ys, x in xs]
f(z) = meijerg((1/2,1/2,-1/4,3.0), (0.0,1/2,5,-3/2), 2, 1, z)

# Generate image
img = Images.clamp01nan.(portrait(f.(Z), PTcgrid, colormap=viridis_colormap))

# Apply a simple disk mask
h, w = size(img)
cy, cx = (h + 1) / 2, (w + 1) / 2
r2 = (min(h, w) / 2)^2
disk_logo = [
  (x - cx)^2 + (y - cy)^2 <= r2 ? RGBA(img[y, x], 1) : RGBA(1, 1, 1, 0)
  for y in 1:h, x in 1:w
]

# Save an deploy logo
save("assets/logo.png", disk_logo);
```
