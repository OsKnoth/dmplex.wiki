A short summary. The full 3D discretization as implemented is in
[KITE3D_DISCRETIZATION.md](https://github.com/OsKnoth/dmplex/blob/main/docs/KITE3D_DISCRETIZATION.md), its status and tests in
[KITE3D_PLAN.md](https://github.com/OsKnoth/dmplex/blob/main/docs/KITE3D_PLAN.md).

## Mesh

Every primal cell (hexagon, pentagon, triangle or square) is split into kites: primal vertex,
edge midpoint, cell centre, edge midpoint (`create_kite_mesh`). The kites around a primal vertex
form its dual cell. A kite has two kinds of edges:

- **primal faces** (halves of the primal edges), between two primal cells;
- **dual faces** (centre–edge-midpoint edges), between two dual cells, inside a primal cell.

## Spaces (degree k)

| field | space | continuity | mass matrix |
|---|---|---|---|
| height h (3D: ρ, ρθ) | `KiteRadau(k+1)`: Q_{k+1} with tensor Gauss–Radau nodes | continuous inside a primal cell, broken across primal faces | diagonal (Radau nodes as quadrature) |
| velocity u | `KiteBrokenRT(k)` (RTCF_k, contravariant Piola), or `KiteDualRadau(k)` | normal component continuous across primal faces, broken across dual faces | block diagonal, one block per dual cell |
| vorticity ζ | `Lagrange(k+1)` | continuous | diagonal (GLL lumped) |

The Radau nodes never lie on primal faces, so every height dof belongs to exactly one primal cell.

## Shallow water (`NonlinearKiteShallowWater`)

The divergence pairs the broken height space with the velocity space:

$$
B_{ij} = \sum_K\int_K \phi_j\cdot\nabla\eta_i - \sum_K\sum_{F\subset\partial K\cap\text{primal}} \int_F \eta_i^K\,\phi_j\cdot n_K,
\qquad \mathbf 1^TB = 0,
$$

and the gradient is its adjoint, $G = -B^T$ (integration by parts moves the face terms onto the
dual faces, where η is single valued). With $\Pi_U(hv) = M_U^{-1}(\int h\,v\cdot\phi_j)_j$,
$\langle\zeta,\gamma\rangle = -\int u\cdot\mathrm{rot}\,\gamma$ and $\langle K,\eta\rangle = \int |u|^2/2\,\eta$:

$$
F = \Pi_U(hu),\qquad
M_U\dot u = -\int \frac{\zeta+f}{h}(\hat r\times F)\cdot\phi_j - B^T(gh + K),\qquad
M_H\dot h = BF .
$$

- Mass is conserved exactly ($F\cdot n$ is single valued on the primal faces).
- Energy $\int h|u|^2/2 + g\,h^TM_Hh/2$ is conserved by the semi-discretization: the PV term
  vanishes pointwise, and $F^TM_U\dot u + (gh+K)^TM_H\dot h = 0$ by $G=-B^T$.
- $B$ and the curl are metric free (contravariant Piola); all nonlinear terms use one quadrature
  rule with precomputed metric terms. The velocity mass must use the same rule, so that
  $\Pi_U(c\,v) = c\,v$ also on non-affine kites.

## Extension to the 3D compressible Euler equations (`KiteNonhydrostatic`)

A direct product of the 2D spaces with the vertical layers, Lorenz staggering:

| field | space |
|---|---|
| ρ, ρθ | `KiteRadau` ⊗ DG0 (layer values) |
| w | `KiteRadau` ⊗ CG1 (interface values) |
| u_h | velocity space ⊗ DG0 |

Every Radau node carries one vertical column. Per layer the horizontal terms are those of shallow
water with ρ in place of h, θ = ρθ/ρ and the Exner pressure π:

$$
F = \Pi_U(\rho u),\quad F_\theta = \Pi_U(\theta F),\quad
M_U\dot u = -\int\frac{\zeta+f}{\rho}(\hat r\times F)\cdot\phi_j - B^TK/a - c_pM_U\Pi_U(\theta M_U^{-1}B^T\pi/a),
$$
$$
M_H\dot\rho = BF/a,\qquad M_H\dot{(\rho\theta)} = BF_\theta/a,
$$

plus the vertical coupling of the vector-invariant form (−ηw in the u equation, η·ṽ − ∂K/∂z in the
w equation). The pressure pair is energy consistent: $\pi^TBM_U^{-1}\Theta F = F^T\Theta M_U^{-1}B^T\pi$
with the symmetric $\Theta = (\int\theta\,\phi_i\cdot\phi_j)$.

The vertical terms (acoustic, buoyancy, gravity, vertical ρ and ρθ fluxes) are implicit per
column with the kernels of `TRiSKNonhydrostatic`: one tridiagonal system for w per column,
linearized around the Exner pressure of the base state, consistent CG1 mass for w. Time stepping:
Wicker–Skamarock RK3 with a HEVI split, horizontal mass fluxes forward–backward.

**What changes from 2D to 3D.** In shallow water no field is transported with the mass flux. In 3D,
θ is, and θ is broken across the primal faces. The central flux $B\,\Pi_U(\theta F)$ never sees the
jump [θ], and node-scale θ modes grow on the jet (faster with resolution). The upwind trace
(`horizontal_theta=:upwind`), $-\int_e\eta_i|F\cdot n|/2\,(\theta^K-\theta^E)$ on every primal face,
removes that growth on the jet, but not yet on the thermal-wind state. The open problems are listed
in [KITE3D_PLAN.md](https://github.com/OsKnoth/dmplex/blob/main/docs/KITE3D_PLAN.md).

## Results (2026-11-04)

### Upwind θ trace on the primal faces

`KiteNonhydrostatic(...; horizontal_theta=:upwind)` adds the DG upwind correction
`-∫_e η_i |F⋅n|/2 (θ^K - θ^E)` on every primal face to the ρθ flux (`upwind_theta!`, see
[KITE3D_DISCRETIZATION.md](https://github.com/OsKnoth/dmplex/blob/main/docs/KITE3D_DISCRETIZATION.md)). It conserves ρθ, vanishes for constant θ and
dissipates the θ variance (tested). Serial CPU loop for now.

![max |w| on the steady jet](https://raw.githubusercontent.com/OsKnoth/dmplex/main/docs/images/kite3d_jet_growth.png)

**Steady jet** (unperturbed baroclinic wave, 10 stretched layers), max |w|:

| pair, mesh | central | upwind θ |
|---|---|---|
| RT1 × Q2, hexagon 3, 42 h | 0.55 m/s, growing | **0.029 m/s** |
| RT1 × Q2, hexagon 4 (dt 60 s), 6 h / 12 h | 4.1 m/s at 6 h | **0.0025 / 0.004 m/s** |
| Q2 × dual Radau 2, hexagon 3, 42 h | 1.6 m/s | 0.45 m/s, still growing |
| Q1 × dual Radau 1, hexagon 3, 42 h | 0.024 m/s | – |
| Q1 × dual Radau 1, hexagon 4, 12 h | 0.012 m/s | 0.011 m/s |

The growth with resolution is gone for RT1 × Q2: on hexagon 4 the upwind run stays at the TRiSK
level. The node-scale pattern is 20 times weaker but still visible near the pentagons at 50–60°:

![w at 10.6 km after 42 h, central and upwind θ](https://raw.githubusercontent.com/OsKnoth/dmplex/main/docs/images/kite3d_jet_w.png)

**Perturbed baroclinic wave**, 30 layers, hexagon 3 (8322 columns, dt 150 s), Q1 × dual Radau 1,
central θ: minimum p_s 989.2 (day 6), 985.1 (7), 981.4 (8), 978.2 (9), 976.6 hPa (day 10); mass to
2e-16. The wave develops but is far too weak (TRiSK hexagon 5: 921.8 hPa at day 10), as expected for
about 100 km columns of first order. The same pair on hexagon 4 grew from 0.03 to 0.25 m/s between
day 1 and 1.5 (w noise, before the wave), so it is not stable at higher resolution either; the run
was stopped. RT1 × Q2 with upwind θ on hexagon 3 is running.

**Thermal wind** (`thermal_wind`, new steady state in exact gradient-wind balance, 30 layers,
5 days, `examples/thermal_wind.jl`): this is the hardest test so far.

![max |w| and θ′ on the thermal wind](https://raw.githubusercontent.com/OsKnoth/dmplex/main/docs/images/kite3d_thermal_wind.png)

| model | max \|w\| day 1 | day 2 | day 3 | max \|θ′\| |
|---|---|---|---|---|
| TRiSK, hexagon 4 | 2.6e-3 | 1.2e-3 | 8.4e-4 | 0.35 K at day 5, steady |
| kite RT1 × Q2, central | 1.5e-2 | 1.8 | crashes (p < 0) | 470 K at day 2 |
| kite RT1 × Q2, upwind θ | 7.3e-4 | 1.3e-2 | 0.30 | 31 K at day 3.5 |
| kite dual Radau 1 × Q1, central | 2.7e-3 | 8.4e-3 | 9.5e-2 | 94 K at day 5 |

All kite variants grow, the upwind trace only delays it by about a day. θ′ is largest in the
tropics and subtropics (0–45°, where the wind is strongest), through the whole column (27 K at
15 km for dual Radau 1).

**Open problems of the kite model:**

1. The node-scale mode is not removed by the upwind θ trace alone on a flow with strong
   cross-edge wind everywhere. Candidates:
   - the pressure gradient `-c_p Π_U(θ∇π)` still uses the central θ, so the upwind ρθ flux has
     no adjoint in the momentum equation and the energy pair is no longer consistent;
   - ρ is also broken across the primal edges and only the mass flux is single valued;
   - θ in `Π_U(θ F)` is the Q2 interpolation of the nodal θ, with no limiting.
   Next: the upwind θ also in the face part of the pressure gradient (an energy-consistent
   upwind pair), then the same correction for ρ.
2. The upwind term is a CPU loop; GPU kernel and distribution still to do.
3. Coarse columns of first order give a far too weak baroclinic wave; resolution and order must
   go up together, which needs the GPU.
