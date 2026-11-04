Three horizontal discretizations of the dry compressible Euler equations on the same vertical
grid, the same implicit column solver and the same test cases (`src/Nonhydrostatic/`):

| dycore | grid | time stepping | status | GPU (A100) |
|---|---|---|---|---|
| [ICON](#icon) (`ICONNonhydrostatic`) | triangular C grid | predictor–corrector of ICON | baroclinic wave to R2B6, p_s 917.3 hPa at day 10 | 18.8 ms per step on R2B6 |
| [TRiSK](#trisk) (`TRiSKNonhydrostatic`), ICON-IAP and MPAS forms | hexagonal C grid | Wicker–Skamarock RK3, HEVI | baroclinic wave to hexagon 7, p_s 931.4 hPa at day 10 | 24.5 ms per step on hexagon 7 |
| [Kite](#kite) (`KiteNonhydrostatic`) | kite finite elements | Wicker–Skamarock RK3, HEVI | in progress: node-scale θ′ instability | not yet |

`Columns.jl` holds the shared parts: physical constants, the kernel launcher with blocks of
32 points × 8 levels, θ at the interfaces, the vertical mass of w and the tridiagonal column solve.
Test cases: `baroclinic_wave`, `thermal_wind` (`BaroclinicWave.jl`).


## <a id="icon"></a>ICON dycore: triangular C grid, predictor–corrector (`ICONNonhydrostatic`)

Source: [src/Nonhydrostatic/ICON/](https://github.com/OsKnoth/dmplex/tree/main/src/Nonhydrostatic/ICON/). Shared with the other
dycores: the vertical grid, the column solver and the test cases (`src/Nonhydrostatic/`).

### Discretization

Dry compressible Euler equations, shallow atmosphere, flat ground, on the extruded triangular C grid
of ICON (Zängl et al. 2015): `vn` at the edges × layers, `w` at the cells (circumcentres) ×
interfaces, `ρ`, `ρθ` at the cells × layers.

**Velocity tendencies** (`mo_velocity_advection`), per layer with the operators of
`ICONShallowWater`:

- tangential velocity `vt` by vector RBF (4 edges), kinetic energy `K_e = (vn² + vt²)/2`, cell
  kinetic energy with the bilinear weights `e_bln_c_s`;
- `∂vn/∂t = (f + ζ_e) vt − [K_e(a₁ − a₂) + a₂K_r − a₁K_l] − w_e ∂vn/∂z`, the kinetic-energy gradient
  of ICON (`coeff_gradekin`), ζ_e the mean of the two vertex vorticities, `vn` at the interfaces by
  `wgtfac_e`;
- `∂w/∂t = −Σ_e b_{i,e}(vn ∂w/∂n + vt ∂w/∂t)_e − w ∂w/∂z`, `w` at the vertices by area weights.

**Fast waves** (`solve_nh`):

- horizontal pressure gradient `−c_p θ_e ∂π/∂n`;
- mass flux `ρ_e vn` and `ρθ` flux `ρ_e θ_e vn`, with `ρ_e`, `θ_e` from Miura's second-order upwind
  reconstruction (upwind cell plus its Green–Gauss gradient at the backtrajectory point
  `x_e − (Δt/2)(vn n + vt t)`);
- vertically implicit per column (off-centring 0.65 = 0.5 + `vwind_offctr`), centred θ and ρ at the
  interfaces, linearized Exner pressure: the column solver shared with TRiSK.

**Time stepping** (`step!`), the two-time-level predictor–corrector of ICON:

1. *Predictor:* velocity tendencies at n; pressure gradient of the Exner pressure extrapolated in
   time, `π^n + exner_expol (π^n − π^{n−1})` (`exner_expol = 1/3`); `ρ_e`, `θ_e` at n;
   `vn* = vn^n + Δt (T^n − c_p θ_e ∂π/∂n)`; fluxes of `vn*` and the column solve give `w*, ρ*, ρθ*`.
2. *Corrector:* velocity tendencies at the predictor state, weighted 0.25 / 0.75
   (`veladv_offctr = 0.25`); the same pressure gradient and `ρ_e`, `θ_e`;
   `vn^{n+1} = vn^n + Δt (0.25 T^n + 0.75 T* − c_p θ_e ∂π/∂n)` plus the fourth-order divergence
   damping of `vn*`, `−divdamp_fac Ā² ∇(∇⋅∇(∇⋅vn*))` (`divdamp_fac = 0.0025`); fluxes of `vn^{n+1}`
   and a second column solve with the weighted w tendency.

**Diffusion:** fourth-order `−ν₄ L(L(vn))` with the C-grid vector Laplacian, in place of ICON's
`mo_nh_diffusion`. The example scales it like ICON's coefficient (∝ A²/Δt ∝ Δx³):
ν₄ = 5e14 m⁴/s · (Δx / 79 km)³. Without it the baroclinic wave blows up after days 3–7, as ICON does
without horizontal diffusion.

**Differences to ICON:** ρθ is prognostic and π follows from the equation of state (ICON carries
`exner` and `θ_v` and updates `exner` with the linearized equation); no reference state (with flat
ground its horizontal gradient vanishes); no dynamics substeps, tracers or physics; the 2D
divergence in the divergence damping; serial.

### Results

Rest state at rest (w ~ 1e-14), steady jet and thermal wind steady (triangles 4: max |w| 1.7e-3 and
8e-4 m/s over 2 and 3 days), mass to round-off (tested). Time step about ICON's dynamics substep:
150 s on R2B4, 75 s on R2B5, 37.5 s on R2B6 (300 s on R2B4 is unstable).

Baroclinic wave (Ullrich et al. 2014), 30 layers, minimum surface pressure (hPa), with the
fourth-order diffusion:

| Day | 6 | 7 | 8 | 9 | 10 |
|---|---|---|---|---|---|
| R2B5 (triangles 6, 81920 cells, ≈ 79 km), dt 75 s | 992.63 | 981.41 | 961.49 | 939.03 | 918.16 |
| R2B6 (triangles 7, 327680 cells, ≈ 39 km), dt 37.5 s | 991.88 | 979.15 | 958.49 | 937.32 | 917.30 |

Without diffusion, R2B4 (dt 150 s) reaches 993.4 hPa at day 6 and blows up at day 7.

### Time per step on one A100 (30 layers)

| mesh | cells | edges | dt | time per step | 10 days |
|---|---|---|---|---|---|
| R2B5 | 81920 | 122880 | 75 s | 5.2 ms | 60 s |
| R2B6 | 327680 | 491520 | 37.5 s | 18.8 ms | 433 s |

For comparison, TRiSK in the same job: hexagon 6 (40962 cells, 122880 edges, dt 300 s) 7.4 ms
per step and 21 s for 10 days; hexagon 7 (163842 cells, dt 150 s) 24.5 ms and 141 s. Per step,
ICON with the same number of edges is faster (two velocity-tendency evaluations but no RK stages);
per simulated day it is slower because its time step is four times smaller.

### Run

```sh
julia --project examples/baroclinic_wave.jl 5 10 150 30 --icon
sbatch --account=bb1143 examples/gpu/dycores.sbatch      # ICON and TRiSK on one A100
julia --project examples/thermal_wind.jl icon 4 5 300
```


## <a id="trisk"></a>TRiSK dycore: hexagonal C grid, ICON-IAP and MPAS forms (`TRiSKNonhydrostatic`)

Source: [src/Nonhydrostatic/TRiSK/](https://github.com/OsKnoth/dmplex/tree/main/src/Nonhydrostatic/TRiSK/). Shared with the other
dycores: the vertical grid, the column solver and the test cases (`src/Nonhydrostatic/`).

### Discretization

Dry compressible Euler equations, shallow atmosphere, flat ground, on the extruded C grid of a
Voronoi (hexagon–pentagon) mesh. Lorenz staggering: `vn` at the edges × layers, `w` at the cells ×
interfaces, `ρ`, `ρθ` at the cells × layers (Gassmann 2013).

- **Horizontal, per layer:** the TRiSK operators (Thuburn et al. 2009, Ringler et al. 2010) with ρ
  in place of the height: PV flux `Σ w_{e,e'} l_{e'} ρ_{e'} vn_{e'} q_{e,e'} / d_e`, cell kinetic
  energy, divergence and gradient. The energy exchange between kinetic and potential energy is
  exact.
- **Momentum advection:** 3D vector-invariant (`ω × u` and `∇K` with `K = K_h + K_w`), vertical
  coupling by the mass fluxes as in ICON-IAP.
- **Vertical:** implicit per column (tridiagonal for w, linearized Exner pressure), θ at the
  interfaces third-order upwind after a Crank–Nicolson vertical advection (ICON-IAP
  `ltheta_up_vert`).
- **Time stepping:** Wicker–Skamarock RK3 with a HEVI split, horizontal mass fluxes forward–backward.
- **Diffusion:** Smagorinsky (ICON-IAP `diff_diss_hori`, with heating), optional hyperdiffusion.

### ICON-IAP and MPAS forms

The two forms are options of the same model, not separate dycores:

| option | ICON-IAP (default) | MPAS-like |
|---|---|---|
| `pv_flux` | `:iap`, rhombus PV of one edge (`i_cori_method = 4`) | `:trisk`, `(q_e + q_{e'})/2` |
| `trisk_weights` | `:iap`, kite fractions of planar triangles | `:exact`, exact spherical kites |
| `kinetic_energy` | `:cell` | `:mixed` (3/8 cell + 5/8 vertex, Skamarock et al. 2012) |

Only the horizontal operators correspond to MPAS. MPAS-A itself uses a split-explicit acoustic
step, APVM and terrain-following coordinates; here all forms use the same HEVI RK3 step.

### Results

Baroclinic wave (Ullrich et al. 2014), 30 layers, minimum surface pressure (hPa):

| Day | 6 | 7 | 8 | 9 | 10 |
|---|---|---|---|---|---|
| hexagon 5, dt 300 s | 992.6 | 983.5 | 968.4 | 946.9 | 921.8 |
| hexagon 6, dt 300 s | 991.66 | 982.25 | 963.13 | 940.43 | 925.06 |
| hexagon 7, dt 150 s | 990.2 | 975.8 | 957.5 | 949.5 | 931.4 |

The GPU and CPU runs of hexagon 6 agree; mass is conserved to 4e-16.

Thermal wind (`thermal_wind`, steady), hexagon 4, dt 300 s, 5 days: max |w| 6.7e-4 m/s,
max |θ′| 0.35 K, max |Δp_s| 0.35 hPa.

### Time per step on one A100 (30 layers)

| Version | hexagon 6 (40962 cells) | hexagon 7 (163842 cells) |
|---|---|---|
| original | 19.1 ms | 99.5 ms |
| ρ_e and ρ_e·vn once per stage | 13.6 ms | 59.8 ms |
| plus Hilbert ordering | 12.5 ms | 49.2 ms |
| plus Exner pressure of the base state once per step, edge-first Int32 TRiSK tables, blocks of 32 points × 8 levels | 9.1 ms | 27.3 ms |
| plus the pentadiagonal θ solve with rows built on the fly | 7.7 ms | 25.1 ms |

On hexagon 7, `vertical_solve` takes 5.1 ms, `vn_tendency` 4.5 ms and `theta_interface` 2.3 ms.

### Run

```sh
julia --project examples/baroclinic_wave.jl 5 10 300 30
sbatch --account=bb1143 examples/gpu/dycores.sbatch      # ICON and TRiSK on one A100
julia --project examples/thermal_wind.jl trisk 4 5 300
```


## <a id="kite"></a>Kite dycore: compatible finite elements (`KiteNonhydrostatic`)

Source: [src/Nonhydrostatic/Kite/](https://github.com/OsKnoth/dmplex/tree/main/src/Nonhydrostatic/Kite/). Discretization:
[KITE_FEM.md](https://github.com/OsKnoth/dmplex/blob/main/docs/KITE_FEM.md) (short), [KITE3D_DISCRETIZATION.md](https://github.com/OsKnoth/dmplex/blob/main/docs/KITE3D_DISCRETIZATION.md)
(complete); status and the record of the tests: [KITE3D_PLAN.md](https://github.com/OsKnoth/dmplex/blob/main/docs/KITE3D_PLAN.md).

### Discretization

A direct product of the 2D kite spaces of `NonlinearKiteShallowWater` with the layers: ρ and ρθ in
`KiteRadau(2)` ⊗ DG0 (37 columns per hexagon), w in `KiteRadau(2)` ⊗ CG1, u_h in `KiteBrokenRT(1)`
⊗ DG0 (or the dual Radau pair of Wess et al.). Per layer the horizontal terms are those of the
energy-conserving kite shallow-water model with ρ in place of h; the vertical terms use the column
solver of the TRiSK dycore, one column per Radau node. Wicker–Skamarock RK3, HEVI.

### Status

| test | result |
|---|---|
| rest state, mass, energy exchange of the horizontal terms, adjoint vertical coupling | exact to round-off (tested) |
| steady jet, RT1 × Q2 with upwind θ on the primal faces | bounded, at the TRiSK level also on hexagon 4 |
| steady jet, central θ | node-scale θ mode, growing faster with resolution |
| perturbed baroclinic wave, hexagon 3, Q1 × dual Radau 1 | p_s 976.6 hPa at day 10 (too weak at 100 km) |
| thermal wind | **all variants grow** (upwind θ delays it by about a day) |

![max |w| on the steady jet](https://raw.githubusercontent.com/OsKnoth/dmplex/main/docs/images/kite3d_jet_growth.png)

![max |w| and θ′ on the thermal wind](https://raw.githubusercontent.com/OsKnoth/dmplex/main/docs/images/kite3d_thermal_wind.png)

**Open:** the node-scale mode on flows with strong cross-edge wind (see the plan): the upwind θ
also in the pressure gradient, the same for ρ. The model is serial and runs on the CPU only (the
upwind θ term is a CPU loop), so there is **no GPU timing yet**.

### Run

```sh
julia --project examples/thermal_wind.jl kite 3 5 150 rt upwind
```
