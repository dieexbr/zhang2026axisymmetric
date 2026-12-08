# Triple deck against Navier–Stokes (section 4 of the paper)

Data and scripts to reproduce the comparison of section 4 of *Wall temperature effects on hypersonic flow over
axisymmetric corners* (revision 2): figures 10–12, table 2 and every number quoted in sections 4.2–4.4.

Free stream (Dong & Zhao 2021, *J. Fluid Mech.* 913, A22): M∞ = 5.92, T∞ = 48.69 K, Re_L = 6.04×10⁷ at the corner
station (L* = 100 mm), γ = 1.4, Pr = 0.72, μ ∝ Tⁿ with n = 0.76 (theory and simulations alike).

## Contents

| path | what |
|---|---|
| `data/case_matrix.csv` | the 34 cases of table 2 and their references: α, α* (deg; column `theta_deg`), r* (mm), T_w (K), S, S𝓛, g_w, triple-deck length `td_unit_mm`, δ99, grid. Column `R` is r*/(triple-deck length); the scaled radius of the paper (eq. 2.27) is **R = β·R_col**, β = (M∞² − 1)^½ ≈ 5.84 |
| `data/ns/<case>/` | Navier–Stokes (Haar-wavelet histopolation solver, phase S, steady): `<case>_S_wall_final.txt` (columns: x [mm], \|p̂\|, phase, p_mean [ρ∞U∞²], Cf_mean, q_w, …), the input deck `<case>_S.in`, `steady_check.txt` and `RESULT` (steadiness verdict). 21 corner cases (`hre_comp_*`, `hre_exp_*`) and 13 references without a corner (`hre_ref_*`, same radius and wall) |
| `data/td/<case>/` | triple deck: `input.inp` (α, scaled radius `radius` = β·r*/length, S𝓛, grid) and `results_surf.dat` (x, τ_w, p in triple-deck variables); the 21 cases matching the simulations and three triple-deck-only runs at fixed R = 11.68 (`td_a3_R11p68_SL*`, section 3.2) |
| `scripts/fig_td_ns.py` | `summary.csv` (pressure extrema, separation and reattachment points, NS/TD ratios) from `data/`; also the loader used by the panel script |
| `scripts/fig_td_ns_panels.py` | the subfigures of figures 10–12 of the paper, one PDF per panel (`figures/panels/`) |
| `scripts/section2_parameters.py` | table 1 and the parameters of section 2 (Re_L from Dong & Zhao's R = 131 820, Re₀, χ, S, S𝓛, the triple-deck length, the R estimates); needs `tools/` and `numbers_cache.json` (Keller-box constants; `--fresh` recomputes them, ~8 min) |
| `scripts/make_cases_hre.py` | generator of the Navier–Stokes decks and triple-deck inputs (needs `tools/similarity.py` as first argument) |
| `figures/` | `summary.csv` (from `fig_td_ns.py`) and `panels/` (the 14 PDFs of figures 10–12, from `fig_td_ns_panels.py`) |

`hre_comp_a3_planar_Tad` and its reference `hre_ref_planar_Tad` were computed on the finer wall-normal grid
(first cell δ99/250); all other cases on the grid with twelve cells across the lower deck (paper, section 4.1).
`hre_comp_a3_r2p90mm_T1` reached a plateau (wall change 2.4×10⁻³ in pressure, 2.5×10⁻² in skin friction between
passes, separation points fixed to 0.01 mm) rather than the 10⁻³ / 10⁻² criterion.

## Reproduce

    cd scripts
    python3 fig_td_ns.py ../data ../figures_new          # summary.csv (numpy)
    python3 fig_td_ns_panels.py ../data ../panels_new    # the subfigures of figures 10–12
    python3 section2_parameters.py                       # table 1 and section 2 (numpy, scipy)
    python3 make_cases_hre.py tools/similarity.py ../decks_new   # regenerate the decks and TD inputs

`fig_td_ns.py` reproduces `figures/summary.csv` exactly. `make_cases_hre.py` regenerates every deck in `data/` except the two
planar ones (fine grid, see above). Conversions used (paper, eqs. 2.26, 2.27, 2.37e):

    x_TD = (x − 100 mm) / td_unit_mm
    triple deck:     p/p∞ − 1 = γ λ^½ M∞ Re₀^(−1/4) p_TD = 0.1319 p_TD,     τ_w/τ_w0 = τ_TD
    Navier–Stokes:   Δp/p∞ = (p − p_ref) γ M∞²,   τ_w/τ_w0 = Cf / Cf_ref    (ref: the hre_ref case of the same radius and wall)

λ = 0.72164, δ₀ = 0.25078, 𝓛 = −0.16308 (Keller box, n = 0.76, Pr = 0.72), Re₀ = Re_L h∞ⁿ = 8.12×10⁶.
