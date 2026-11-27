# Best-practice fracture parameter files

Curated `--fracture-param-file` configurations for `flow_energy_geomech`, distilled from
the 2026 validation sweeps. Every file here shares the **validated robust
inner block** (decoupled Picard, `closed_cell_policy=sticky`, mech-last preconditioner)
and differs only in the coupling
*method*, the well *control*, and a few case-specific levers.

Full key-by-key documentation of every option is in `../fracture_settings_REFERENCE.md`.

> **Prime rule:** none of these trades fracturing away for stability. Always check
> conduction (`WWIRFRAC/WWIR %`) and fracture area, not just completion — use the harness
> `data/mac_tests_result/analysis/compare_runs.py --bands` (in the workspace, not in this
> repository).

---

## The files

| file | method | control | use it for |
|---|---|---|---|
| `seq_implicit_bhp.json` | SeqMechFrac (implicit_flow) | perf_pressure (BHP) | **general default**: tight flow↔mech↔fracture coupling, highest conduction |
| `seq_implicit_rate.json` | SeqMechFrac | rate_well | rate-controlled wells (the hard case) — adds Anderson CTF acceleration |
| `postsolve.json` | PostSolve | perf_pressure | cheaper per step, fracture solved once after the converged flow+mech step; coupling is *lagged* |
| `seq_implicit_performance.json` | SeqMechFrac | perf_pressure | large / grid-refined runs where the VEM mech solve dominates |

### `seq_implicit_bhp.json` — general sequential-implicit default
The robust base. `method=SeqMechFrac`, `implicit_flow=true`: flow, mechanics and fracture
are iterated each timestep until the coupling converges. Decoupled Picard
(`drop_fluid_mech_linearization=true`), `closed_cell_policy=sticky`, mech-last
preconditioner, gravity on.
**Highest fracture conduction on every validated deck (~85–99 %).**

### `seq_implicit_rate.json` — rate-controlled
Same base, `control.type=rate_well`. Rate control is the documented stressor (the well must
push the per-step growth), so this turns on `wi_vector_acceleration=anderson` — vector
Anderson on the per-cell CTF fixed point, validated to cut inner fracture NL iterations
~65 % and remove non-convergence on the hard coupling case, at equal time. For very stiff
rate growth also pass `--solver-max-time-step-in-days=2..5`.

### `postsolve.json` — post-solve (lagged) coupling
`method=PostSolve`, `implicit_flow=false`, `max_mech_it=2`: the fracture is solved **once
after** the converged flow+mech step (the original scheme). Cheaper per step, no outer
coupling iteration; physically correct when fracture growth per step is small. Coupling is
lagged, so conduction develops more slowly on short timescales and catches up as the
fracture matures.

### `seq_implicit_performance.json` — large / refined runs
General base + top-level `solver.mech_skip_coupling_threshold=1.0` (conservative: skip the
mechanics solve only when the fracture→well coupling change is near zero) + Anderson CTF
acceleration. On grid-refined decks the VEM mechanics solve dominates runtime; the
conservative skip cut mech solves up to ~60 % with the solution preserved to ~1 %.
**Do not raise the threshold on rate-controlled decks** (an aggressive value diverges under
sharp rate-driven pressure drops).

### `seq_implicit_embedded*.json` + `fg_cprw.json` — embedded fracture flow
Fracture cells as auxiliary flow cells (own pressure, or `_coupled`). Serial. Run with
`--matrix-add-well-contributions=false --linear-solver=$DATA/best_practice/fg_cprw.json`:
flexible GMRES around CPR (ILU0 pre/post), pressure stage solved to 1e-6. Plain `cprw`
and wells in the matrix both fail at the first regrid of a propagating seed on model2.
Both files set `embedded_remap_state=true` (carry the cells' state across a regrid;
code default off). Fracture cells are outside CNV; instead each must ask for a local
Newton step (its diagonal block solved against its residual) below `embedded_max_dp`
(bar, default 1), `embedded_max_ds` (0.01) and `embedded_max_dt` (K, 1); a value <= 0
disables that check. Temperature is the one that binds: without it the fracture
temperatures were left unconverged. Their Newton temperature step is limited to
`embedded_max_temp_change` (K, default 20) instead of the global 5 K: 25-45 % fewer
Newton; unlimited overshoots on model2. `rebind_after_growth=true` (opt-in) binds a grown
fracture within the step (confirming non-propagating fracture solve, well rebuilt, flow
re-solved on it): about half the step-size error in fracture area and rate on model2 and
SIMPLE, for 40-55 % more Newton. `embedded_residual_check=true` (CNV against the host
cell's pore volume) is ineffective, ~1e11 too lenient.

---

### `norne_fb_blas.json` + `mech_lines.json` — fast Norne sector settings
`norne_fb_blas.json` is `seq_implicit_fb_robust_v2_test3` (the Norne sector delivery) with
`wi_fracture_pressure=false`, `linsolver.blas_operator=true` and
`preconditioner.mech_solver.type=lapack_inv`. `mech_lines.json` is a `--linear-solver-mech`
file, not a fracture file: `cg` with the `mech_lines` preconditioner (line and plane blocks
around one-sweep BoomerAMG), stop at 7e-6 relative to the load.

Use them with `--threads-per-process=4`. On the 9-year Norne sector run this is 5.2×
faster (8 521 s against 44 187 s). Mechanics is 12.8× faster. The final BHP,
WWIRFRAC/WWIR, fracture area and fracture height match the delivered solver.
`fixed_tests/NORNE_PERFORMANCE_2026-11-14.md` has the numbers.

## Correspondence to the built-in aliases

`--fracture-param-file` accepts these **built-in alias names** (no file needed). All but the two
`_legacy` ones are compiled from the files named here, so alias and file cannot drift; the `_legacy`
ones are in `opm/geomech/BuiltinFractureParams.cpp`:

| alias | method | equivalent file here |
|---|---|---|
| `sequential_implicit` | SeqMechFrac | `seq_record.json` — **the default for SeqMechFrac** |
| `standard` | PostSolve | = `standard_legacy` — **the default for PostSolve** (`postsolve_record` starts fractures late on the box and Reveal decks) |
| `seq_fast` | SeqMechFrac, FB contact | `seq_fast.json` (= `seq_record` without staged keep-C) |
| `postsolve_nocap` | PostSolve, no area cap, pressure-target dt | `postsolve_nocap.json` — cheap long runs on rate-controlled wells; not for BHP control (see below) |
| `seq_record`, `postsolve_record` | | the files of the same name |
| `sequential_implicit_legacy` | SeqMechFrac (implicit_flow) | ≈ `seq_implicit_bhp.json`; what `sequential_implicit` gave before 2026-11-25 |
| `standard_legacy` | PostSolve | the compiled-in legacy set (growth cap `area_change_fac` 3, `dt_limit` 0.1); not `postsolve.json`, which has 1.2 and 10 |

Run flags that belong to them: `seq_fast` with `--linear-solver-mech=mech_lines.json
--solver-max-time-step-in-days=5 --save-step=last`; `postsolve_nocap` with
`--solver-max-time-step-in-days=30`. Put `WSEED` width in item 10 (3e-4).
`postsolve_nocap` has no per-solve area cap: at a fixed BHP, K1 grows with fracture length, so the first
fracture solve can run to the model edge. Use `seq_fast` for BHP-controlled injectors.

## Presets of record (2026-11-25)

Compiled in as the alias `sequential_implicit` (`seq_record`) and as `postsolve_record`. `standard` is the legacy PostSolve set (2026-11-27).

| file | = | note |
|---|---|---|
| `seq_record.json` | `seq_fast` + `drop_fluid_mech_linearization=false`, `keep_coupling_after_stable_iters=3` | keeps the coupling block once the contact set is stable; same physics as `seq_fast` on the 7 test decks |
| `postsolve_record.json` | `postsolve.json` + fracture-solve `max_iter` 400 | no keep-C: in PostSolve it changes the open area |

Run flags as for `seq_fast` / `postsolve.json`.

So for the two main schemes you can skip the file entirely and pass the alias. The files in
this directory are the place to start when you need to change control (rate), turn on a
case-specific lever (performance), or pin settings for reproducibility.

The committed regression decks use the frozen reference configs in the parent directory
(`fracture_simple_bhp_seq_final.json`, `fracture_simple_bhp_seq_legacy_full.json`,
`fracture_simple_rate_seq_full.json`, aliases `sequential_implicit_legacy`, `standard_legacy`) — do **not** edit those;
edit copies here instead.

---

## Example commands

Paths below are relative to the superbuild directory. The mech linear
solver JSON lives in `opm-flowgeomechanics/data/`. `params_seq.ini` / `params.ini` here are
`data/myparamsfrac_seq.ini` / `myparamsfrac.ini` (which the REGTESTs use unchanged) with
`LinearSolver=cprw` and `MatrixAddWellContributions=false`: with wells in the matrix each
fracture connection joins a dense well clique, and CPR setup grows with the fracture.

```bash
BIN=builds/release/opm-flowgeomechanics/bin/flow_energy_geomech
DATA=opm-flowgeomechanics/data
BP=$DATA/best_practice

# --- General sequential-implicit (BHP), explicit file ---
$BIN --parameter-file=$BP/params_seq.ini \
     $DATA/SIMPLE_MECH_NX_11_NY_11_NZ_25_FRAC_SEQ.DATA \
     --fracture-param-file=$BP/seq_implicit_bhp.json \
     --linear-solver-mech=$DATA/amgmechsolverhypre_geosxcpu_new_nv.json \
     --enable-write-all-solutions=true --output-dir=/tmp/run_seq_bhp

# --- The SeqMechFrac default via the built-in alias (no file) ---
$BIN --parameter-file=$BP/params_seq.ini \
     $DATA/SIMPLE_MECH_NX_11_NY_11_NZ_25_FRAC_SEQ.DATA \
     --fracture-param-file=sequential_implicit \
     --linear-solver-mech=$BP/mech_lines.json --solver-max-time-step-in-days=5 \
     --output-dir=/tmp/run_seq_alias

# --- Rate-controlled well (the hard case) + small max step ---
$BIN --parameter-file=$BP/params_seq.ini \
     $DATA/SIMPLE_MECH_NX_11_NY_11_NZ_25_FRAC_SEQ.DATA \
     --fracture-param-file=$BP/seq_implicit_rate.json \
     --linear-solver-mech=$DATA/amgmechsolverhypre_geosxcpu_new_nv.json \
     --solver-max-time-step-in-days=2 --output-dir=/tmp/run_seq_rate

# --- Post-solve (cheaper, lagged) ---
$BIN --parameter-file=$BP/params.ini \
     $DATA/SIMPLE_MECH_NX_11_NY_11_NZ_25_FRAC.DATA \
     --fracture-param-file=$BP/postsolve.json \
     --linear-solver-mech=$DATA/amgmechsolverhypre_geosxcpu_new_nv.json \
     --output-dir=/tmp/run_post
#   or the PostSolve default:  --fracture-param-file=standard

# --- Large / grid-refined run (mech-skip + Anderson) ---
$BIN --parameter-file=$BP/params_seq.ini \
     data/test_oss/refine/CASE_REFINE_nx_31_ny_31_nz_25.DATA \
     --fracture-param-file=$BP/seq_implicit_performance.json \
     --linear-solver-mech=$DATA/amgmechsolverhypre_geosxcpu_new_nv.json \
     --output-dir=/tmp/run_perf

# --- MPI: same options, just launch under mpirun ---
mpirun -np 2 $BIN --parameter-file=$BP/params_seq.ini \
     $DATA/SIMPLE_MECH_NX_11_NY_11_NZ_25_FRAC_SEQ.DATA \
     --fracture-param-file=$BP/seq_implicit_bhp.json \
     --linear-solver-mech=$DATA/amgmechsolverhypre_geosxcpu_new_nv.json \
     --threads-per-process=1 --output-dir=/tmp/run_mpi
```

### Always verify conduction afterwards
```bash
# per-run table incl. WWIRFRAC% and fracture area/volume
python3 data/mac_tests_result/analysis/compare_runs.py <output-dir-parent> \
        --bands data/mac_tests_result/analysis/acceptance_bands.json
# or, for a single fracture VTU:
python3 data/test_oss/refine/frac_area.py /tmp/run_seq_bhp/*nr-*.vtu
```

## Verified validation cases (fast, SIMPLE-based, strong well–fracture coupling)
- **Pressure-driven:** `data/test_oss/refine/CASE_PRESS_FRAC_nx_21_ny_21_nz_25.DATA`
  (isothermal, BHP 420 > closure; ~56 s; ~98 % conduction).
- **Temperature-driven:** `data/test_oss/refine/CASE_REFINE_nx_21_ny_21_nz_25.DATA`
  (cold 15 °C injection into 90 °C reservoir, BHP below closure → thermal-stress opening).

---

## How these were verified (reproducible)

Both decks live in the workspace's `data/test_oss/refine/` (not in this repository) and use that directory's
`myparamsfrac_seq.ini` (adaptive time-stepping on). The fracture config used for
verification is the general default, `seq_implicit_bhp.json` (identical to the parent
`fracture_simple_bhp_seq_final.json`). Run **from `data/test_oss/refine/`**:

```bash
ROOT=~/opm-geomech   # the superbuild directory
BIN=$ROOT/builds/release/opm-flowgeomechanics/bin/flow_energy_geomech
BP=$ROOT/opm-flowgeomechanics/data/best_practice
MECH=$ROOT/opm-flowgeomechanics/data/amgmechsolverhypre_geosxcpu_new_nv.json
cd $ROOT/data/test_oss/refine

# (A) PRESSURE-driven case
$BIN --parameter-file=myparamsfrac_seq.ini CASE_PRESS_FRAC_nx_21_ny_21_nz_25.DATA \
     --fracture-param-file=$BP/seq_implicit_bhp.json \
     --linear-solver-mech=$MECH \
     --enable-write-all-solutions=true --threads-per-process=2 \
     --output-dir=/tmp/press_frac

# (B) TEMPERATURE-driven case (same command, other deck)
$BIN --parameter-file=myparamsfrac_seq.ini CASE_REFINE_nx_21_ny_21_nz_25.DATA \
     --fracture-param-file=$BP/seq_implicit_bhp.json \
     --linear-solver-mech=$MECH \
     --enable-write-all-solutions=true --threads-per-process=2 \
     --output-dir=/tmp/temp_frac
```

`--enable-write-all-solutions=true` is **required** for the geometry check — it writes the
per-step fracture `*.vtu` that `frac_area.py` reads.

Then three checks per run (the same ones the harness automates):

```bash
SUM=$ROOT/builds/release/opm-common/bin/summary

# 1) fracture growth: total_area (grid extent) must NOT stay at the ~299 m^2 seed
python3 frac_area.py /tmp/press_frac/*nr-*.vtu | tail -1
#   -> total_area=567559 m^2  open_area=0.0 m^2  volume=0.0
#   NB: on the PRESSURE case the final snapshot reports open_area~0 even though
#   97.8% of injection routes through the fracture -- the "all cells closed but
#   conducting" contact state (open/close vs conduction inconsistency). So judge
#   GROWTH by total_area, and CONDUCTION by WWIRFRAC (check 2), not by open_area.
#   On the TEMPERATURE case open_area is large (~2.68e4 m^2).

# 2) conduction  frac% = WWIRFRAC/WWIR  (must stay high on a fracture-dominated case)
P=$(ls /tmp/press_frac/*.SMSPEC); P=${P%.SMSPEC}
for v in WBHP:B-3H WWIR:B-3H WWIRFRAC:B-3H; do
  echo "$v = $($SUM $P $v 2>/dev/null | awk 'NF' | tail -1)"
done
#   WBHP=420 (BHP-limited), WWIR=11483, WWIRFRAC=11233  -> frac% = 97.8 %

# 3) no non-convergence
grep -c "did not converge" /tmp/press_frac/../press_frac.log   # or the tee'd run log; expect 0
```

What "verified" means for these cases, and the **option each check exercises**:

| check | tool | option it pins down |
|---|---|---|
| completes, 0 timestep cuts / `did not converge` | run log `grep` | the inner solver block (Picard, sticky, mech-last) is stable |
| fracture **grows** (`total_area` ≫ seed ~299 m²) | `frac_area.py` last VTU | the contact settings do **not** suppress opening |
| **conduction** `WWIRFRAC/WWIR` high | `summary` CLI | `addconnections=true` + control type actually route flow through the fracture |
| pass/fail vs known-good | `compare_runs.py --bands` | the whole config, scored against `acceptance_bands.json` |

**Measured baselines** with `seq_implicit_bhp.json` (= what the bands encode):
- pressure case: area ≈ 5.68e5 m², frac% ≈ 97.8 %, 0 non-convergence, ~56 s.
- temperature case (CASE_REFINE L21): area ≈ 2.93e4 m², open ≈ 2.68e4 m², frac% ≈ 99.8 %, 0 non-convergence.

**Option sensitivity worth knowing (pressure case):** the drive is the injector BHP limit
relative to the closure stress (~334 bar + poroelastic back-stress). It is a sharp
threshold on this uniform-stress deck — `BHP 380` produces *no* opening (area stays at the
299 m² seed), `BHP 420` opens the whole domain. So when adapting this case, the BHP limit
(in `WCONINJE`) is the knob that turns fracturing on/off, not the fracture JSON. The
temperature case instead keeps `WCONINJE` BHP *below* closure and drives opening purely by
the injected/reservoir temperature contrast (`WTEMP` 15 °C vs 90 °C) — so there the
`WTEMP` value is the drive.

Single-config pass/fail against the recorded baselines:

```bash
# point compare_runs.py at a directory of <case>/output/*.SMSPEC runs, e.g. a sweep dir,
# or use frac_area.py + summary directly as above for one-off runs.
python3 $ROOT/data/mac_tests_result/analysis/compare_runs.py <run-dir> \
        --bands $ROOT/data/mac_tests_result/analysis/acceptance_bands.json
# FAILS if any case aborts, frac% drops below its floor, or (refine/pressure cases)
# fracture area collapses -- i.e. it catches a config that gained stability by not fracturing.
```


## Retired sticky presets (2026-11-26)

Use the presets of record (`sequential_implicit`, `standard`). Sticky contact with
`close_force_tolerance=1e6` leaves open cells at zero width that cannot close: most fracture
solves run to `max_iter`, and on a field sector the fracture never opened.

- `legacy/seq_implicit_reveal.json`, `legacy/seq_implicit_robust.json` — moved, unchanged.
- `seq_implicit_ratewell.json` — **legacy**, kept in place unchanged because the
  `BANDTEST_geomech_best_practice_ratewell` and `PartitionStop` tests run it by path.
- `seq_implicit_embedded*.json` — still in use (no record for embedded fractures), now with
  `close_force_tolerance=0`.

## Status of the configs (2026-08-25, partly superseded above)

- `seq_implicit_ratewell.json` — was the recommended uniform setting (rate-
  controlled injectors). **`seq_implicit_fb.json`** — the Fischer-Burmeister
  alternative (same scope; zero contact chatter, see
  fracture_settings_REFERENCE.md and the coworker note TESTING_BEST_SETTINGS).
- `legacy/seq_implicit_reveal.json` — the perf_pressure near-Reveal setting (needs the
  1 mm deck floor).
- `seq_implicit_growth.json` / `legacy/seq_implicit_robust.json` — historical
  intermediate states of the ratewell setting (growth loop only; growth loop
  + switch + hysteresis). `seq_implicit_growth_cake.json`
  (accept-unconverged fallback) has been removed — its mechanism was replaced by
  the upstream --solver-min-time-step/--solver-continue-on-convergence-failure
  flags.
