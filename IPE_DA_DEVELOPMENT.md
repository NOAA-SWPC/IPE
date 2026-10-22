# IPE development toward ionospheric data assimilation

This branch (`dom-ipe-da`) starts from NOAA-SWPC IPE `develop`. Its immediate
purpose is to make standalone, multi-rank IPE runs reproducible and affordable
enough to support repeated data-assimilation (DA) experiments. It is not yet
an assimilation implementation. The code changes below are deliberately
separated into correctness fixes, optional measurement, and an optional
bitwise-preserving speedup.

## Scope for upstream review

The correctness fixes are already isolated in `81f3fa2`. Review that commit
first, or cherry-pick it alone for a fixes-only merge. It changes four source
files (23 insertions, 28 deletions): MPI velocity halo selection, the wrapped
old-state index, periodic electric-potential interpolation, fixed-length input
string construction, and explicit preservation of cached production arrays.
It does not change chemistry, convergence criteria, solver iteration limits,
the field-line grid, or the physical timestep.

The later source commits are separate and optional:

| Commits | Purpose | Default |
|---|---|---|
| `39de950`, `59b8236` | Wall-clock timing only | Off |
| `16ffc0d` | Reuse the same photoelectron backscatter coefficient | Off |

The timers and backscatter optimization can be reviewed independently of the
correctness fixes. The documented bitwise-equivalence result concerns the
backscatter option, not arbitrary MPI rank counts. MPI validation compared
the tested one- and four-rank configurations; it is not a general claim of
rank-independent bitwise results under every condition.

The much larger local solver investigation is deliberately **not committed**
on this branch: tube tracing and binary replay capture, altered stopping
rules, line searches, Jacobian alternatives, residual guards, chemistry or
minor-species switches, stable-integral experiments, and additional array-clear
optimizations. Local DA prototypes, campaign runners, and progress reports are
also excluded. None is a prerequisite for reviewing or merging `81f3fa2`.
Any future numerical or physical solver change needs a separate review and
validation; fewer warnings alone are not grounds for adoption.

## Committed changes

### `81f3fa2` - standalone initialization and MPI boundaries

- Broadcast fixed-length input strings using a common 200-character element
  length. Without this, differently sized strings in the array constructor
  could prevent a clean standalone multi-rank initialization.
- Locate electric-potential source longitudes on a periodic circle, independent
  of an MPI rank's local domain. The previous seam weighting could select the
  wrong interval or extrapolate across the periodic boundary.
- Correct the wrapped old-state longitude index (`mp - NMP`, not
  `mp - NMP + 1`) and send the actual high-longitude *slice* of ion velocity
  to the neighboring rank. The old velocity expression selected a range
  through `mp_high`, not the boundary slice.
- Explicitly preserve the photoelectron production-rate arrays associated
  with the saved solar-flux value. This removes an implicit compiler-storage
  assumption from the standalone build.

Together, these changes address a four-rank instability near an MPI
partition. A corrected four-rank 180-second replay of the troublesome
09:00-12:00 UT interval stayed finite and closely matched the one-rank
reference; a subsequent four-rank 24-hour run completed without NaNs or
the earlier convection failure. They do not establish scientific skill.

### `39de950` and `59b8236` - optional wall-clock timers

`IPE_STAGE_TIMING=1` separates forcing, neutral-atmosphere, electrodynamics,
and plasma update wall times. `IPE_PLASMA_TIMING=1` further separates plasma
step testing, halo/buffer work, cross-field transport, auroral input, FLIP,
and field-line integrals. Both are off by default. Timings on a four-rank
09:00-10:00 UT restart put roughly 97% of update time in plasma; FLIP was
about 806 of 888 plasma seconds on the slowest rank. This measurement directs
optimization toward work along magnetic field lines, rather than assuming
that more MPI ranks or electric-field interpolation will help most.

### `16ffc0d` - optional photoelectron backscatter reuse

`IPE_PE_BACKSCAT_CACHE=1` computes an energy-dependent backscatter
coefficient once per photoelectron energy bin and reuses it for the
same-bin cascade calculations. It is off by default. In the March 17, 2013
four-rank, 180-second-step test, all eight three-hour HDF5 states were
byte-for-byte identical with the option off, while total wall time fell from
20,481 to 18,621 seconds (9.1%). This is a performance change, not a change
to the modeled plasma.

## Current limitations and validation policy

The successful full-day run still logged 937 O+/H+ minimum-substep
convergence warnings. The solver restores the previous densities for an
affected field line, so a finite output file is not proof that those cells
were updated accurately. Work on the cause and candidate remedies is in
progress locally and is **not** part of the committed branch. Likewise,
additional photoelectron/tridiagonal optimizations under test are not
committed or claimed as validated here.

Before promoting an algorithmic change, compare identical restart, forcing,
time step, rank count, and output epochs. Check warnings, active-cell
finiteness and positivity, memory/swap, wall time, and field-by-field state
differences. Exact algebraic work elimination should reproduce output
bit-for-bit; a physically different solver requires broader science tests.
The current four-rank run approaches a 12 GiB memory guard on a 16 GiB
machine, so rank scaling needs a memory plan.

## Why this matters for DA

The long-term goal is an ensemble DA system that uses IPE's native
magnetic-flux-tube state and forecast dynamics. We expect to map modeled
electron density from that state to observation paths, rather than repeatedly
interpolating a complete state to a geographic grid for analysis and back.
Ground GNSS slant TEC, radio-occultation slant TEC, ionosonde peak estimates,
and eventually suitable in-situ density data can constrain different parts
of the state. An observation error model must account for shared receiver
biases and correlations within an occultation arc.

An ensemble would consist of several physically plausible IPE forecasts,
for example with perturbed electric fields, solar/EUV forcing, neutral
conditions, and uncertain initial states. Their spread supplies
flow-dependent spatial and vertical covariances. DA would update the
ensemble using the observations; it would not simply pick the single
closest member. A localized ensemble filter or hybrid ensemble/variational
method is a candidate, not a chosen implementation. IPE can keep its
three-minute physics step while observations are analyzed at a tested
multiple of that cadence. Late-arriving occultations may require a bounded
fixed-lag analysis, with an explicit policy for immutable near-real-time
products.

Near-term prerequisites are: characterize the remaining convergence
warnings; prove multi-rank repeatability across more conditions; reduce
cost and memory per ensemble member; implement and validate forward
operators on the flux-tube grid; then test a small localized ensemble in an
OSSE before operational latency and real-data experiments.
