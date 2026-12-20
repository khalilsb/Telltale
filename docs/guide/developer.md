# Developer guide

## How the code fits together

```mermaid
flowchart TB
    subgraph Input
        CASE["Case file"]
        SCHEMA["schemas/"]
    end
    subgraph "C++ library, src/"
        GRAPH["cut_graph<br/>matrix and solver"]
        AIR["airfoil<br/>airfoil flow"]
        CYL["cylinder"]
        LAM["laminar"]
        TRIP["fixed_trip, turbulent"]
        TRANS["transition<br/>envelope e^N"]
        WAKE["viscous_wake,<br/>wake_transport"]
        POT["potential<br/>compressible square"]
        TR["transpiration"]
        WING["wing<br/>vortex lattice"]
        PLANE["aircraft<br/>several lattices"]
        STRIP["section, wing_layer,<br/>coupled_section, coupled_wing<br/>strips of a wing"]
    end
    subgraph "Programs, apps/"
        SOLVE["aero-solve"]
        VER["aero-verify"]
        WINGAPP["aero-wing"]
        PLANEAPP["aero-aircraft"]
    end
    subgraph "Python"
        PKG["python/aeroflow"]
        STUDY["verification/<br/>studies and coupled driver"]
    end
    SCHEMA -. describes .-> CASE
    CASE --> SOLVE
    AIR --> GRAPH
    CYL --> GRAPH
    SOLVE --> AIR
    SOLVE --> CYL
    SOLVE --> LAM
    SOLVE --> TRIP
    SOLVE --> TRANS
    TRANS --> TRIP
    SOLVE --> WAKE
    VER --> POT
    VER --> TR
    WINGAPP --> WING
    WINGAPP --> STRIP
    PLANEAPP --> PLANE
    PLANE --> WING
    STRIP --> WING
    STRIP --> TRANS
    STRIP --> WAKE
    STUDY --> WINGAPP
    STUDY --> SOLVE
    STUDY --> VER
    STUDY --> PKG
```

| Folder | Contents |
|---|---|
| `include/aero`, `src` | Library |
| `apps` | Command line programs: read JSON, call the library, write files |
| `python/aeroflow` | Shared Python: checks, figures, report, wall-flux transfer |
| `verification` | One folder per subject, with studies, cases and published tables |
| `tests` | C++ tests, Python tests and stored outputs |
| `schemas` | Format of case and result files |
| `docs` | This guide, the theory manual and published figures |

Read [numerical conventions](../conventions.md) before changing a sign or a normal.

## How a change reaches a release

```mermaid
flowchart LR
    I["Issue<br/>in a milestone"] --> B["Branch"]
    B --> P["Pull request<br/>closes the issue"]
    P --> C{"Checks:<br/>Linux, Windows, docs"}
    C -- fail --> B
    C -- pass --> M["Merge to main"]
    M --> S["Docs site"]
    M --> T["Version tag"] --> R["Draft release<br/>with programs"]
```

- **Issues** hold one problem or one result each, with a way to tell when it is finished.
- **Milestones** follow the [implementation plan](../implementation_plan.md), M3 to M7, with
  one more for each release. See the [open milestones](https://github.com/khalilsb/Telltale/milestones).
- **Pull requests** say what changed in the numbers, not only in the code.
- **Releases** start from a tag such as `v0.1.0`. Add the changes to `CHANGELOG.md` first.

| Workflow | Runs on | Does |
|---|---|---|
| `ci.yml` | Pull requests and main | Builds and runs every test on Linux and Windows |
| `docs.yml` | Pull requests and main | Builds this site with warnings as errors. Publishes it if enabled. |
| `release.yml` | Version tags | Builds both platforms and opens a draft release |

## Everyday commands

```powershell
cmake --build build/msvc --config Release
aero verify             # all tests, recording every accuracy number
aero verify --jobs 16   # the same, running up to 16 tests at once
aero compare A B        # the recorded numbers in which two summary.json files differ
aero report             # rewrite docs/verification.md from them
aero figures NAME       # redraw one figure into build/figures
aero figures --publish  # redraw all and replace docs/figures
aero docs               # rewrite the case-file reference from the schema
```

Do not delete `build/`. It holds the only copy of the saved campaigns behind some figures.

## Run the tests at once

`aero verify` runs one CTest test at a time; CI does the same. `aero verify --jobs N` runs
up to `N` at once, with pytest beside them. On the development laptop, 22 logical processors
on a power-limited hybrid chip, CTest takes 34 minutes one test at a time and 20 with
`--jobs 16`. Before the slow scripts ran their cases in pools it took 59 and 23, without the two
tests of coupled wings that have come since. The two tests of wings with thickness came after these measurements and take
another 4 minutes, one at a time. Most tests slow by 1 to 4 times when they share the
machine, and a few by up to 7. Under `--jobs 16` the processors the tests
reserve fill all 16 slots for the whole run, so less work would shorten it and more workers
would not.

![Each test's time and the wall time, one at a time and with --jobs 16](../figures/guide/verify-timing.png)

- A test that runs its own pool of workers reserves them with the CTest `PROCESSORS`
  property in `CMakeLists.txt`, so the tests running together never ask for more than `N`.
  Give a new script with a pool the same property, and size the pool with
  `aeroflow.parallel.workers(jobs, reserved)`: alone on the machine a pool may use half the
  logical processors (11 on the development laptop, 4 on a 4-processor CI runner), and under
  `--jobs`, which sets `AERO_SHARED`, it keeps to what it reserves. Set `AERO_WORKERS` to cap
  every pool when the machine is doing other work. `aeroflow.parallel.run_all` starts the
  costliest jobs first and returns the results in job order; make the checks from them in the
  main thread, in the order the script always made them.
- `COST`, the serial seconds of the slow tests, makes a fresh build start the longest first.
  After one run, ctest keeps its own times in `Testing/Temporary/CTestCostData.txt`. Slow
  tests also have a 3600 s `TIMEOUT`, in place of the 1500 s default.
- With `--jobs`, each process runs numpy's BLAS on one thread (`MKL_NUM_THREADS=1` and the
  like, unless already set). MKL otherwise starts a thread per core in every process and
  keeps it spinning: the first trial ran each test 3 to 14 times slower and gained nothing.
- Running tests together changes no number. Run serially with one BLAS thread, CTest records
  the same values bit for bit as with `--jobs 16`. The thread count does change the last bits
  of BLAS sums, and the coupled checks amplify them: 337 of the recorded numbers differ from a
  default serial run, the largest by 4.5e-5 in a ratio of 2.5 between two pressure errors, and no
  check changes its result. Compare runs made with the same thread count.
- Measure times on a machine that does nothing else. In one run other work doubled the time of the
  slowest test, from 283 s to 596 s. Repeat a run in which a test takes longer alone than under
  `--jobs`.
- Do not regenerate tables with a `seconds` column, such as the refined-region timings, while
  the machine is shared.

`aero compare A B` lists the recorded numbers in which two summaries differ, regardless of
order (it depends on process ids) and ignoring times. Use it before and after a change that
should not move any number.

## Change the numerics

1. Keep old behavior available as an option when a published result depends on it.
2. Run `python -m pytest tests/python/test_golden.py`. The shipped cases must not change by
   a single digit unless that is the purpose.
3. Add a check against an exact solution or an independent calculation, on two grids and
   two grid placements.
4. Update the theory chapter in the same pull request.

## Add an accuracy check

```python
from aeroflow.checks import check

check("lift at 5 degrees, relative", error, below=1e-3)
```

`check` raises like an assertion and, under `aero verify`, records the value for the
report. See `python/aeroflow/checks.py` for the other arguments.

## Add a figure

1. Write a script in `verification/` that draws with `plotting.pyplot()` and ends with
   `plotting.save(fig, path)`. This applies the shared style and records the command and
   revision in the image.
2. Add an entry to [verification/figures.toml](../../verification/figures.toml).
3. Run `aero figures NAME --publish`.

A test fails if a published image has no entry.

## Add a case option

1. Read it in `apps/aero_solve.cpp` and reject bad values with a clear message.
2. Add it to `schemas/case.schema.json` with a `description`.
3. Run `aero docs`. A test fails if the reference page is out of date.

## Build this site

This needs Python 3.13 or newer.

```powershell
python -m venv build/docs-venv
build/docs-venv/Scripts/python -m pip install -e ".[docs]"
build/docs-venv/Scripts/python -m sphinx -W --keep-going docs build/site
```

Open `build/site/index.html`. Pages are Markdown with LaTeX math between `$` signs and
[Mermaid](https://mermaid.js.org) diagrams, so they also read well on GitHub.
