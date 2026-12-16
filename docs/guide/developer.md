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
        STRIP["section, wing_layer<br/>strips of a wing"]
    end
    subgraph "Programs, apps/"
        SOLVE["aero-solve"]
        VER["aero-verify"]
        WINGAPP["aero-wing"]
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
aero report             # rewrite docs/verification.md from them
aero figures NAME       # redraw one figure into build/figures
aero figures --publish  # redraw all and replace docs/figures
aero docs               # rewrite the case-file reference from the schema
```

Do not delete `build/`. It holds the only copy of the saved campaigns behind some figures.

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
