# Telltale

C++20 solvers with a Python package, `aeroflow`. They cover 2D potential flow on cut cells, an integral boundary layer, and a finite wing (vortex lattice, `aero-aircraft`). The target aircraft is a regional turboprop like the ATR 42 (Mach 0.5, no shocks). The plan is in `docs/implementation_plan.md`, and the user guide is in `docs/`.

## Build and check (Windows, PowerShell)

```powershell
$cmake = "$env:LOCALAPPDATA\Telltale\Toolchain\cmake\data\bin\cmake.exe"   # ctest.exe beside it
$py = 'C:\ProgramData\anaconda3\python.exe'
& $cmake -S . -B build\msvc -G 'Visual Studio 17 2022' -A x64 -DNLOHMANN_INCLUDE_DIR=C:/ProgramData/anaconda3/Library/include -DPython3_EXECUTABLE=$py -DTELLTALE_AMREX=OFF
& $cmake --build build\msvc --config Release -j 4
& ($cmake -replace 'cmake.exe$','ctest.exe') --test-dir build\msvc -C Release -R <name> -j1      # targeted tests
$env:PYTHONPATH='python'; & $py -m pytest tests\python -q
build\docs-venv\Scripts\python.exe -m sphinx -q -W --keep-going docs <out>
```

Full verification uses `build\refined`, which has AMReX ON. It takes about 35 minutes:

```powershell
& $py -m aeroflow.cli --release build\refined\Release figures --publish <figure>
& $py -m aeroflow.cli verify --native build\refined --out build\verification\<name> --jobs 16
& $py -m aeroflow.cli compare build\verification\<old>\summary.json build\verification\<name>\summary.json
& $py -m aeroflow.cli report build\verification\<name>\summary.json      # commit the report it writes
```

## Rules

- Every change ships with its theory docs, figures and equations, as part of one user guide.
- Commit a new limit or tolerance to its `verification/<area>/*limits.md` file **before** the first run that is compared with it. Mark it "not reviewed by the owner" until the owner approves it.
- Work goes on a branch, with one PR per piece, base `main`, milestone and label set. Push the verification report and figures **before** `gh pr create`: the owner merges fast. Never merge, release or change the repo's visibility.
- Use `gh` with the account `khalilsb`: `$env:GH_TOKEN = gh auth token -u khalilsb`.
- Run the full verification only right before a PR. Between fixes, run the targeted tests. After a text-only change, run the docs build.
- During a verification or a timing run, run nothing heavy, and don't edit or switch the main tree. Load makes `wing-camber` exceed its 1500 s limit.
- A review checks the layouts and cases the guide supports, against the latest diff, with one reviewer and one verifier.
- After editing `CMakeLists.txt`, reconfigure and check the test count.

## Windows quirks

- A worktree under `%TEMP%` needs `--clean-first` after a header change or a merge. Stale objects crash silently.
- Scripts that write files use UTF-8 and LF. Set `PYTHONIOENCODING=utf-8` and `PYTHONDONTWRITEBYTECODE=1`.
- PowerShell 5.1 strips double quotes from `python -c` and `gh --jq`. Pipe the script to `python -` instead, and parse output with `ConvertFrom-Json`.
- Child processes need absolute paths to their exe files.
- `AERO_CHECKS=<folder>` writes check rows as `.jsonl` files there.
