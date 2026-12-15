# Install

Telltale has two parts. The C++ programs solve cases. The Python package checks results,
draws figures and drives coupled runs.

## Requirements

| Tool | Version | Needed for |
|---|---|---|
| C++ compiler | C++20 | `aero-solve`, `aero-verify` |
| CMake | 3.20 or newer | Building |
| nlohmann/json | 3.x headers | Reading and writing cases |
| Python | 3.11 or newer | Everything except running a single case |

Development uses Windows 11 with the Visual Studio 2022 C++ Build Tools. The stored
regression outputs come from that compiler.

## Windows

```powershell
git clone https://github.com/khalilsb/Telltale.git
cd Telltale
python -m pip install -e ".[test,plots,coupling]"
cmake -S . -B build/msvc -G "Visual Studio 17 2022" -A x64
cmake --build build/msvc --config Release
```

The programs are then in `build/msvc/Release`. If CMake cannot find the JSON headers, add
`-DNLOHMANN_INCLUDE_DIR=<folder containing nlohmann/>`. Anaconda keeps them in
`C:/ProgramData/anaconda3/Library/include`.

## Linux and other compilers

```bash
sudo apt-get install cmake g++ nlohmann-json3-dev
python -m pip install -e ".[test,plots,coupling]"
cmake -S . -B build/native -DCMAKE_BUILD_TYPE=Release
cmake --build build/native
```

The programs are then directly in `build/native`. For Zig 0.14.1, also add
`-G Ninja --toolchain cmake/zig.cmake`, and set `ZIG_DIR` if Zig is not on PATH.

Another compiler rounds differently in the last digits. Allow for that in the regression test:

```bash
export AERO_SOLVE=build/native/aero-solve AERO_GOLDEN_RTOL=1e-6
python -m pytest
```

## Optional: refined grids

`grid.refined_region` needs [AMReX](https://amrex-codes.github.io/) 26.12 and a second build
of Telltale. Everything else works without it. Build AMReX once. It took 4 to 13 minutes here.

```powershell
git clone --depth 1 --branch 26.12 https://github.com/AMReX-Codes/amrex.git build/amrex/src
cmake -S build/amrex/src -B build/amrex/cell-2d -G "Visual Studio 17 2022" -A x64 `
  -DAMReX_SPACEDIM=2 -DAMReX_EB=ON -DAMReX_MPI=OFF -DAMReX_PARTICLES=OFF `
  -DAMReX_LINEAR_SOLVERS_INCFLO=OFF -DAMReX_LINEAR_SOLVERS_EM=OFF `
  -DCMAKE_INSTALL_PREFIX="$PWD/build/amrex/install-2d"
cmake --build build/amrex/cell-2d --config Release --target install

cmake -S . -B build/refined -G "Visual Studio 17 2022" -A x64 `
  -DTELLTALE_AMREX=ON -DCMAKE_PREFIX_PATH="$PWD/build/amrex/install-2d"
cmake --build build/refined --config Release
ctest --test-dir build/refined -C Release -R refined-region
```

Add `-DNLOHMANN_INCLUDE_DIR=...` to the second `cmake -S` line if the normal build needed it.

`AMReX_LINEAR_SOLVERS_INCFLO=OFF` and `AMReX_LINEAR_SOLVERS_EM=OFF` leave out solvers that
Telltale does not use and that compile very slowly on Windows. This build has been tested on
Windows only, and the automatic checks on GitHub do not cover it.

## Check the installation

```powershell
ctest --test-dir build/msvc -C Release    # about 100 s of tests
python -m pytest                          # about 10 s
```

Both should finish without failures. Next, run the [first case](first-case.md).
