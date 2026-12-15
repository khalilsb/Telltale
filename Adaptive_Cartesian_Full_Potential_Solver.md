## Document navigation

- [Numerical design and method selection](#designing-an-adaptive-cartesian-full-potential-solver-with-viscous-interaction)
- [Development phases and validation cases](#aircraft-aerodynamic-solver-development-and-validation-plan)
- [Repository layout and first three pull requests](#repository-layout-and-implementation-sequence)

# Designing an adaptive Cartesian full-potential solver with viscous interaction

**Design decision.** Use a C++ numerical core and a Python case/validation interface. Build a steady, compressible outer-flow solver on a block-adaptive Cartesian grid, with an embedded body, an explicit wake discontinuity, and a compressible integral boundary layer (IBL). The first deliverable should be a lifting airfoil with converged pressure and profile drag. The first aircraft application should be power-off wing, wingtip and wing–body trades in attached cruise and climb.

The configuration recommendations and acceptance criteria below are engineering proposals. The cited methods are published precedents. No implementation, speedup, or accuracy result is claimed for the proposed solver.

## 1. Which method to reproduce

| Source | Published method | Design implication |
|---|---|---|
| Original Boeing TranAir | Conservative full potential on locally refined rectangular elements. The original viscous option couples a swept/tapered-wing differential boundary-layer calculation to the outer solver with damped transpiration updates. [1] | Use the manual for the boundary-value problem, wake inputs, refinement sequence and diagnostics. Distinguish the historical coupling from the commercial successor. |
| Calmar TRANAIR++ | Hierarchical Cartesian refinement, pseudo-3D swept-wing or axisymmetric boundary layers, ISES boundary-layer treatment, closely coupled Newton solution for inviscid and interaction equations. [2] | This is the closest published description of the requested capability. The source does not establish every implementation detail. |
| VSAERO and FlightStream | VSAERO uses low-order source/doublet surface panels and can iterate wake geometry and viscous effects. Siemens describes FlightStream as a surface-vorticity panel solver. [3,4] | Use these as fast subsonic comparison tools and as references for case setup, surface meshing and loads reporting. |
| Cartesian finite-volume full potential | A published implementation combines geometry-adaptive Cartesian cells, cell cutting and merging, an implicit GMRES solve and solution adaptation. [5] | A conservative finite-volume implementation has direct precedent alongside the original TranAir finite elements. |
| Kratos embedded potential flow | Published finite elements allow a potential discontinuity in elements cut by a wake and embed body geometry. A public NACA 0012 example computes lift and pressure. [6,7] | Use as the first independent inviscid comparator. A Kratos-based implementation is also a reasonable alternative if an embedded finite-element method becomes preferable. |
| ISES and mfoil | ISES couples an Euler outer solver to compressible IBL and transition equations using a global Newton method. mfoil exposes a similar subsonic airfoil workflow in readable Python and MATLAB. [8,9] | Reuse the interaction physics and compare station-level residuals. A complete airfoil polar from another code cannot supply a local boundary-layer response to a different outer pressure field. |

## 2. Outer equations and discrete operator

For a perfect gas with uniform upstream stagnation enthalpy and entropy, define total potential Φ and velocity **u** = ∇Φ. Use the conservative steady equation and the isentropic closure [1,10].

$$
\nabla\cdot(\rho\mathbf u)=0,\qquad
a^2=a_\infty^2+\tfrac{\gamma-1}{2}(U_\infty^2-|\mathbf u|^2),\qquad
\frac{\rho}{\rho_\infty}=\left(\frac{a^2}{a_\infty^2}\right)^{1/(\gamma-1)}.
$$

Recover pressure from the density ratio and compute tangential edge speed directly from the reconstructed surface velocity. For very small Mach numbers, a perturbation-potential formulation and a cancellation-resistant pressure coefficient evaluation are worthwhile. The incompressible limit provides an independently verifiable implementation mode.

For a fluid control volume, assemble one integrated normal mass flux per open Cartesian face and add the embedded-wall contribution. Share the same numerical flux across adjacent cells with opposite signs. Sum fine-level fluxes on coarse–fine interfaces. Use fluid-side reconstruction at cut faces and prohibit stencils from crossing solid material or a wake jump. At an inviscid wall enforce zero normal flux. With viscous interaction, prescribe the displacement mass flux described below. Start with a farfield at finite radius and quantify domain sensitivity; for lifting 2D flows include the circulation contribution or study its truncation explicitly.

At fixed geometry the smooth inviscid flux Jacobian with respect to velocity is

$$
\frac{\partial(\rho\mathbf u)}{\partial\mathbf u}
=\rho\left(I-\frac{\mathbf u\mathbf u^T}{a^2}\right).
$$

Its eigenvalue along the flow goes to zero at sonic speed and changes sign above it. This is the reason to build a nonlinear residual even if the first implementation uses frozen-density elliptic solves. For weak transonic operation, implement a published conservative density-upwind or flux-bias formulation with the appropriate entropy selection. Test shock position, upstream smoothness, expansion regions and sensitivity to sweep direction. Physical entropy production across a shock is absent from the baseline isentropic closure; numerical entropy selection does not restore it. Strong shock losses and separated shock interactions require external validation and may exceed the method. [10,11]

## 3. Geometry, adaptivity and lifting wakes

Maintain **three distinct representations**. The tagged surface defines geometry, material sides, trailing edges, component loads and boundary-layer patch topology. The Cartesian hierarchy carries the outer unknown. An oriented wake sheet stores the potential jump and, in 3D, its spanwise variation. Preserve upper/lower trailing-edge correspondence from CAD or surface preparation. An unlabelled triangulation alone is insufficient input for robust lifting-surface automation.

Refine initially on leading-edge curvature, local thickness, trailing edges, gaps and component proximity. After a coarse solve, add refinement using pressure/Mach gradients or a truncation-error indicator. Track convergence in forces and BL-driving edge velocity. Also refine the surface tessellation independently; fixed coarse facets can dominate a converged volume solution. Apply hysteresis for refinement/derefinement and keep the grid fixed within each nonlinear solve. Check invariance after translating a body a fraction of a cell.

Start in 2D with a sharp trailing edge and a prescribed wake cut extending downstream. Use two potential traces or an equivalent jump basis where a stencil crosses the cut. Set circulation from a discrete Kutta condition and enforce compatible normal flux through the two traces. A sheet may carry flow tangentially along its sides; a free steady wake must also align with the local flow and have pressure continuity. A prescribed straight wake at incidence or behind a finite wing is a modeling approximation. In 3D, transport the spanwise jump from the trailing edge downstream, test sensitivity to sheet geometry, and introduce relaxed wake alignment before interpreting small changes in induced drag or downwash. Distinguish this lifting sheet from the **viscous wake**, which carries the velocity and momentum deficit. [1,3,6]

**AMReX feasibility test.** AMReX supplies the Cartesian block hierarchy and embedded-body metrics. Its documented EB representation does not support multiple disconnected fluid fragments in a single cell. A sharp trailing edge, narrow flap gap or two nearby surfaces can challenge that restriction, and a zero-thickness wake discontinuity requires separate degrees of freedom or a jump correction. Detect unsupported topology on every active representation, including levels used by the preconditioner. Refine, change local representation, or report the geometry as unresolved. Handle very small cut cells with a conservative agglomeration or a demonstrated stable stencil. A successful geometry import alone says little about surface-gradient accuracy. [12,13]

## 4. Boundary layer and viscous–inviscid iteration

Build the IBL as an independently callable residual on stations from stagnation to the trailing edge on each side. Its input is edge speed, pressure/density, viscosity, surface distance and trip settings. Its outputs include displacement thickness δ*, momentum thickness θ, skin friction, state of transition, and wake initial conditions. Use one internally consistent compressible momentum/kinetic-energy shape formulation and its associated closures. Include a turbulent shear-lag variable where required by the selected model. For debugging use Blasius and Falkner–Skan similarity flows before coupling. For natural transition, add a documented amplification-envelope model with configurable critical amplification and a prescribed trip override. [8,9]

For a steady 2D compressible boundary layer, displacement mass flow per unit span is m = ρₑ Uₑ δ*. With a wall normal directed **from the body into the fluid**, impose

$$
(\rho u_n)_{\rm outer}=\frac{dm}{ds}.
$$

The outward normal of a fluid control volume at the wall points the other way. Write and test this sign explicitly. Integrating the imposed flux over an interval must return the difference of its endpoint mass defects. At the trailing edge initialize the viscous wake consistently from both surface layers and any finite trailing-edge base model. Start with a sharp trailing edge to isolate this test. A streamline tube of varying width b needs the flux divergence (1/b) d(bm)/ds under the aligned-flow approximation. General 3D requires a surface divergence of a vector displacement defect and closures for crossflow. Merely tracing surface streamlines does not supply these closures. [1,8,14]

Implement one-way coupling for diagnosis, then a damped two-way iteration on an attached, fixed-trip case. For the production method, assemble coupled residuals for outer potential, circulation, BL/wake states and interaction. The coupled linearization must include both the response of edge velocity to the outer field and the response of displacement flux to the IBL. Use a line search and a physically admissible state update. A useful intermediate is quasi-simultaneous interaction with an approximate inviscid response. Monitor each residual block, stagnation/transition movement, loads and wake momentum; force convergence alone can mask a stalled BL iteration. [2,8,14]

Start aircraft work with quasi-3D wing/tail strips and axisymmetric bodies where justified. Flag roots, nacelle junctions, tips, strong streamline convergence and reversed flow. For a swept natural-laminar-flow wing, a 2D transition envelope addresses a limited instability family. Treat crossflow, contamination and propeller-slipstream turbulence as distinct sources of uncertainty. Compare free transition, specified trips and fully turbulent operation at matched lift. [2,8,14,15]

## 5. Language, dependencies and ownership

| Choice | Recommended use | Engineering trade |
|---|---|---|
| C++ | Production geometry and wake operations, face-flux evaluation, IBL residuals, loads and distributed solve | Direct fit with AMReX. One compiled implementation can serve a command-line runner and Python workflows. |
| Python | First BL reference, case setup, regression plots, batch sweeps and OpenMDAO integration | Excellent for examining every station or cut-cell diagnostic. Keep repeated fine-grained work inside compiled routines once the formulation is verified. |
| Modern Fortran | Existing, verified numerical kernels through an interoperable interface | Viable for a team with a substantial solver already in Fortran. A greenfield project using AMReX geometry and wake data would incur additional interoperability work. |
| Rust | Reading aerodynamic tables in the simulator | A Rust numerical core is feasible. It adds bindings and build ownership for the proposed C++ mesh and solver stack without improving the aerodynamic model. |
| Julia | Numerical-method experiments if the team already works in Julia | Optional. A third implementation language adds maintenance to a team already using Python and C++. |

Use AMReX for block-structured AMR and embedded-body metrics. Use its multilevel elliptic operator first for the subsonic or frozen-coefficient block. PETSc SNES/KSP becomes attractive once the coupled system needs globalization and flexible block preconditioning. A matrix-free Jacobian-vector product still needs an effective preconditioner. Keep the physical residual and linear-solver backend separate, and define one owner for distributed unknown numbering and ghost exchanges. Prototype on CPU. Measure wall time, peak memory, iterations and failure rate over a sweep before investing in GPU or distributed strong scaling. [12,13,16]

## 6. Verification and validation gates

| Gate | Cases | Quantities to pass before expanding scope |
|---|---|---|
| Cartesian operator | Manufactured smooth solution; incompressible cylinder or sphere; translated geometry | Observed convergence rate in potential and surface velocity, local/global mass balance, integrated pressure drag trending to zero, and sensitivity to tiny cuts/coarse–fine interfaces. |
| Lift and wake | Analytic Joukowski airfoil with circulation; NACA 0012 symmetry and positive/negative incidence; independent Kratos calculation | Surface pressure, circulation, Kutta residual, Kutta–Joukowski lift versus pressure-integrated lift, drag tending to zero in 2D inviscid subsonic flow, and farfield/wake-cut sensitivity. [6,7] |
| BL and interaction | Blasius plate, Falkner–Skan pressure gradient, fixed-trip attached airfoil | Skin-friction and thickness distributions, displacement flux integral, convergence of the coupled residual, and wake momentum drag versus integrated surface forces. mfoil is a code-to-code diagnostic. [8,9] |
| Transition and profile drag | Somers NLF(1)-0416, with documented tunnel conditions and free/fixed transition | Pressure recovery, transition location where measured, polar shape, and drag at matched lift. Reserve separate conditions for validation after any model calibration. [15] |
| Weak transonic | RAE 2822 Case 6, recording whether nominal or tunnel-corrected freestream conditions were used | Compare pressure and measured BL profiles or the integral quantities derived from them, shock position and grid sensitivity. The NASA archive lists nominal M = 0.725, Re = 6.5 million, α = 2.92°. [17] |
| Finite wing | NASA NACA 0012 semispan pressure data; then ONERA M6 Test 2308 as a transonic stress case | Section pressures and integrated span loading, wake sensitivity, and near-/far-field drag consistency. The M6 archive provides pressure at seven span stations, including near the tip. [18,19] |
| Aircraft usefulness | Isolated wing, wingtip variants, then power-off wing–body and nacelle increments at the program’s representative cruise and climb lift coefficients | Compare matched-lift increments, span loading and moments against FUN3D and available tunnel data. Measure total turnaround, including geometry setup, on the same cases. |

Set absolute tolerances from the design decision and reference uncertainty. For example, for a five-drag-count difference between two tips (ΔCD = 0.0005), aim for numerical scatter in **the increment** below one count across mesh, geometry tessellation and wake variants. This is a proposed numerical target, not a claim of one-count accuracy in total drag. Record model-form differences separately. Check fixed and free transition, and compare paired cases at matched lift. Do not sum a surface-force total with a wake-derived estimate of the same drag. In 3D, a Trefftz-plane induced-drag estimate gives a useful independent diagnostic if the wake is represented consistently.

## 7. First implementation sequence

1. **Lift and cut geometry.** Solve a uniform Cartesian cylinder first. Then represent a sharp lifting airfoil and wake. Compare its pressure and lift with the analytic case. Move the geometry by a fraction of a cell and angle the wake across the grid. This exercise determines whether the embedded representation is suitable for aircraft work.
2. **Viscous feedback.** Make the fixed-trip BL residual independently reproducible in Python. Drive it with the Cartesian edge velocities, feed displacement flux back into the outer solve, and carry both surface layers into the wake. Publish the inviscid, one-way and converged two-way pressure/drag results side by side.
3. **Adaptation and transition.** Introduce a second grid level across the leading edge or wake, verify conservative fluxes, then automate adaptation. Run the NLF experimental comparison. Record successful and failed points over an angle-of-attack sweep.
4. **Branch according to the first application.** For regional-aircraft wingtip and cruise work, implement the finite-wing wake and the subsonic semispan comparison next. For transonic airfoil design, implement the mixed-type flux and RAE benchmark next. Both branches are required before claiming a transonic wing capability.
5. **Aircraft integration.** Return component pressure/shear forces, moments about a declared reference point, sectional loads, distributions, transition and validity flags. Export family sweeps to the existing Python database pipeline. Propeller power addition, swirl, local transition changes and strongly separated high-lift configurations require additional physics and dedicated comparisons. NASA’s propeller–wing study offers a later powered-flow benchmark. [20]

## Primary references and implementation resources

1. Boeing/NASA, [TranAir user's manual, NASA CR-4349](https://ntrs.nasa.gov/citations/19950021809). See §§ 2-1, 4-5 and Appendix C.
2. Calmar Research, [TRANAIR++ feature descriptions](https://www.calmarresearch.com/STG/Tranair/tran_feat.html). See potential solver, boundary-layer coupling and grid adaptation.
3. Maskew, [Program VSAERO theory document, NASA CR-4023](https://ntrs.nasa.gov/citations/19900004884).
4. Siemens, [Simcenter Flightstream method and capabilities](https://www.siemens.com/en-us/products/simcenter/fluids-thermal-simulation/flightstream/).
5. [A fast and automatic full-potential finite volume solver on Cartesian grids for unconventional configurations](https://doi.org/10.1016/j.cja.2017.03.001), Chinese Journal of Aeronautics, 2017.
6. Núñez et al., [An embedded approach for the solution of the full potential equation with finite elements](https://upcommons.upc.edu/server/api/core/bitstreams/8e939b35-7935-40f0-9374-a934ca47ef87/content).
7. Kratos, [Compressible Potential Flow example](https://kratosmultiphysics.github.io/Examples/multilevel_monte_carlo/use_cases/compressible_potential_flow/).
8. Drela and Giles, [Viscous-Inviscid Analysis of Transonic and Low Reynolds Number Airfoils](https://people.maths.ox.ac.uk/~gilesm/files/aiaa87b.pdf), AIAA Journal, 1987.
9. Fidkowski, [mfoil source and documentation](https://websites.umich.edu/kfid/codes.html).
10. Holst, [Transonic Flow Computations Using Nonlinear Potential Methods](https://ntrs.nasa.gov/citations/20020078395).
11. NASA, [Nonunique solutions to the transonic potential flow equation](https://ntrs.nasa.gov/citations/19840034661).
12. AMReX, [Embedded Boundaries](https://amrex-codes.github.io/amrex/docs_html/EB_Chapter.html).
13. AMReX, [Linear Solvers](https://amrex-codes.github.io/amrex/docs_html/LinearSolvers_Chapter.html).
14. Coenen, Veldman and Patrianakos, [Quasi-Simultaneous Viscous-Inviscid Interaction for Three-Dimensional Turbulent Wing Flow](https://www.icas.org/icas_archive/ICAS2000/PAPERS/ICA0731.PDF).
15. Somers, [Design and Experimental Results for a Natural-Laminar-Flow Airfoil for General Aviation Applications, NASA TP-1861](https://ntrs.nasa.gov/citations/19810015487).
16. PETSc, [SNES Nonlinear Solvers](https://petsc.org/release/manual/snes/).
17. NASA NPARC, [RAE 2822 transonic airfoil, Case 6](https://www.grc.nasa.gov/WWW/wind/valid/raetaf/raetaf.html).
18. NASA, [Pressure Distributions from Subsonic Tests of a NACA 0012 Semispan Wing Model](https://ntrs.nasa.gov/citations/19960001217).
19. NASA NPARC, [ONERA M6 wing, Test 2308](https://www.grc.nasa.gov/WWW/wind/valid/m6wing/m6wing.html).
20. Fei, [Evaluation of a Commercial Surface Vorticity Flow Solver for the Modeling of Propeller-Wing Interaction](https://ntrs.nasa.gov/citations/20200002409).

---

# Aircraft aerodynamic solver development and validation plan

**First production objective.** Rank power-off cruise and climb geometry changes at matched lift, predict sectional loads, and publish attached-flow stability and control increments with a stated error range. Use one case definition and one reporting system across the rapid methods, FUN3D, and test data. Release individual quantities over declared ranges of geometry, Mach, Reynolds number, incidence, sideslip, deflection and power. The numerical core is an adaptive Cartesian full-potential solver interacting with a compressible integral boundary layer and lifting wake.

**First decision.** Evaluate Kratos and a small Cartesian prototype on the same lifting problem. Evaluate VortexLattice.jl on the same wing and tail as the existing VLM. Retain it as a reference runner if it provides useful independent diagnostics. Use ESDU VFP as a coupled-physics comparator if accessible. Keep the C++ core and Python workflow proposed in the numerical design note. Julia is sufficient for the standalone VLM runner.

## 1. Which software deserves engineering time?

| Priority | Published capability | Proposed use |
|---|---|---|
| TRANAIR++ | Adaptive Cartesian hierarchy, nonlinear full potential, ISES-derived boundary layers, wing and axisymmetric approximations, close Newton coupling. | Target architecture. The public feature description establishes the method; support, access and cost would require a separate inquiry. [Calmar](https://www.calmarresearch.com/STG/Tranair/tran_feat.html) |
| ESDU VFP | 3D wing/wing–body finite-difference full potential with a coupled semi-inverse swept/tapered integral BL. ESDU 13013 covers validation, 13012 includes subscriber software, 13014 covers failures and 21002 addresses loads. | Closest independently documented comparator for coupled wing physics. Assess on an isolated wing and wing–body before developing equivalent features. Its documented geometry scope is narrower than the intended aircraft tool. [Method and evaluation](https://www.esdu.com/cgi-bin/ps.pl?p=esdu_13013&t=doc) · [Software](https://www.esdu.com/cgi-bin/ps.pl?p=esdu_13012b&t=doc) |
| TsAGI BLWF | Conservative full potential on overset grids, inverse 3D differential BL and quasi-simultaneous interaction. DLR tested DLR-F6, including matched-lift comparisons. The tested version needed an external fuselage-drag estimate. | Best whole-configuration methodological analogue here. Reproduce its comparison logic and document the contribution of every modeled component. The public DLR report establishes no software access. [DLR report](https://elib.dlr.de/65162/) |
| Kratos CompressiblePotentialFlowApplication | Open implementation and examples. Published embedded finite elements represent body and wake independently and impose the Kutta condition. | Run the public airfoil case. Compare implementation effort, surface velocities, Kutta residual, grid-placement sensitivity and runtime. Evaluate a prescribed BL transpiration flux as the integration test. [Paper](https://mediatum.ub.tum.de/doc/1755477/1755477.pdf) · [Example](https://kratosmultiphysics.github.io/Examples/multilevel_monte_carlo/use_cases/compressible_potential_flow/) |
| Published Cartesian finite-volume full-potential solver | Adaptive Cartesian cells, cell merging, an implicit outer solve and solution-driven refinement. | Direct precedent for developing the custom outer solver. Availability of a maintained reusable package was not established. [Paper](https://doi.org/10.1016/j.cja.2017.03.001) |
| NASA Cartesian Euler–IBL research | Aftosmis, Berger and Alonso couple a Cartesian Euler solver to stripwise BL equations. Surface topology and an elliptic surface solve transfer displacement effects across complex triangulations. | Study for strip generation, attachment lines and conservative transfers on complicated geometry. NASA describes the standard Cart3D package separately as an inviscid tool. [Research implementation](https://www.nas.nasa.gov/publications/software/docs/cart3d/pages/publications/AIAA_2006-0652.pdf) · [Cart3D](https://www.nas.nasa.gov/publications/software/docs/cart3d/) |
| ISES and mfoil | ISES solves Euler and integral BL equations together. mfoil includes an inspectable subsonic panel/IBL solver in MATLAB and Python. | Use as a reference for station-level BL states, wake matching, transition and coupling. A code match helps diagnose implementation; experimental evidence determines engineering accuracy. [Drela and Giles](https://people.maths.ox.ac.uk/~gilesm/files/aiaa87b.pdf) · [mfoil](https://websites.umich.edu/kfid/codes.html) |
| BYU VortexLattice.jl | Cambered lifting surfaces, multiple surfaces, steady fixed wakes, free wakes in unsteady analysis, prescribed velocity fields, span loads, far-field induced drag and body/stability derivatives. | Independent check of load distribution, induced drag and attached-flow slopes. Run isolated wing, wing plus horizontal tail, full lifting surfaces at sideslip, and a prescribed velocity-field case. Mirror the physical geometry for lateral perturbations and pin the package version. An imposed slipstream requires independent propulsion data. [Features](https://flow.byu.edu/VortexLattice.jl/dev/) · [Worked examples](https://flow.byu.edu/VortexLattice.jl/dev/examples/) |

A recent VFP study built aerodynamic maps across Mach, lift and Reynolds number for wing–body trade studies. This is a useful example of the intended workflow; time and accuracy on a new regional turboprop must be measured independently. [AeroMap study](https://www.sciencedirect.com/science/article/pii/S1270963825007989)

## 2. Development phases and exit decisions

| Phase | Work and engineering deliverable | Exit decision |
|---|---|---|
| 0. Baseline and evidence | Select intended uses and decision tolerances. Implement the shared case/result definition. Prepare the first four experimental datasets below. Reproduce an existing VLM result using BYU on identical geometry. Define which conditions are withheld before tuning. | A second engineer can regenerate the geometry, references, observables and comparison plots from a case ID. Use the existing VLM operationally if it already meets the need; keep BYU as a comparison option. |
| 1. Lifting outer solver | Compare Kratos with a Cartesian prototype. For the custom route, implement cut-face mass fluxes, farfield treatment, wake jump, Kutta closure and one coarse–fine interface. Translate and rotate the airfoil relative to the mesh. | Freeze the backend only after analytic lift, surface velocity, conservation and wake-jump verification pass and a specified wall transpiration can be imposed. A Kratos pilot can validate the interaction workflow if custom Cartesian development takes longer. |
| 2. Interacting 2D viscous solver | Coupled fixed-trip BL and viscous wake, followed by natural transition. Compare against similarity solutions, Ladson and Somers. Start the numerical residual with provision for tight coupling; capture failed solutions in sweep results. | Release airfoil ranking for the demonstrated lift/Re/trip range after independent holdouts meet profile-drag and transition criteria. |
| 3. Three-dimensional power-off wing | Finite-wing wake, quasi-3D BL strips, spanwise circulation, sectional pressure integration, induced drag and root loads. Sweep mesh, surface stations and wake extent independently. | First production use for wing/wingtip ranking after measured pressure/spanload and a paired tip change are reproduced. Use a program-specific wingtip anchor at representative cruise Mach. |
| 4. Complete clean aircraft and controls | Add wing–body, nacelle outer mold lines, horizontal and vertical tails, ground-set stabilizer incidence, control deflections and paired sideslip. Deliver baseline, trim, control increments, sectional forces and hinge moments. | Release attached-flow blocks independently. Require held-out aircraft cases for trim, lateral derivatives and each control family. Mark uncovered junction and gap regions. |
| 5. Powered and high-lift extensions | Begin with calibrated propeller performance and prescribed velocity as a screening model; move to coupled disk/wake or a complementary vorticity solver where swirl and mutual interaction matter. Validate at the actual advance ratio and thrust loading. Study flap–power increments. | Release only supported power/configuration combinations. Keep engine-out asymmetric loads, high deflection, stall and separated tail flow tied to dedicated high-fidelity/test evidence. |
| 6. Weak-transonic and unsteady branches | Add a conservative transonic flux and compare RAE 2822 and ONERA M6 if that capability is required. For dynamics, independently identify rate and unsteady terms using forced oscillation or suitable time histories. | Qualify weak-shock pressures separately from drag; qualify each dynamic derivative over documented reduced frequency/amplitude. A successful steady sweep supplies no unsteady validation. |

**First four weeks, proposed allocation for two engineers.** Week 1: the aero/validation owner prepares the Ladson, Somers, semispan-wing and flap datasets with units, uncertainties and holdouts. The solver owner implements case loading and reproduces a BYU worked example. Week 2: both owners run a common wing–tail case and check signs, reference lengths, near-/far-field induced drag and aircraft loads integration. Week 3: run Kratos on a lifting section and test a Cartesian prototype with a sharp trailing edge and one wake cut, including a grid translation. Week 4: review these results, the AMReX cut-cell topology risk, the cost to implement BL coupling, and expected advantage over the existing workflow. Estimate later phases from this evidence. This is an initial allocation, not a promised date for a validated solver. [AMReX embedded-boundary restrictions](https://amrex-codes.github.io/amrex/docs_html/EB_Chapter.html)

## 3. Code and solution verification

| Problem | Reference and checks | Defect it isolates |
|---|---|---|
| Uniform flow and manufactured solution on nested Cartesian grids | Reproduce constant flow to solver precision on compatible boundaries; add a known source for a smooth nonuniform manufactured potential. Check residual balance, potential and velocity norms, and observed order on three systematic refinements. Test 2D and 3D, including interfaces. | Flux assembly, source signs, coarse–fine matching, parallel decomposition. |
| Incompressible cylinder and sphere | Compare surface pressure with analytic potential flow. For cylinder, Cp = 1 − 4 sin²θ; for sphere, Cp = 1 − (9/4) sin²θ, with angle measured from the stagnation axis. Check pressure drag trending to zero and rerun after moving the body through a fraction of a cell. | Surface normals, cut-cell integration, numerical drag, 3D metrics. |
| Sharp Joukowski airfoil at lift | Compare pressure away from the mathematical cusp, integrated lift and circulation with the conformal-map result; verify L′ = ρ∞U∞Γ using the declared circulation convention. Rotate the wake cut and increase the farfield distance. | Kutta condition, jump sign, stencil crossing, circulation-sensitive farfield. |
| Blasius and Falkner–Skan boundary layers | Compare θ, δ*, wall shear and shape factor with their similarity values. Include a favorable and an attached adverse gradient. Compare the area-integrated wall transpiration with the endpoint difference in displacement mass flux. | Laminar closure, edge-pressure gradient, stagnation treatment, coupling sign. |
| Wing force accounting and symmetry | Integrate surface loads independently to recover aircraft force and moment. Integrate section loads to recover semispan root bending. Check center-of-gravity transfers, matched ±β and ±δ, finite-difference step sensitivity, and reference-axis transformations. Compare induced drag between near-field and Trefftz diagnostics where applicable. | Wrong axes, half-model factors, units, hinge reference, wake sensitivity, double counting. |

Estimate discretization uncertainty on comparable grid families only. On adaptive runs, also vary the indicator, surface tessellation, BL stations, wake spacing/length, domain and cut-cell position independently. Use observed order and Richardson/GCI only where convergence is suitable; report a sensitivity envelope for oscillatory or irregular sequences. Separate iterative error from mesh error. [NASA grid-convergence tutorial](https://www.grc.nasa.gov/www/wind/valid/tutorial/spatconv.html)

## 4. Experimental validation register

Rows 1–4 are the initial data-preparation priority. Each row specifies an observable and the comparison that would justify using it. Public benchmark agreement precedes program-geometry comparisons. “Derived” indicates a quantity calculated from published measurements.

| ID / data | Runs in order | What to compare and retain |
|---|---|---|
| 1. Ladson NACA 0012, NASA TM-4074 | Choose a tabulated fixed-trip polar in attached flow; repeat with a second Reynolds number and the corresponding free-transition data where available. Match the reported trip, Mach, Reynolds number and tunnel corrections. | Section lift curve, drag at matched lift and fixed/free transition drag change. Use the second Re polar as a holdout. Quantify roughness/trip representation separately where it affects drag. [NASA](https://ntrs.nasa.gov/citations/19880019495) |
| 2. Somers NLF(1)-0416, NASA TP-1861 | Run the free-transition polar at Re = 4 million, then the appropriate fixed-transition comparison. Use the reported settings for each series. | Drag bucket depth and edges, pitching moment and transition location **where independently measured**. Label theoretical curves in the source separately. Carry the same case through FUN3D transition modeling. [Original experiment](https://ntrs.nasa.gov/citations/19810015487) · [NASA comparison at Re = 4 million](https://www.nas.nasa.gov/assets/nas/pdf/ams/2017/AMS_20170720_Coder.pdf) |
| 3. NASA NACA 0012 semispan wing, NASA TM-110148 | Start with the clean cruise geometry at attached incidence; select the corresponding reported test points from the series at q = 15, 30 and 60 psf. Retain the 40° flap and the flap-plus-Krueger configurations as separate high-lift challenges. | Chordwise Cp at each measured span station, spanwise sectional normal load derived from the taps, and a derived bending estimate with span interpolation uncertainty. Use identical pressure stations and quadrature on CFD and test data. These data validate pressures; independent force-balance drag is needed to validate total drag. [NASA](https://ntrs.nasa.gov/citations/19960001217) |
| 4. NACA 0015 with 30%-chord plain flap | Reproduce a documented gap/seal configuration; run neutral and positive/negative tabulated small deflections where available. Hold an entire deflection out. | Lift and pitching-moment increments, hinge-moment slope and absolute hinge coefficient with the experiment’s normalizing chord and area. Inspect the pressure/loading aft of hinge where available. Evaluate the absolute error for a near-zero hinge moment. [NACA experiment](https://ntrs.nasa.gov/citations/19930092872) |
| 5. Paired tip change, Whitcomb NASA TN D-8260 | Baseline wing, winglet, and span extension. Match lift and conditions. Start at published conditions within the solver’s demonstrated local-Mach envelope. Use the design Mach 0.78 case after weak-transonic validation if required. | Measured drag and bending increments, pitch increment and configuration ranking. Never transfer a measured benefit directly to the regional wing. For release at regional cruise, repeat on a program baseline/candidate pair against FUN3D and available test evidence. [NASA](https://ntrs.nasa.gov/citations/19760019075) |
| 6. Wing–body and junction | Use DLR-F6 for attached wing–body pressures, forces and matched-lift drag when the relevant Mach range is verified. For low-speed interaction boundaries use the NASA Juncture Flow symmetric-wing series and its increasing incidence. | Separate sectional Cp, forces and body-drag terms. Check whether a region flagged for unreliable strip BL corresponds to the observed separated corner. Treat oil-flow separation size as approximate. [DLR F6 evaluation](https://elib.dlr.de/65162/) · [Juncture Flow data](https://tmbwg.github.io/turbmodels/Other_exp_Data/JunctureFlow_symm/junctureflow_symm_data.html) |
| 7. Power-off T-tail aircraft, NASA TN D-6573 | Baseline, tail-off/on, and relevant control/component configurations at attached incidence. Keep higher incidence as a test of the model’s usable boundary. | Static lift, pitching moment slope, measured stability/control and hinge moments where reported. Compare downwash using the report’s derived definition. Evaluate the tail increment, which can reveal compensating errors in total pitching moment. [NASA](https://ntrs.nasa.gov/citations/19720002382) |
| 8. TU Delft PROWIM-CAMB / PROWIM-TIP | Match propeller installation, rotation, advance ratio J, thrust coefficient, blade setting and available power-off reference. Compare inboard and tip arrangements; use the instrumented experiment for detailed fields. | CAMB provides balance forces/moments and wake total pressure. TIP adds wing taps and velocity fields. Compare powered increments, sectional lift and wake footprint using the same thrust/drag bookkeeping as the experiment. Validate propulsion inputs independently before attributing discrepancies to the wing solver. [CAMB data](https://doi.org/10.4121/0B897FED-E6B2-4922-B2C1-58828BE84DA5) · [TIP data](https://doi.org/10.4121/AA3E1E93-B99F-4786-9862-663DA79F016E) |
| 9. Weak-transonic branch | RAE 2822 Case 6, nominal M = 0.725, Re = 6.5 million, α = 2.92°; then ONERA M6 Test 2308, M = 0.8395, Re = 11.72 million, α = 3.06°. Document tunnel corrections and trailing-edge geometry treatment. | Compare RAE tap Cp, shock position and measured BL profiles/integrals; compare ONERA pressure at seven span stations. A shock captured at one section cannot establish transonic drag accuracy. [RAE 2822](https://www.grc.nasa.gov/WWW/wind/valid/raetaf/raetaf.html) · [ONERA M6](https://www.grc.nasa.gov/WWW/wind/valid/m6wing/m6wing.html) |
| 10. Dynamic derivative branch | Select wind-tunnel forced-oscillation cases with published motion, amplitude, frequency, geometry and phase convention. Match nondimensional rates and reduced frequency. | Compare in-phase and out-of-phase harmonics and the derivative combinations actually identified in the experiment. Pitch oscillation can mix pitch-rate and angle-of-attack-rate terms. Static sweeps provide only static slopes. [NASA forced-oscillation guide](https://ntrs.nasa.gov/citations/20210023569) |

## 5. What counts as passing?

1. **Set the decision tolerance first.** Performance sets the smallest useful drag change at matched lift. Loads sets tolerances on sectional load and root bending. Flight dynamics sets allowable trim/control error from its impact on elevator angle, stability margins or control loads. Use absolute errors where derivatives or coefficients approach zero.
2. **Freeze a prediction before comparison.** Version the solver, geometry, case manifest, settings, correction assumptions and intended outputs. Hold out complete Reynolds-number lines, deflections, power settings or geometry variants. If a holdout is used to tune a closure, reclassify it as development data and assign a fresh holdout.
3. **Publish signed errors and uncertainties.** For a quantity Q, report E = prediction − measurement, experimental uncertainty, numerical uncertainty and input-condition uncertainty. Propagate covariance for correlated inputs and paired increments. Quote coverage assumptions; unknown uncertainty remains unknown. Track errors across the range and report the worst relevant region alongside RMS or median errors. [NIST industrial CFD V&V review](https://nvlpubs.nist.gov/nistpubs/ir/2020/NIST.IR.8298.pdf)
4. **Make the release decision explicit.** One proposed conservative project rule: when the error interval E ± U lies fully inside the engineering tolerance ±T, mark the quantity supported there. A partial overlap is inconclusive; obtain better data, narrow scope or enlarge the decision margin. When the whole interval lies outside, record the failure and investigate. This project rule is distinct from assessing whether model discrepancy is detectable.
5. **Test design ranking directly.** For ΔCD at equal CL compare the predicted change and its sign against the measured change, including lift-interpolation uncertainty. For two tips five counts apart, an example target is ≤1 count numerical sensitivity in the *increment*. If the full uncertainty interval for the difference spans zero, the evidence cannot rank the tips. Report the accompanying root bending and trim change. One drag count is 0.0001 in CD.
6. **Keep operational acceptance separate.** Record geometry setup time, wall time per converged polar, CPU-hours, peak memory, retry rate, and failed points. Compare the new tool with the existing VLM/FlightStream and FUN3D workflows on identical engineering tasks. Accuracy and turnaround both matter for campaign-wide use.

**Example tolerance discussion for the first review.** Suppose the intended load decision requires root bending within 5% on attached cases. If the blind-case discrepancy is 3% and the comparison uncertainty is ±1%, its interval lies inside the proposed band. With uncertainty of ±4% the same nominal error is inconclusive. These numbers illustrate the rule; establish the actual percentage with Loads. For elevator effectiveness, set the tolerance in trim-angle terms: use the local slope to translate an allowable trim angle error into a pitching-moment error at the test point and check against a measured trim/control sweep.

## 6. How FUN3D supplements the rapid solver

- Use exactly the same outer mold line, reference axes, moment origin, deflection signs, reference area/chords, Mach, Reynolds number, trip, wall and propeller operating conditions. Archive the as-tested geometry and elastic shape where relevant. Compare untrimmed forces at matched incidence and performance increments at matched lift or matched trim, as the actual decision requires.
- Build a sparse anchor set around a baseline cruise and climb point, a held-out wingtip or tail change, paired ±β, paired control deflections, and the power settings that alter the ranking. Use an independent FUN3D grid/convergence assessment. Include experiment where available to quantify errors common to both methods.
- Publish raw low-fidelity predictions, raw FUN3D outputs, measured values, and any corrected estimate separately. Where correction is supported, estimate residuals only inside the validated geometry/configuration regime; test corrected predictions on held-out cases. Track uncertainty on baseline and increments separately. Geometry near stall, separated junctions, spoiler wakes, power-off versus windmilling propellers and engine-out asymmetry can change the governing physics.
- Output six-axis coefficients plus the distributed fields required by each user: component pressures and shear, span loads, hinge moments and control-surface loads, transition locations, convergence flags, and evidence class. A solver-to-solver anchor without matching measurements carries the label “FUN3D-correlated.” Integrate surface loads about both the aerodynamic reference and agreed loads stations to check consistency.
- Run analytic and conservation regressions on each solver change, public attached-flow cases on scheduled integration runs, and the full public plus withheld program cases on release candidates. Preserve failures and out-of-range flags in the database export. Reopen affected evidence after wake, transition, force-integration, reference convention or geometry representation changes.

---

# Repository layout and implementation sequence

Use one repository for the reusable C++ solver, Python campaign tools, and public verification and validation problems. Keep program geometry, private FUN3D results, and aircraft database releases in the existing program repositories or controlled data store. Each public or private case uses the same file contract and the same executable. This lets an aerodynamicist reproduce a discrepancy without rewriting the solver setup. The package names, commands and paths below are proposed interfaces.

## Repository at the first aircraft release

```text
aero-solver/
  CMakeLists.txt                   # C++ library, executable and CTest targets
  CMakePresets.json                # reproducible debug and release configurations
  pyproject.toml                   # Python package and aero command
  README.md                        # build, run a verification case, inspect results
  include/aero/
    case.hpp                       # operating point, references and solver settings
    solve.hpp                      # public solve entry point and outcome
  apps/
    aero_solve.cpp                 # read one resolved case and run the C++ solver
  src/
    case/                          # parse, validate and normalize a resolved case
    geometry/                      # tagged surfaces, boundary curves and hinge lines
    mesh/                          # Cartesian hierarchy, cut metrics, coarse–fine faces
    potential/                     # density law, conservative flux, wall/farfield residuals
    wake/                          # oriented lifting sheet, potential jump, Kutta residual
    boundary_layer/                # laminar/turbulent residuals, transition, viscous wake
    coupling/                      # edge extraction, station mapping, wall mass flux
    solver/                        # assemble residual blocks, nonlinear updates, regridding
    loads/                         # surface integration, moments, sectional loads
    io/                            # run manifest, summaries and distributed fields
  python/aeroflow/
    cli.py                         # run, sweep and compare commands
    runner.py                      # invoke the C++ executable and capture run status
    sweep.py                       # expand a design matrix into independent cases
    compare.py                     # align stations/conditions and score observables
    export.py                      # translate released results to downstream table formats
  schemas/
    case.schema.json
    result.schema.json
  tests/
    cpp/                           # local numerical identities and serialization
    python/                        # sweep expansion, coordinate mapping, comparison metrics
    integration/                   # one case through the installed command to its result
  verification/                    # exact solutions and grid-convergence specifications
    cylinder/
    joukowski/
    blasius/
  validation/                      # experiments, data provenance and comparison recipes
    ladson_naca0012/
    somers_nlf0416/
    nasa_semispan_0012/
    naca0015_plain_flap/
  comparisons/                     # optional independent-code runners and result readers
    vortexlattice_jl/
    kratos/
    fun3d/
  docs/
    numerics/
    conventions.md
    validation.md
```

Use these as directories within one C++ library initially. A module earns a public header when an external caller needs the type. Start with one native command-line executable. A Python subprocess can run the same binary on a workstation or through an HPC launcher. Add an in-process Python binding later if profiling identifies process or serialization overhead that matters to optimization.

## Who owns which numerical state?

| Owner | Reads | Produces and owns |
|---|---|---|
| Geometry | Tagged surface, component IDs, trailing-edge pairs, hinge axes, reference convention | Physical surface, orientation and stable surface IDs. Loads and BL stations can be traced to physical locations across volume regrids. |
| Mesh | Geometry and refinement settings | Active control volumes, open areas, cut normals, coarse–fine flux connectivity and embedded-body metrics. Keep AMReX-specific types here and in the numerical kernels that need them. |
| Potential | Mesh, potential, wake-side traces, wall mass flux, freestream | Face mass flux, outer residual and fluid-side surface velocity. It receives a boundary flux without needing the closure that generated it. |
| Lifting wake | Tagged trailing edges and wake mesh, potential traces | Jump unknowns and Kutta residuals. Owns inviscid sheet orientation and downstream connectivity. |
| Boundary layer | Ordered physical stations with edge state, streamtube width, viscosity and trip settings | Momentum/displacement thickness, wall shear, transition state and viscous wake deficit. It can run against a tabulated edge-velocity history in a unit test. |
| Coupling | Station definitions, surface velocity, BL displacement defect and cut-wall metrics | Maps between cut faces and physical stations, including edge interpolation and conservative transfer of displacement mass flux back onto faces. |
| Nonlinear solver | Potential, lifting wake, BL and interface residual blocks | Iteration state, line search, convergence status and the outer solve–estimate–regrid loop. Keep the grid fixed during a nonlinear solve; rebuild interpolation and transfer maps after regridding. |
| Loads | Surface pressure, shear, component IDs, hinge definitions and reference geometry | Component and aircraft forces/moments, hinge moments and sectional loads with axes/units. The simulator exporter consumes these results. |

Two distinctions matter in practice. The lifting wake carries the potential discontinuity and circulation; the viscous wake carries the mass and momentum deficit leaving the boundary layers. The Cartesian mesh describes volume control surfaces; the physical surface describes where the aircraft team wants pressure taps, hinge loads or a section cut. Give each its own representation and an explicit mapping.

For the first coupled implementation, organize around a few callable operations with independent tests: evaluate the outer residual at prescribed wall flux, sample edge states onto BL stations, evaluate the BL residual for given edge states, and map the displacement defect to wall fluxes. The solver driver can use these for a lagged fixed-point iteration and later include their cross derivatives in a coupled Newton solve. The BL equations consequently have one implementation across the two coupling approaches. Test the wall-flux transfer by integrating over a station interval and checking the endpoint difference in displacement mass flow.

## A case from input to engineering output

1. A versioned case specifies geometry and tags, freestream conditions, reference area/span/chord and moment origin, axes, boundary conditions, transition assumptions, grid controls, wake settings and requested outputs. Use a dimensionless 2D case or explicit SI inputs with the corresponding normalization. Declare section force per unit span for 2D.
2. Python expands a sweep into explicit single-point JSON cases. The native executable owns semantic validation, including consistency of Mach, speed, thermodynamic state and Reynolds number if the user supplies redundant values. Both the Python runner and direct native invocation pass the same resolved file.
3. The executable initializes geometry, mesh, wake and station maps. An inviscid operating point uses zero transpiration. A viscous operating point adds the boundary-layer and interaction residuals. Converge, estimate the need for refinement, regrid if needed, and recompute the loads on the final state.
4. Each run gets a unique output directory. Write the final completion record after fields and summaries are available; retain diagnostics for nonconvergence and prevent partial runs from entering an automated sweep as successful points.
5. The run manifest includes case and geometry fingerprints, solver revision, mesh and wake settings, model options, convergence of each residual block, and resulting validity flags. The summary carries coefficients and their reference definitions. Store surface pressure/shear and station histories separately from that small summary. A run's numerical convergence, comparison against FUN3D, and validation against an experiment have separate records.
6. Python aligns predictions to the experimental taps or to the common aircraft axes before comparing. Its exporter produces the baseline and increment tables required by the external Rust simulator. Preserve raw predictions alongside derived increments and identify the baseline case used for every subtraction.

For a campaign, two engineers should be able to run these proposed interfaces against the same binary:

```bash
aero-solve --case verification/cylinder/case.json --out runs/cylinder_001
aero run verification/cylinder/case.json --out runs/cylinder_002
aero compare validation/ladson_naca0012/comparison.json --runs runs/ladson/
```

The native and Python invocations of the cylinder must agree to the documented reproducibility tolerance. The last command compares an existing series of runs to measured data; it should identify any missing or failed operating point.

## One validation directory per experiment

```text
validation/ladson_naca0012/
  README.md                        # source, tunnel assumptions, geometry and trip details
  data_manifest.json               # dataset edition, table/figure, units, hash and retrieval
  reference/                       # small permitted tables or a pointer to controlled data
  cases/                           # operating points with explicit Mach, Re and trip
  comparison.json                  # observables, matched-lift rule, tolerances and holdouts
```

Keep experiment-specific choices here. Put reusable interpolation, error metrics and plotting in the Python package. Independent calculations from Kratos, VortexLattice.jl and FUN3D belong in the comparison workflow with their own solver revision and settings. Store the FUN3D adapter and common conventions in this repository, and reference program CFD solutions by immutable dataset IDs. Public experimental cases remain runnable without program files or any optional comparator installed.

For loads, compare CFD pressures sampled at measured tap locations and integrate both datasets with the same quadrature. For performance, compare profile or aircraft drag at matched lift. For control surfaces, preserve hinge axis and coefficient normalization. These choices belong in the comparison recipe so a new solver revision is judged against the same engineering quantity.

## What to land in the first three pull requests

| Increment | Files and behavior | Evidence to merge |
|---|---|---|
| **1. Single-case execution** | CMake build, small case/result contract, native driver, Cartesian mesh and inviscid potential operator sufficient for the cylinder, pressure recovery and loads integration. Add the Python runner only once the binary works directly. | Run the cylinder through the installed entry point. Record surface pressure error and pressure drag across three mesh levels and a fractional-cell translation. |
| **2. First lifting solution** | Sharp trailing-edge tags, wake jump, discrete Kutta condition, coarse–fine face flux and Joukowski case. Add the optional Kratos comparator. | Pressure-integrated lift agrees with circulation lift; document wake-cut and farfield sensitivity. Reproduce this result through Python and the native command. |
| **3. First viscous polar** | BL station state and similarity tests, fixed transition, viscous wake, wall-flux mapping and two-way driver. Add the Ladson comparison, matched-lift scoring and failure reporting. | Recover the analytic plate solution and displacement-flux balance. Freeze the predicted fixed-trip polar, compare to the tunnel measurements and report disagreement and uncertainty. |

Open three-dimensional, natural-transition, powered-flow, and simulator-export work as their prerequisite results become available. Keep the repository tree above as the target layout; create directories as the corresponding implementation lands.


---

# Before the first implementation

**Start with the cylinder, but make the backend decision on a lifting airfoil.** The first engineering use is a power-off, matched-lift wing trade. Its accuracy depends on surface velocity, viscous drag and span loading. A fast cylinder solution establishes only part of that chain. The following decisions narrow the first implementation while preserving the aircraft-level objective.

| Issue | Proposed decision | First executable check |
|---|---|---|
| Aircraft and flow conventions | Keep the program geometry convention of +X aft and +Y to starboard. Explicitly define +Z, handedness, freestream velocity in body axes, lift/drag directions, positive moments, and the transformation into the simulator convention. Keep 2D loads per unit span and record the moment origin. | Independently calculate the moment of a known point force about two reference points. In a symmetric lifting case run paired positive/negative incidences; check lift sign, drag parity and the direction of wake circulation. For asymmetric cases repeat with paired sideslips on the full geometry. |
| Incompressible reference state | Make incompressible flow an explicit physics setting. For dimensional runs provide a finite reference speed and density for dynamic pressure. Treat a Mach-zero coordinate used to extend simulator tables as an export convention. | Reproduce cylinder pressure coefficients in incompressible mode and approach them in a low-Mach compressible sweep. A genuinely stationary freestream cannot normalize aerodynamic coefficients by freestream dynamic pressure. |
| Boundary-value problem | For the 2D subsonic prototype choose total or perturbation potential explicitly, prescribe the farfield and body conditions, and specify how circulation enters the farfield for lift. A Dirichlet condition fixes the additive constant; an all-Neumann configuration needs a reference potential and compatible net flux. Document the sign of the potential jump and both wall normals. | Use the analytic potential at the outer boundary for the first cylinder verification. Then exercise the production farfield and vary its extent independently. Apply a smooth prescribed displacement flux before implementing the BL closure; compare the integrated imposed flux with the expected mass-defect change. |
| Geometry and wake representation | Support a sharp, tagged 2D trailing edge first; specify how duplicate points, open contours and finite-thickness edges are detected. Keep physical geometry IDs stable across mesh changes. Test a real exported program airfoil alongside the analytic geometry for topology only. | Sweep fractional-cell positions across both mesh directions and put a coarse–fine boundary across the wake. Record unsupported topology, reconstructed surface speed, lift and spurious drag. A mesh can have multiple disconnected fluid fragments in one indexed cell, a documented limitation of the proposed AMReX EB representation. [AMReX embedded boundaries](https://amrex-codes.github.io/amrex/docs_html/EB_Chapter.html) |
| Reference result and value to the team | Freeze one analytic cylinder and one lifting Joukowski definition with independent reference values. Select one existing wingtip or twist comparison and reserve its results for a blind prediction later. Record the existing workflow's setup time and wall time for a converged polar on declared hardware. | Track surface-pressure error, pressure-integrated lift versus circulation lift, spurious drag and mesh-placement sensitivity on three systematically refined meshes. Record the quantities and tolerances before examining the holdout. For the aircraft trade, also compare root bending and trim change at matched lift. [NASA grid convergence](https://www.grc.nasa.gov/www/wind/valid/tutorial/spatconv.html) |

**Work that can proceed immediately.** Implement the native CPU case runner, constant-density outer residual and analytic cylinder comparison. In parallel, prepare the lifting-airfoil reference, document conventions and recover the existing wing-trade baseline. A small published pressure-error table and repeatable run command are the first deliverables. Introduce boundary-layer coupling after edge velocity converges. Use the sharp-edge, wake-crossing experiment to decide whether to invest further in the custom Cartesian backend or use Kratos as an interim outer-flow solver. GPU work, a public plugin interface and an in-process Python binding can wait for measurements of the actual campaign bottleneck.


## Surface mesh input from Pointwise and OpenVSP

Use an externally generated, tagged aircraft outer mold line (OML) as the input to the three-dimensional solver. Pointwise is the proposed path for CAD-derived program geometry and FUN3D correlation. OpenVSP CFD Mesh is the proposed path for rapid parametric configurations. VSPAERO can analyze the same OpenVSP configuration independently. The common solver generates its Cartesian volume grid, cut faces, boundary-layer stations and lifting wakes from the imported wetted surface and declared feature curves.

| Source | Initial reader and export settings | Metadata to retain |
|---|---|---|
| Pointwise | Target tagged AFLR UGRID boundary triangles/quads. Start with a surface export from the installed Pointwise version, or extract named aircraft wall faces from an existing FUN3D UGRID. The latter path can reuse the exact surface coordinates from a RANS comparison. Select aircraft faces explicitly; a FUN3D grid may also include symmetry, farfield or other non-aircraft boundaries. Pin the supported encoding against a representative file. | Boundary IDs mapped to named Pointwise domains or FUN3D families from a companion map when available. Preserve original face IDs through quad triangulation so loads can be aggregated back to source faces. [Pointwise UGRID](https://www.cadence.com/doc/user-manual/file/export/cae/ugrid.html) · [Pointwise boundary conditions](https://www.cadence.com/doc/user-manual/cae/set-boundary-conditions.html) |
| OpenVSP | Use CFD Mesh on the thick, intersected OML; export Cart3D TRI and the TKEY tag key. Include the control subsurface intersections when those regions need separate loads. For the first full-model cases, turn off wake and farfield surface export. Keep the camber/plate representation for the separate VLM comparison. | Map triangle tags through TKEY to component/surface/subsurface names. Record geometry revision, selected set, configuration and meshing settings. [OpenVSP export settings](https://openvsp.org/help_docs/latest/CFDMesh.html) · [NASA geometry representations](https://www.nasa.gov/reference/openvsp-comp-geom/) |

**Physical features.** Normalize each input into the same points, oriented triangles and named face patches. Add a small feature manifest for units, axes, symmetry, ordered shedding-edge polylines with upper/lower adjacency, and signed hinge axes where hinge moments are requested. Resolve named geometry features to ordered mesh entities for each export; node numbers may change after remeshing. A tag marking an elevator footprint supports integration over that region. A deflected-elevator analysis also requires the deflected geometry and an explicit treatment of its gap or seal.

**First import comparison.** Export one common finite-wing OML through both routes with a tagged control surface. Check span, chord, wetted area by patch, normals, closure and shedding-edge endpoints, allowing for independent tessellation. Overlay the imported feature curves on the surfaces. Apply the same prescribed nonuniform pressure distribution, compare component force and hinge moment, and only then compare computed spanload and lift at a common incidence. Track surface tessellation independently of Cartesian refinement. Intentional symmetry cuts and blunt trailing edges need declared treatment; report unexpected open edges, nonmanifold edges and missing feature associations.

**Implementation order.** Retain analytic curves for the first 2D cylinder and Joukowski tests. Add one reader as soon as a representative export is available, then implement the second against the same in-memory surface and acceptance case. Prefer the Pointwise/FUN3D surface when a paired aircraft comparison is available and OpenVSP TRI/TKEY when the first geometry is parametric. These are proposed interfaces; the two program exports still need a round-trip check on representative files.
