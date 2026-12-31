cmake_minimum_required(VERSION 3.20)
project(Telltale LANGUAGES CXX)
add_library(aeroflow src/potential.cpp src/transpiration.cpp src/cut_graph.cpp
  src/cylinder.cpp src/airfoil.cpp src/laminar.cpp src/difference_layer.cpp src/fixed_trip.cpp src/transition.cpp src/viscous_wake.cpp
  src/wake_transport.cpp src/wing.cpp src/section.cpp src/wing_layer.cpp src/coupled_section.cpp src/coupled_wing.cpp src/aircraft.cpp
  src/slipstream.cpp)
# Refined grids need a 2D AMReX with embedded boundaries and linear solvers.
option(TELLTALE_AMREX "Build the refined grid on AMReX" OFF)
if(TELLTALE_AMREX)
  find_package(AMReX 26.12 REQUIRED COMPONENTS 2D EB LSOLVERS)
  target_sources(aeroflow PRIVATE src/nested_grid_amrex.cpp)
  target_link_libraries(aeroflow PRIVATE AMReX::amrex)
else()
  target_sources(aeroflow PRIVATE src/nested_grid_none.cpp)
endif()
target_compile_features(aeroflow PUBLIC cxx_std_20)
target_include_directories(aeroflow PUBLIC include)
find_package(Threads REQUIRED)
target_link_libraries(aeroflow PUBLIC Threads::Threads)
add_executable(aero-verify apps/verify.cpp)
target_link_libraries(aero-verify PRIVATE aeroflow)
find_path(NLOHMANN_INCLUDE_DIR nlohmann/json.hpp
  HINTS "$ENV{CONDA_PREFIX}/Library/include" REQUIRED)
target_include_directories(aero-verify PRIVATE "${NLOHMANN_INCLUDE_DIR}")
add_executable(aero-solve apps/aero_solve.cpp)
target_include_directories(aero-solve PRIVATE "${NLOHMANN_INCLUDE_DIR}")
target_link_libraries(aero-solve PRIVATE aeroflow)
add_executable(aero-wing apps/aero_wing.cpp)
target_include_directories(aero-wing PRIVATE "${NLOHMANN_INCLUDE_DIR}")
target_link_libraries(aero-wing PRIVATE aeroflow)
add_executable(aero-aircraft apps/aero_aircraft.cpp)
target_include_directories(aero-aircraft PRIVATE "${NLOHMANN_INCLUDE_DIR}")
target_link_libraries(aero-aircraft PRIVATE aeroflow)
include(CTest)
if(BUILD_TESTING)
  add_executable(test-laminar tests/cpp/laminar.cpp)
  target_link_libraries(test-laminar PRIVATE aeroflow)
  add_test(NAME thwaites-reference COMMAND test-laminar)
  add_executable(test-fixed-trip tests/cpp/fixed_trip.cpp)
  target_link_libraries(test-fixed-trip PRIVATE aeroflow)
  add_test(NAME fixed-trip-interface COMMAND test-fixed-trip)
  add_executable(test-transition tests/cpp/transition.cpp)
  target_link_libraries(test-transition PRIVATE aeroflow)
  add_test(NAME transition-onset COMMAND test-transition)
  add_executable(test-difference-layer tests/cpp/difference_layer.cpp)
  target_link_libraries(test-difference-layer PRIVATE aeroflow)
  add_test(NAME difference-layer COMMAND test-difference-layer)
  add_executable(test-viscous-wake tests/cpp/viscous_wake.cpp)
  target_link_libraries(test-viscous-wake PRIVATE aeroflow)
  add_test(NAME viscous-wake-inlet COMMAND test-viscous-wake)
  add_test(NAME manufactured-flow COMMAND aero-verify)
  add_executable(test-transpiration tests/cpp/transpiration.cpp)
  target_link_libraries(test-transpiration PRIVATE aeroflow)
  add_test(NAME conservative-transpiration COMMAND test-transpiration)
  add_executable(test-wing tests/cpp/wing.cpp)
  target_link_libraries(test-wing PRIVATE aeroflow)
  add_test(NAME vortex-lattice COMMAND test-wing)
  add_executable(test-aircraft tests/cpp/aircraft.cpp)
  target_link_libraries(test-aircraft PRIVATE aeroflow)
  add_test(NAME several-surfaces COMMAND test-aircraft)
  add_executable(test-slipstream tests/cpp/slipstream.cpp)
  target_link_libraries(test-slipstream PRIVATE aeroflow)
  add_test(NAME slipstream-edge COMMAND test-slipstream)
  find_package(Python3 QUIET COMPONENTS Interpreter)
  if(Python3_Interpreter_FOUND)
    add_test(NAME manufactured-order COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/verification/manufactured/order.py" $<TARGET_FILE:aero-verify>)
    add_test(NAME manufactured-python-residual COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/verification/manufactured/check_native.py" $<TARGET_FILE:aero-verify>)
    add_test(NAME surface-energy-transport COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/verification/attached/surface_transport.py" $<TARGET_FILE:aero-verify>)
    add_test(NAME wake-energy-transport COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/verification/joukowski/wake_transport.py" $<TARGET_FILE:aero-verify>)
    add_test(NAME downstream-wake COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/verification/joukowski/downstream_wake.py" $<TARGET_FILE:aero-solve>)
    add_test(NAME joukowski-field COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/verification/joukowski/field.py" --solve $<TARGET_FILE:aero-solve>)
    add_test(NAME transition-refinement COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/verification/attached/transition.py" $<TARGET_FILE:aero-verify>)
    add_test(NAME attached-channel COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/verification/attached/channel.py" $<TARGET_FILE:aero-verify>)
    add_test(NAME falkner-skan COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/verification/attached/similarity.py" $<TARGET_FILE:aero-verify>)
    add_test(NAME envelope-amplification COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/verification/attached/envelope.py" $<TARGET_FILE:aero-verify>)
    add_test(NAME joukowski-free-transition COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/verification/joukowski/free_transition.py" $<TARGET_FILE:aero-solve>)
    add_test(NAME transition-prediction COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/verification/joukowski/transition_prediction.py"
      $<TARGET_FILE:aero-solve> $<TARGET_FILE:aero-verify>)
    add_test(NAME falkner-skan-table COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/verification/attached/falkner_skan_table.py"
      --check "${CMAKE_CURRENT_SOURCE_DIR}/src/falkner_skan_table.hpp")
    add_test(NAME joukowski-fixed-trip COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/verification/joukowski/tripped.py" $<TARGET_FILE:aero-solve> $<TARGET_FILE:aero-verify> --quick)
    add_test(NAME moving-endpoint-flux COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/verification/manufactured/endpoint_flux.py" $<TARGET_FILE:aero-verify>)
    add_test(NAME joukowski-prescribed-flux COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/verification/joukowski/prescribed_flux.py" $<TARGET_FILE:aero-solve>)
    add_test(NAME joukowski-one-way-laminar COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/verification/joukowski/laminar.py" $<TARGET_FILE:aero-solve>)
    add_test(NAME joukowski-wall-reconstruction COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/verification/joukowski/reconstruction.py" $<TARGET_FILE:aero-solve>)
    add_test(NAME joukowski-focal-nose COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/verification/joukowski/focal_nose.py" --solve $<TARGET_FILE:aero-solve>)
    add_test(NAME karman-trefftz-points COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/verification/airfoil/karman_trefftz.py" $<TARGET_FILE:aero-solve>)
    add_test(NAME coordinate-import COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/verification/airfoil/coordinate_import.py" $<TARGET_FILE:aero-solve>)
    add_test(NAME naca0012-panel COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/verification/airfoil/naca0012.py" $<TARGET_FILE:aero-solve>)
    add_test(NAME naca0012-ladson COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/verification/airfoil/ladson.py" $<TARGET_FILE:aero-solve>)
    add_test(NAME naca0012-ladson-held-back COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/verification/airfoil/ladson.py" $<TARGET_FILE:aero-solve> --held-back)
    add_test(NAME naca0012-ladson-free-transition COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/verification/airfoil/ladson.py" $<TARGET_FILE:aero-solve> --free-transition)
    add_test(NAME naca0012-ladson-free-transition-finite-difference COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/verification/airfoil/ladson.py" $<TARGET_FILE:aero-solve> --free-transition
      --shape finite_difference)
    add_test(NAME edge-sources COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/verification/airfoil/edge_sources.py" $<TARGET_FILE:aero-solve>)
    add_test(NAME coupled-sharp-edge COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/verification/airfoil/coupled.py" $<TARGET_FILE:aero-solve> --quick)
    add_test(NAME naca0012-xfoil COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/verification/airfoil/naca0012_xfoil.py" $<TARGET_FILE:aero-verify> $<TARGET_FILE:aero-wing>)
    add_test(NAME naca0012-xfoil-finite-difference COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/verification/airfoil/naca0012_xfoil.py" $<TARGET_FILE:aero-verify> $<TARGET_FILE:aero-wing>
      --shape finite_difference)
    add_test(NAME laminar-reference COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/verification/attached/laminar_reference.py")
    add_test(NAME two-equation-reference COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/verification/attached/two_equation_reference.py")
    add_test(NAME transition-shape-rules COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/verification/airfoil/shape_rules.py" $<TARGET_FILE:aero-verify>)
    add_test(NAME nlf0416-brackets COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/verification/airfoil/tp1861_fig9.py" --check)
    add_test(NAME nlf0416-transition COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/verification/airfoil/nlf0416.py" $<TARGET_FILE:aero-verify>)
    add_test(NAME nlf0416-transition-held-back COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/verification/airfoil/nlf0416.py" $<TARGET_FILE:aero-verify> --held-back)
    add_test(NAME nlf0416-transition-finite-difference COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/verification/airfoil/nlf0416.py" $<TARGET_FILE:aero-verify> --shape finite_difference)
    add_test(NAME nlf0416-transition-held-back-finite-difference COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/verification/airfoil/nlf0416.py" $<TARGET_FILE:aero-verify> --held-back
      --shape finite_difference)
    add_test(NAME nlf0416-cut-cells COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/verification/airfoil/nlf0416_surface.py" $<TARGET_FILE:aero-solve>
      $<TARGET_FILE:aero-verify>)
    add_test(NAME nlf0416-coupled COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/verification/airfoil/nlf0416_coupled.py" $<TARGET_FILE:aero-solve> --quick)
    add_test(NAME wing-lifting-line COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/verification/wing/lifting_line.py" $<TARGET_FILE:aero-wing>)
    add_test(NAME semispan-wing COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/verification/wing/semispan.py" $<TARGET_FILE:aero-wing>)
    add_test(NAME semispan-wing-held-back COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/verification/wing/semispan.py" $<TARGET_FILE:aero-wing> --held-back)
    add_test(NAME semispan-wing-coupled COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/verification/wing/semispan.py" $<TARGET_FILE:aero-wing> --coupled)
    add_test(NAME semispan-wing-thick COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/verification/wing/semispan.py" $<TARGET_FILE:aero-wing> --thick)
    add_test(NAME wing-mach COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/verification/wing/mach.py" $<TARGET_FILE:aero-wing>)
    add_test(NAME wing-varying COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/verification/wing/varying.py" $<TARGET_FILE:aero-wing> $<TARGET_FILE:aero-verify>)
    add_test(NAME aircraft-surfaces COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/verification/aircraft/surfaces.py" $<TARGET_FILE:aero-aircraft> $<TARGET_FILE:aero-wing>)
    add_test(NAME aircraft-stability COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/verification/aircraft/stability.py" $<TARGET_FILE:aero-aircraft> $<TARGET_FILE:aero-wing>)
    add_test(NAME wing-camber COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/verification/wing/camber.py" $<TARGET_FILE:aero-wing>)
    add_test(NAME wing-thickness COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/verification/wing/thickness.py" $<TARGET_FILE:aero-wing> $<TARGET_FILE:aero-verify>)
    add_test(NAME wing-strips COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/verification/wing/strips.py" $<TARGET_FILE:aero-wing> $<TARGET_FILE:aero-verify>)
    add_test(NAME wing-coupled COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/verification/wing/coupled_wing.py" $<TARGET_FILE:aero-wing> $<TARGET_FILE:aero-verify> --quick)
    add_test(NAME wing-slipstream COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/verification/wing/slipstream.py" $<TARGET_FILE:aero-wing>)
    add_test(NAME wing-prowim COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/verification/wing/prowim.py" $<TARGET_FILE:aero-wing>)
    add_test(NAME wing-tn1270 COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/verification/wing/tn1270.py" $<TARGET_FILE:aero-wing>)
    add_test(NAME wing-coupled-start COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/verification/wing/coupled_start.py" $<TARGET_FILE:aero-verify>)
    add_test(NAME wing-section-slope COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/verification/wing/section_slope.py" $<TARGET_FILE:aero-verify>)
    add_test(NAME wing-section-drag COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/verification/wing/section_drag.py" $<TARGET_FILE:aero-verify>)
    add_test(NAME wing-section-drag-230 COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/verification/wing/section_drag_230.py" $<TARGET_FILE:aero-verify>)
    add_test(NAME wing-one-answer COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/verification/wing/one_answer.py" $<TARGET_FILE:aero-verify>)
    add_test(NAME wing-section-xfoil COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/verification/wing/section_xfoil.py" $<TARGET_FILE:aero-verify>)
    add_test(NAME joukowski-lift COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/verification/joukowski/sweep.py" $<TARGET_FILE:aero-solve>)
    if(TELLTALE_AMREX)
      add_test(NAME refined-region COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_CURRENT_SOURCE_DIR}/verification/airfoil/refined_grid.py" $<TARGET_FILE:aero-solve>)
      add_test(NAME nlf0416-refined COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_CURRENT_SOURCE_DIR}/verification/airfoil/nlf0416_refined.py" $<TARGET_FILE:aero-solve> --quick)
      set_tests_properties(refined-region PROPERTIES COST 34 TIMEOUT 3600 PROCESSORS 4)
      set_tests_properties(nlf0416-refined PROPERTIES COST 94 TIMEOUT 3600 PROCESSORS 4)
    endif()
    add_test(NAME cylinder-refinement COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/verification/cylinder/sweep.py" $<TARGET_FILE:aero-solve>)

    # For `ctest -j` (aero verify --jobs). PROCESSORS reserves the workers a script
    # runs at once (its thread or process pool, or the threads of aero-wing's strip
    # layers), so parallel tests do not oversubscribe the machine. COST, the serial
    # seconds of the slow tests on the development laptop, starts the longest first
    # on a build with no timing history; ctest keeps its own afterwards. TIMEOUT
    # lifts the 1500 s default for tests that slow down when the machine is shared.
    set_tests_properties(edge-sources wing-coupled semispan-wing-coupled semispan-wing-thick wing-tn1270 wing-coupled-start
      wing-section-slope wing-section-drag wing-section-drag-230 wing-one-answer wing-section-xfoil PROPERTIES PROCESSORS 8)
    set_tests_properties(naca0012-ladson naca0012-ladson-held-back coupled-sharp-edge
      naca0012-ladson-free-transition naca0012-ladson-free-transition-finite-difference
      nlf0416-cut-cells nlf0416-coupled transition-shape-rules joukowski-focal-nose
      wing-strips naca0012-xfoil naca0012-xfoil-finite-difference naca0012-panel karman-trefftz-points
      semispan-wing semispan-wing-held-back envelope-amplification wing-lifting-line
      wing-thickness PROPERTIES PROCESSORS 4)
    set_tests_properties(transition-prediction PROPERTIES PROCESSORS 3)
    set_tests_properties(joukowski-fixed-trip two-equation-reference PROPERTIES PROCESSORS 2)
    set_tests_properties(nlf0416-transition nlf0416-transition-held-back nlf0416-transition-finite-difference
      nlf0416-transition-held-back-finite-difference PROPERTIES PROCESSORS 8)
    set_tests_properties(edge-sources transition-shape-rules nlf0416-cut-cells naca0012-ladson-free-transition
      transition-prediction naca0012-ladson-free-transition-finite-difference wing-strips
      naca0012-xfoil-finite-difference semispan-wing-held-back coupled-sharp-edge wing-coupled
      semispan-wing-coupled semispan-wing-thick wing-thickness wing-slipstream wing-prowim wing-tn1270 wing-coupled-start
      wing-one-answer PROPERTIES TIMEOUT 3600)
    foreach(cost IN ITEMS wing-prowim:980 wing-tn1270:900 wing-coupled-start:200 naca0012-ladson-free-transition:283
        naca0012-ladson-free-transition-finite-difference:230 nlf0416-cut-cells:182
        wing-slipstream:187 semispan-wing-thick:152 semispan-wing-coupled:134 edge-sources:129 naca0012-ladson-held-back:114 wing-strips:87
        coupled-sharp-edge:85 wing-thickness:82 coordinate-import:75 transition-prediction:58
        semispan-wing-held-back:55 nlf0416-coupled:43 naca0012-ladson:32 wing-section-slope:32
        wing-section-xfoil:90 wing-section-drag:120 wing-section-drag-230:200 wing-one-answer:300
        nlf0416-transition-finite-difference:29 nlf0416-transition-held-back-finite-difference:28
        envelope-amplification:26 naca0012-xfoil-finite-difference:26 karman-trefftz-points:26
        transition-shape-rules:26 nlf0416-brackets:25)
      string(REPLACE ":" ";" cost "${cost}")
      list(GET cost 0 name)
      list(GET cost 1 seconds)
      set_tests_properties(${name} PROPERTIES COST ${seconds})
    endforeach()
  endif()
endif()
