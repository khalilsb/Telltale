#pragma once
#include <span>
#include <optional>
#include <vector>

namespace aero {
// Positive downstream speeds and dimensional thicknesses at a sharp edge.
struct LayerExit {
    double speed, momentum, displacement;
};

// Per-unit-span defects in the thin, locally parallel wake approximation.
// No circulation or potential jump is stored in this state.
struct WakeInlet {
    double speed, momentum, displacement;
    double mass_defect, momentum_defect;
    double shape() const { return displacement/momentum; }
};

WakeInlet join_wake(LayerExit upper, LayerExit lower, double density);

// Incompressible Squire-Young estimate from the inlet. Reference area is
// the section reference area per unit span (normally chord).
double extrapolated_wake_drag(const WakeInlet& wake, double freestream, double area);

// Straight, shear-free verification wake. Samples exclude the joined inlet.
// H-1 follows a prescribed inverse-square-root decay over a dimensional scale.
std::vector<WakeInlet> march_wake(const WakeInlet& inlet, std::span<const double> speeds,
                                  double spacing, double decay_length, double density);

struct TransportStation {
    WakeInlet flow;
    double energy_shape, shear_coefficient, dissipation; // H*, c_tau, 2 c_D/H*
};

double matched_shear(double theta_u,double ct_u,double theta_l,double ct_l);

// Turbulent, incompressible sharp-edge wake. Includes the inlet as row zero.
// With no surface shear supplied, initialize at joined equilibrium.
std::vector<TransportStation> transport_wake(const WakeInlet& inlet,
    std::span<const double> speeds, double spacing, double nu, double density,
    std::optional<double> inlet_shear=std::nullopt);
}
