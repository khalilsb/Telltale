#pragma once
#include "aero/viscous_wake.hpp"
#include <nlohmann/json.hpp>

namespace aero {
inline nlohmann::json wake_report(LayerExit upper, LayerExit lower,
                                  double density, double freestream, double area,
                                  std::span<const double> speeds={},double ds=0,double decay=0,
                                  double transport_nu=0,std::optional<double> inlet_shear=std::nullopt) {
    const auto w = join_wake(upper,lower,density);
    const double cd = extrapolated_wake_drag(w,freestream,area);
    const double force_scale = 0.5*density*freestream*freestream*area;
    nlohmann::json report={{"method","squire_young_at_trailing_edge"},{"unit_span",true},
            {"density",density},{"freestream_speed",freestream},{"reference_area",area},
            {"upper_edge_speed",upper.speed},{"lower_edge_speed",lower.speed},
            {"inlet",{{"edge_speed",w.speed},{"momentum_thickness",w.momentum},
                      {"displacement_thickness",w.displacement},{"shape_factor",w.shape()},
                      {"mass_defect",w.mass_defect},{"momentum_defect",w.momentum_defect}}},
            {"mass_defect_residual",density*w.speed*w.displacement-w.mass_defect},
            {"momentum_defect_residual",density*w.speed*w.speed*w.momentum-w.momentum_defect},
            {"inlet_momentum_coefficient",w.momentum_defect/force_scale},
            {"drag_wake_momentum",cd}};
    if (!speeds.empty()) {
        auto rows=nlohmann::json::array();
        double mass=w.mass_defect;
        auto append=[&](const WakeInlet& p) {
            rows.push_back({{"s",ds*(rows.size()+1)},{"edge_speed",p.speed},
                {"momentum_thickness",p.momentum},{"displacement_thickness",p.displacement},
                {"shape_factor",p.shape()},{"mass_defect",p.mass_defect},
                {"momentum_defect",p.momentum_defect},
                {"target_normal_speed",(p.mass_defect-mass)/(density*ds)},
                {"drag_extrapolated",extrapolated_wake_drag(p,freestream,area)}});
            mass=p.mass_defect;
        };
        auto& downstream=report["downstream"];
        if (transport_nu!=0) {
            auto properties=[](const TransportStation& state) {
                return nlohmann::json{{"energy_shape",state.energy_shape},
                    {"shear_coefficient",state.shear_coefficient},{"dissipation_ratio",state.dissipation}};
            };
            const auto states=transport_wake(w,speeds,ds,transport_nu,density,inlet_shear);
            report["inlet"].update(properties(states.front()));
            for (std::size_t i=1;i<states.size();++i) {
                append(states[i].flow);
                rows.back().update(properties(states[i]));
            }
            downstream={{"method","energy_shear_lag"},{"kinematic_viscosity",transport_nu},
                        {"shear_initialization",inlet_shear?"surface_match":"joined_equilibrium"}};
        } else {
            for (const auto& p:march_wake(w,speeds,ds,decay,density)) append(p);
            downstream={{"method","prescribed_shape_decay"},{"decay_length",decay}};
        }
        downstream["spacing"]=ds;
        downstream["stations"]=std::move(rows);
    }
    return report;
}
}
