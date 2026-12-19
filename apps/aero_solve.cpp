#include "aero/cylinder.hpp"
#include "aero/airfoil.hpp"
#include "aero/laminar.hpp"
#include "aero/fixed_trip.hpp"
#include "aero/transition.hpp"
#include "wake_io.hpp"
#include <nlohmann/json.hpp>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <numbers>
#include <sstream>
#include <stdexcept>
#include <string_view>

namespace fs = std::filesystem;
using json = nlohmann::json;
namespace {
bool supported(const std::string& kind,const std::string& farfield) {
    if(kind=="analytic_cylinder") return farfield=="analytic" || farfield=="uniform_dirichlet";
    const bool truncated=farfield=="free_air" || farfield=="uniform_plus_circulation";
    return (kind=="symmetric_joukowski" && (truncated || farfield=="analytic")) ||
           (kind=="airfoil_points" && truncated);
}
aero::EmbeddedCase read_case(const json& j) {
    const auto &phys=j.at("physics"), &g=j.at("geometry"), &grid=j.at("grid"),
               &d=j.at("domain"), &f=j.at("freestream"), &r=j.at("reference"), &s=j.at("solver");
    if(j.at("schema_version")!="1.0" || j.at("dimension")!=2 ||
       phys.at("flow_model")!="incompressible_potential" || phys.at("viscous_interaction")!=false ||
       r.at("force_per_unit_span")!=true || !supported(g.at("kind"),d.at("farfield")))
        throw std::invalid_argument("expected a supported version 1.0 inviscid incompressible 2D case");
    auto cells=grid.at("cells").get<std::array<int,2>>();
    const auto shift=grid.at("translation_fraction").get<aero::Point>();
    aero::EmbeddedCase c{cells[0],cells[1],s.at("max_iterations"),d.at("lower"),d.at("upper"),
        g.at("center"),r.at("moment_origin"),f.at("speed"),f.at("density"),
        f.at("angle_of_attack_deg").get<double>()*std::numbers::pi/180,r.at("area"),
        r.at("length"),s.at("nonlinear_tolerance"),s.at("mass_balance_tolerance"),
        d.at("farfield")=="analytic"};
    for(int axis=0;axis<2;++axis) {
        if(cells[axis]<8) throw std::invalid_argument("need at least eight cells per direction");
        c.center[axis]+=shift[axis]*(c.upper[axis]-c.lower[axis])/cells[axis];
    }
    return c;
}
void write_json(const fs::path& file,const json& data) {
    std::ofstream stream(file);
    stream.exceptions(std::ios::badbit|std::ios::failbit);
    stream << data.dump(2) << '\n';
    stream.close();
}
void write_layer(const fs::path& out,const aero::AirfoilLayer& bl,double nu,int stride,
                 const std::string& stem="boundary_layer") {
    std::ofstream csv(out/(stem+".csv"));
    csv.exceptions(std::ios::badbit|std::ios::failbit);
    csv << "branch,s,contour_arc,edge_speed,momentum_thickness,lambda,displacement_thickness\n"
        << std::setprecision(17);
    json summary={{"method","one_way_thwaites"},{"kinematic_viscosity",nu},{"station_stride",stride},
                  {"stagnation",bl.stagnation},{"stagnation_contour_arc",bl.stagnation_arc}};
    auto write=[&](const char* name,const aero::LaminarBranch& branch,double sign) {
        int unavailable=0;
        for(const auto& point:branch.states) {
            csv << name << ',' << point.s << ',' << bl.stagnation_arc+sign*point.s << ','
                << point.speed << ',' << point.momentum << ',' << point.lambda << ',';
            if(point.displacement) csv << *point.displacement; else ++unavailable;
            csv << '\n';
        }
        summary[name]={{"termination",branch.separated?"separation_criterion":"last_surface_station"},
                       {"end_s",branch.states.back().s},{"stations",branch.states.size()},
                       {"displacement_outside_fit_count",unavailable}};
    };
    write("upper",bl.upper,-1);
    write("lower",bl.lower,1);
    csv.close();
    write_json(out/(stem+".json"),summary);
}
void write_fixed_trip(const fs::path& out,const aero::FixedTripLayer& bl,double nu,int stride,
                      double trip_fraction,double trip_x,double length,double density,double transition_length) {
    std::ofstream csv(out/"boundary_layer.csv");
    csv.exceptions(std::ios::badbit|std::ios::failbit);
    csv << "branch,s,contour_arc,edge_speed,momentum_thickness,displacement_thickness,"
           "shape_factor,cf,regime,intermittency,energy_shape,shear_coefficient\n" << std::setprecision(17);
    json summary={{"method","one_way_fixed_trip"},{"kinematic_viscosity",nu},{"station_stride",stride},
                  {"transition_length_over_c",transition_length},
                  {"stagnation",bl.stagnation},
                  {"stagnation_contour_arc",bl.stagnation_arc},{"end_speed","extrapolated"}};
    if (trip_x>0) summary["trip_x_over_c"]=trip_x;
    else summary["trip_s_over_c"]=trip_fraction;
    summary["turbulent_model"]=bl.upper.back().shear_coefficient?"energy_shear_lag":"head";
    auto write=[&](const char* name,const auto& branch,double sign) {
        for(const auto& p:branch) {
            csv << name << ',' << p.s << ',' << bl.stagnation_arc+sign*p.s << ',' << p.speed << ','
                << p.momentum << ',' << p.displacement << ',' << p.shape << ',';
            if(p.cf) csv << *p.cf;
            csv << ',' << (p.turbulent?"turbulent":p.intermittency>0?"transition":"laminar")
                << ',' << p.intermittency << ',';
            if (p.energy_shape) csv << *p.energy_shape;
            csv << ',';
            if (p.shear_coefficient) csv << *p.shear_coefficient;
            csv << '\n';
        }
        const auto& te=branch.back();
        summary[name]={{"termination","trailing_edge"},{"stations",branch.size()},{"end_s",te.s},
                       {"trip_s_over_c",(sign<0?bl.trip.upper:bl.trip.lower)/length},
                       {"edge_speed",te.speed},{"momentum_thickness",te.momentum},
                       {"displacement_thickness",te.displacement},
                       {"mass_defect",density*te.speed*te.displacement},
                       {"momentum_defect",density*te.speed*te.speed*te.momentum}};
        if (te.shear_coefficient) {
            summary[name]["shear_coefficient"]=*te.shear_coefficient;
            summary[name]["energy_shape"]=*te.energy_shape;
        }
    };
    write("upper",bl.upper,-1);
    write("lower",bl.lower,1);
    csv.close();
    write_json(out/"boundary_layer.json",summary);
}
json nullable(std::optional<double> v) { return v ? json(*v) : json(nullptr); }

// Predicted-transition settings, as given in the case.
struct TransitionSettings {
    aero::EnvelopeSettings envelope;
    aero::AtLaminarSeparation at_separation=aero::AtLaminarSeparation::fail;
    std::string shape_name="falkner_skan_wedge", separation_name="fail";
};

json onset_summary(const aero::SideOnset& on,const aero::AirfoilTransitionPlan& plan,
                   std::span<const aero::AirfoilStation> stations,int stride,bool upper,double length) {
    auto x_over_c=[&](double s){ return aero::arc_to_x_over_c(stations,stride,upper,s); };
    json side={{"transition_cause",aero::cause_name(on.cause)},
               {"transition_s_over_c",on.s/length},{"transition_x_over_c",x_over_c(on.s)},
               {"predicted_transition_s_over_c",on.predicted ? json(*on.predicted/length) : json(nullptr)},
               {"predicted_transition_x_over_c",on.predicted ? json(x_over_c(*on.predicted)) : json(nullptr)},
               {"laminar_separation_s_over_c",on.separation ? json(*on.separation/length) : json(nullptr)},
               {"laminar_separation_x_over_c",on.separation ? json(x_over_c(*on.separation)) : json(nullptr)},
               {"amplification_at_transition",on.n_at_onset},
               {"amplification_clamped_at_transition",on.n_clamped_at_onset},
               {"amplification_at_laminar_separation",nullable(on.n_at_separation)}};
    if (on.difference_separation) {
        side["finite_difference_separation_s_over_c"]=*on.difference_separation/length;
        side["finite_difference_separation_x_over_c"]=x_over_c(*on.difference_separation);
    }
    if (on.trip) side["trip_s_over_c"]=*on.trip/length;
    if (on.trip_beyond_branch) side["trip_beyond_branch"]=true;
    (void)plan;
    return side;
}

json transition_header(const TransitionSettings& t) {
    return {{"method","one_way_transition"},{"n_critical",t.envelope.n_critical},
            {"amplification_shape",t.shape_name},{"at_laminar_separation",t.separation_name}};
}

// Written after the envelope march and before the turbulent one, so a case
// that fails later still says where and why each side was to transition.
void write_transition_plan(const fs::path& out,const aero::AirfoilTransitionPlan& plan,const TransitionSettings& t,
                           std::span<const aero::AirfoilStation> stations,int stride,double length) {
    json summary=transition_header(t);
    summary["upper"]=onset_summary(plan.upper.onset,plan,stations,stride,true,length);
    summary["lower"]=onset_summary(plan.lower.onset,plan,stations,stride,false,length);
    write_json(out/"transition.json",summary);
}

void write_transition(const fs::path& out,const aero::AirfoilTransition& bl,const aero::AirfoilTransitionPlan& plan,
                      const TransitionSettings& t,std::span<const aero::AirfoilStation> stations,double nu,int stride,
                      double length,double density,double transition_length,aero::TurbulentModel model) {
    std::ofstream csv(out/"boundary_layer.csv");
    csv.exceptions(std::ios::badbit|std::ios::failbit);
    csv << "branch,s,contour_arc,edge_speed,momentum_thickness,displacement_thickness,"
           "shape_factor,cf,regime,intermittency,energy_shape,shear_coefficient,"
           "amplification,amplification_shape_factor\n" << std::setprecision(17);
    json summary=transition_header(t);
    summary.update({{"kinematic_viscosity",nu},{"station_stride",stride},
                    {"transition_length_over_c",transition_length},{"stagnation",bl.stagnation},
                    {"stagnation_contour_arc",bl.stagnation_arc},{"end_speed","extrapolated"},
                    {"turbulent_model",model==aero::TurbulentModel::energy_shear_lag?"energy_shear_lag":"head"}});
    auto write=[&](const char* name,const aero::PredictedBranch& branch,double sign) {
        for(std::size_t i=0;i<branch.rows.size();++i) {
            const auto& p=branch.rows[i];
            csv << name << ',' << p.s << ',' << bl.stagnation_arc+sign*p.s << ',' << p.speed << ','
                << p.momentum << ',' << p.displacement << ',' << p.shape << ',';
            if(p.cf) csv << *p.cf;
            csv << ',' << (p.turbulent?"turbulent":p.intermittency>0?"transition":"laminar")
                << ',' << p.intermittency << ',';
            if (p.energy_shape) csv << *p.energy_shape;
            csv << ',';
            if (p.shear_coefficient) csv << *p.shear_coefficient;
            csv << ',';
            if (branch.amplification[i]) csv << *branch.amplification[i];
            csv << ',';
            if (branch.rate_shape[i]) csv << *branch.rate_shape[i];
            csv << '\n';
        }
        const auto& te=branch.rows.back();
        auto side=onset_summary(branch.onset,plan,stations,stride,sign<0,length);
        side.update({{"termination","trailing_edge"},{"stations",branch.rows.size()},{"end_s",te.s},
                     {"intermittency_at_trailing_edge",branch.onset.intermittency_at_end},
                     {"edge_speed",te.speed},{"momentum_thickness",te.momentum},
                     {"displacement_thickness",te.displacement},
                     {"mass_defect",density*te.speed*te.displacement},
                     {"momentum_defect",density*te.speed*te.speed*te.momentum}});
        if (branch.onset.blend_cut) side["blend_cut_s_over_c"]=*branch.onset.blend_cut/length;
        if (branch.onset.shape_held_from) side["shape_held_from_s_over_c"]=*branch.onset.shape_held_from/length;
        if (te.shear_coefficient) {
            side["shear_coefficient"]=*te.shear_coefficient;
            side["energy_shape"]=*te.energy_shape;
        }
        summary[name]=side;
    };
    write("upper",bl.upper,-1);
    write("lower",bl.lower,1);
    csv.close();
    write_json(out/"boundary_layer.json",summary);
}

void write_field(const fs::path& out,const aero::AirfoilField& field,const aero::LiftingResult& res,bool turned) {
    const auto& x=field.x_faces;
    const auto& y=field.y_faces;
    // The body in the frame of the grid. In the trailing-edge frame both are turned; the angle and
    // pivot turn them back.
    json mesh={{"x_faces",x},{"y_faces",y},{"body_vertices",field.body},
               {"cells",{x.size()-1,y.size()-1}},{"circulation",res.circulation}};
    if(turned) {
        mesh["frame_angle_deg"]=field.frame_angle*180/std::numbers::pi;
        mesh["frame_pivot"]=field.frame_pivot;
    }
    write_json(out/"mesh.json",mesh);
    std::ofstream csv(out/"field.csv");
    csv.exceptions(std::ios::badbit|std::ios::failbit);
    csv << "i,j,x,y,active,fluid_center,open_west,open_south,phi,u,v,cp\n" << std::setprecision(17);
    for(std::size_t j=0;j+1<y.size();++j) for(std::size_t i=0;i+1<x.size();++i) {
        const auto& p=field.cells.at(j*(x.size()-1)+i);
        csv << i << ',' << j << ',' << .5*(x[i]+x[i+1]) << ',' << .5*(y[j]+y[j+1])
            << ',' << p.active << ',' << p.fluid_center << ',' << p.open_west << ',' << p.open_south << ',';
        if(p.active) csv << p.potential;
        if(p.has_velocity) csv << ',' << p.u << ',' << p.v << ',' << p.cp;
        else csv << ",,,";
        csv << '\n';
    }
    csv.close();
}
int run_airfoil(const aero::EmbeddedCase& base,const json& j,const fs::path& out,bool check,bool export_field) {
    const auto& g=j.at("geometry");
    const double wake_angle=j.at("wake").at("angle_deg").get<double>()*std::numbers::pi/180;
    const bool mapped=g.at("kind")=="symmetric_joukowski";
    aero::Airfoil c=mapped ? aero::Airfoil{base,g.at("map_scale"),g.at("circle_offset"),g.at("panels"),wake_angle}
                           : aero::Airfoil{base,0.,0.,int(g.at("points").size()),wake_angle};
    if(!mapped) c.points=g.at("points").get<std::vector<aero::Point>>();
    if(!mapped && g.contains("nose_index")) {
        c.nose_index=g.at("nose_index").get<int>();
        if(c.nose_index<0) throw std::invalid_argument("nose_index must not be negative");
    }
    if(!mapped && g.value("frame",std::string("chord"))=="trailing_edge_bisector")
        c.frame=aero::AirfoilFrame::trailing_edge_bisector;
    else if(!mapped && g.value("frame",std::string("chord"))!="chord")
        throw std::invalid_argument("expected geometry.frame chord or trailing_edge_bisector");
    c.free_air=j.at("domain").at("farfield")=="free_air";
    if(j.at("grid").contains("refined_region")) {
        const auto& region=j.at("grid").at("refined_region");
        c.refined=aero::RefinedRegion{region.at("lower"),region.at("upper")};
    }
    if(check && !mapped) throw std::invalid_argument("reconstruction audit requires a Joukowski case");
    const auto fit_name=j.at("solver").value("wall_velocity_fit",std::string("focal_nose"));
    const std::map<std::string,aero::WallFit> fits{
        {"original",aero::WallFit::original},{"tapered",aero::WallFit::tapered},
        {"tapered_shared_nose",aero::WallFit::tapered_shared_nose},{"cubic_nose",aero::WallFit::cubic_nose},
        {"constrained_cubic_nose",aero::WallFit::constrained_cubic_nose},{"focal_nose",aero::WallFit::focal_nose},
        {"focal_edges",aero::WallFit::focal_edges}};
    const auto fit=fits.find(fit_name);
    if(fit==fits.end()) throw std::invalid_argument("unknown Joukowski wall_velocity_fit");
    c.wall_fit=fit->second;
    const auto extra_fits=j.at("solver").value("extra_wall_velocity_fits",std::vector<std::string>{});
    for(const auto& name:extra_fits) {
        const auto extra=fits.find(name);
        if(extra==fits.end()) throw std::invalid_argument("unknown extra_wall_velocity_fits entry "+name);
        c.extra_wall_fits.push_back(extra->second);
    }
    if(j.contains("wall_normal_speed")) {
        c.wall_normal_speed=j.at("wall_normal_speed").get<std::vector<double>>();
        if(c.wall_normal_speed.empty() || c.wall_normal_speed.size()!=static_cast<std::size_t>(c.panels))
            throw std::invalid_argument("wall_normal_speed must contain one speed per panel");
    }
    int stride=1;
    double nu=0,trip_fraction=0,trip_x=0,transition_length=0;
    auto turbulence=aero::TurbulentModel::head;
    enum class LayerMethod { none, thwaites, fixed_trip, transition } layer_method=LayerMethod::none;
    TransitionSettings transition;
    if(j.contains("boundary_layer")) {
        const auto& model=j.at("boundary_layer");
        const auto method=model.at("method").get<std::string>();
        layer_method=method=="one_way_fixed_trip" ? LayerMethod::fixed_trip
                   : method=="one_way_transition" ? LayerMethod::transition
                   : method=="one_way_thwaites" ? LayerMethod::thwaites : LayerMethod::none;
        if(layer_method==LayerMethod::none)
            throw std::invalid_argument("expected one_way_thwaites, one_way_fixed_trip or one_way_transition");
        if(layer_method!=LayerMethod::transition && model.contains("transition"))
            throw std::invalid_argument("boundary_layer.transition needs one_way_transition");
        if(layer_method==LayerMethod::fixed_trip || layer_method==LayerMethod::transition) {
            const auto name=model.value("turbulent_model",std::string("head"));
            if (name=="energy_shear_lag") turbulence=aero::TurbulentModel::energy_shear_lag;
            else if (name!="head") throw std::invalid_argument("unknown surface turbulence model");
            const bool given_trip=model.contains("trip_s_over_c") || model.contains("trip_x_over_c");
            if(model.contains("trip_s_over_c") && model.contains("trip_x_over_c"))
                throw std::invalid_argument("expected one of trip_s_over_c and trip_x_over_c");
            if(layer_method==LayerMethod::fixed_trip && !given_trip)
                throw std::invalid_argument("expected one of trip_s_over_c and trip_x_over_c");
            if(given_trip) {
                const auto& given=model.contains("trip_x_over_c")?model.at("trip_x_over_c"):model.at("trip_s_over_c");
                if(!given.is_number()) throw std::invalid_argument("expected a numeric trip position");
                (model.contains("trip_x_over_c")?trip_x:trip_fraction)=given.get<double>();
                if(!(trip_fraction>0 && std::isfinite(trip_fraction)) && !(trip_x>0 && trip_x<1))
                    throw std::invalid_argument("expected positive trip_s_over_c, or trip_x_over_c between 0 and 1");
            }
            if(model.contains("transition_length_over_c") && !model.at("transition_length_over_c").is_number())
                throw std::invalid_argument("expected numeric transition_length_over_c");
            transition_length=model.value("transition_length_over_c",0.);
            if(!(transition_length>=0 && std::isfinite(transition_length)))
                throw std::invalid_argument("expected nonnegative transition_length_over_c");
        } else if(model.contains("trip_s_over_c") || model.contains("trip_x_over_c") ||
                  model.contains("transition_length_over_c") || model.contains("turbulent_model"))
            throw std::invalid_argument("expected one_way_thwaites or one_way_fixed_trip with trip_s_over_c");
        if(layer_method==LayerMethod::transition && model.contains("transition")) {
            const auto& tr=model.at("transition");
            if(tr.contains("n_critical") && !tr.at("n_critical").is_number())
                throw std::invalid_argument("expected numeric transition.n_critical");
            transition.envelope.n_critical=tr.value("n_critical",9.);
            if(!(transition.envelope.n_critical>0 && std::isfinite(transition.envelope.n_critical)))
                throw std::invalid_argument("expected positive transition.n_critical");
            transition.shape_name=tr.value("amplification_shape",transition.shape_name);
            transition.envelope.shape=aero::amplification_shape_from(transition.shape_name);
            transition.separation_name=tr.value("at_laminar_separation",transition.separation_name);
            if(transition.separation_name=="transition") transition.at_separation=aero::AtLaminarSeparation::transition;
            else if(transition.separation_name!="fail")
                throw std::invalid_argument("expected transition.at_laminar_separation fail or transition");
        }
        if(model.contains("station_stride") && !model.at("station_stride").is_number_integer())
            throw std::invalid_argument("expected integer station_stride");
        stride=model.value("station_stride",1);
        nu=j.at("freestream").at("dynamic_viscosity").get<double>()/c.density;
        if(!(nu>0 && std::isfinite(nu)) || stride<1 || stride>c.panels/4)
            throw std::invalid_argument("invalid one-way BL station stride or kinematic viscosity");
    }
    double decay=0,transport_nu=0;
    bool match_shear=false;
    if (j.at("wake").contains("displacement")) {
        const auto& wake=j.at("wake").at("displacement");
        if (!((layer_method==LayerMethod::fixed_trip || layer_method==LayerMethod::transition) &&
              wake.at("length_over_c").is_number() && wake.at("normal_speed").is_array()))
            throw std::invalid_argument("wake displacement requires a turbulent surface layer, length and speed array");
        c.viscous_wake_length=c.length*wake.at("length_over_c").get<double>();
        const auto method=wake.value("method",std::string("prescribed_shape_decay"));
        if (method=="energy_shear_lag") {
            if (wake.contains("decay_length_over_c"))
                throw std::invalid_argument("transported wake does not accept a prescribed decay length");
            transport_nu=nu;
            const bool available=turbulence==aero::TurbulentModel::energy_shear_lag;
            const auto init=wake.value("shear_initialization",std::string(available?"surface_match":"joined_equilibrium"));
            match_shear=init=="surface_match";
            if ((match_shear && !available) || (!match_shear && init!="joined_equilibrium"))
                throw std::invalid_argument("incompatible wake shear initialization");
        } else if (method=="prescribed_shape_decay" && wake.at("decay_length_over_c").is_number()) {
            if (wake.contains("shear_initialization")) throw std::invalid_argument("wake shear requires transport");
            decay=c.length*wake.at("decay_length_over_c").get<double>();
            if (!(decay>0 && std::isfinite(decay))) throw std::invalid_argument("invalid wake decay length");
        } else throw std::invalid_argument("invalid wake displacement model");
        for (const auto& v:wake.at("normal_speed")) {
            if (!v.is_number()) throw std::invalid_argument("expected numeric wake normal speed");
            c.wake_normal_speed.push_back(v.get<double>());
        }
        if (c.wake_normal_speed.empty()) throw std::invalid_argument("expected nonempty wake grid");
        if(wake.contains("y_over_c")) {
            const auto& y=wake.at("y_over_c");
            if(!y.is_array() || y.size()!=c.wake_normal_speed.size())
                throw std::invalid_argument("expected one wake y_over_c per interval");
            for(const auto& h:y) c.wake_y.push_back(c.length*h.get<double>());
        }
    }
    aero::AirfoilField field;
    auto res=aero::solve_airfoil(c,check,export_field ? &field : nullptr);
    if(!fs::create_directories(out)) throw std::runtime_error("output directory already exists");
    std::ofstream surface(out/"surface.csv");
    surface.exceptions(std::ios::badbit|std::ios::failbit);
    surface << "side,x,y,theta_rad,tangential_speed,cp,analytic_cp";
    for(const auto& name:extra_fits) surface << ",tangential_speed_" << name;
    surface << '\n' << std::setprecision(17);
    for(std::size_t k=0;k<res.surface.size();++k) {
        const auto& p=res.surface[k];
        surface << (p.theta<std::numbers::pi?"upper":"lower") << ',' << p.position[0] << ','
                << p.position[1] << ',' << p.theta << ',' << p.ut << ',' << p.cp << ',';
        if(mapped) surface << p.exact_cp; // no exact flow for points
        for(const auto& speeds:res.extra_wall_speeds) surface << ',' << speeds[k];
        surface << '\n';
    }
    surface.close();
    if(export_field) write_field(out,field,res,c.frame==aero::AirfoilFrame::trailing_edge_bisector);
    if(!res.wake_stations.empty()) {
        std::ofstream stations(out/"wake_path.csv"), deposits(out/"wake_deposits.csv");
        stations.exceptions(std::ios::badbit|std::ios::failbit);
        deposits.exceptions(std::ios::badbit|std::ios::failbit);
        stations << "x_aft_over_c,y_over_c,u,v,target_y_over_c\n" << std::setprecision(17);
        for(const auto& p:res.wake_stations)
            stations << p.x/c.length << ',' << p.y/c.length << ',' << p.u << ',' << p.v
                     << ',' << p.target_y/c.length << '\n';
        deposits << "interval,column,upper_row,y_over_c,upper_weight,length,cv_mass_flux\n" << std::setprecision(17);
        for(const auto& p:res.wake_deposits)
            deposits << p.interval << ',' << p.column << ',' << p.upper_row << ',' << p.height/c.length
                     << ',' << p.upper_weight << ',' << p.length << ',' << p.mass_flux << '\n';
        stations.close();
        deposits.close();
    }
    if(!c.wall_normal_speed.empty()) {
        std::ofstream pieces(out/"prescribed_wall_flux.csv");
        pieces.exceptions(std::ios::badbit|std::ios::failbit);
        pieces << "panel,cell_i,cell_j,length,body_normal_speed,cv_mass_flux\n" << std::setprecision(17);
        for(const auto& p:res.wall_pieces)
            pieces << p.panel << ',' << p.cell_i << ',' << p.cell_j << ',' << p.length << ','
                   << c.wall_normal_speed[p.panel] << ',' << p.cv_mass_flux << '\n';
        pieces.close();
    }
    if(check) {
        std::ofstream audit(out/"reconstruction.csv");
        audit.exceptions(std::ios::badbit|std::ios::failbit);
        audit << "theta_rad,flat_cp,flat_exact_field_cp,exact_field_cp\n" << std::setprecision(17);
        for(std::size_t i=0;i<res.surface.size();++i) {
            const auto& fit=res.reconstruction.at(i);
            audit << res.surface[i].theta << ',' << fit.flat_cp << ','
                  << fit.flat_exact_field_cp << ',' << fit.exact_field_cp << '\n';
        }
        audit.close();
        std::ofstream nose(out/"nose_stencil.csv");
        nose.exceptions(std::ios::badbit|std::ios::failbit);
        nose << "side,cell,t,n,weight,phi,exact_phi\n" << std::setprecision(17);
        for(std::size_t side=0;side<res.nose_samples.size();++side)
            for(const auto& p:res.nose_samples[side])
                nose << (side==0?"upper":"lower") << ',' << p.cell << ',' << p.t << ',' << p.n
                     << ',' << p.weight << ',' << p.phi << ',' << p.exact_phi << '\n';
        nose.close();
        std::ofstream leading(out/"leading_stencils.csv");
        leading.exceptions(std::ios::badbit|std::ios::failbit);
        leading << "panel,cell,t,n,weight,phi,exact_phi,row_fraction\n" << std::setprecision(17);
        for(std::size_t panel=0;panel<res.leading_samples.size();++panel)
            for(const auto& p:res.leading_samples[panel])
                leading << panel << ',' << p.cell << ',' << p.t << ',' << p.n << ',' << p.weight
                        << ',' << p.phi << ',' << p.exact_phi << ',' << p.row_fraction << '\n';
        leading.close();
    }
    json diagnostics={{"circulation",res.circulation},
        {"contour_circulation",res.contour_circulation},
        {"cl_from_circulation",2*res.circulation/(c.speed*c.area)},
        {"center",c.center},{"cells",{c.nx,c.ny}},{"wake",j.at("wake")},
        {"reference",j.at("reference")},{"wall_velocity_fit",fit_name},{"wall_mass_flux",res.wall_flux},
        {"viscous_wake_mass_flux",res.viscous_wake_flux},{"farfield_mass_flux",res.farfield_flux}};
    if(!extra_fits.empty()) diagnostics["extra_wall_velocity_fits"]=extra_fits;
    if(mapped) {
        diagnostics["analytic_circulation"]=res.exact_circulation;
        diagnostics["cp_rms"]=res.cp_rms;
    } else diagnostics["trailing_edge_angle_deg"]=res.trailing_angle*180/std::numbers::pi;
    if(c.frame==aero::AirfoilFrame::trailing_edge_bisector) {
        diagnostics["frame_angle_deg"]=res.frame_angle*180/std::numbers::pi;
        diagnostics["frame_pivot"]=res.frame_pivot;
    }
    if(c.refined) {
        diagnostics["refined_cells"]=res.refined_cells;
        diagnostics["refined_region_solved"]={{"lower",res.refined_box[0]},{"upper",res.refined_box[1]}};
        diagnostics["interface_mass_imbalance"]=res.interface_imbalance;
    }
    if(c.free_air) {
        diagnostics["farfield_updates"]=res.farfield_updates;
        diagnostics["farfield_change"]=res.farfield_change;
    }
    write_json(out/"diagnostics.json",diagnostics);
    json result={{"schema_version","1.0"},{"case_id",j.at("case_id")},
        {"status",res.converged?"converged":"not_converged"},{"solver_revision","joukowski-fv-3"},
        {"convergence",{{"iterations",res.iterations},{"outer_residual",res.residual},
                         {"global_mass_imbalance",res.imbalance},{"kutta_residual",res.kutta_residual},
                         {"wake_jump_residual",res.wake_jump_residual}}},
        {"validity_flags",{mapped?"incompressible_symmetric_joukowski_verification":"incompressible_airfoil"}},
        {"coefficients",{{"lift",res.lift},{"drag_pressure",res.drag},{"moment",res.moment}}}};
    if(!res.converged) result["failure"]={{"code","outer_solve"},{"message","basis or combined flow above tolerance"}};
    if(!c.wall_normal_speed.empty()) result["validity_flags"].push_back("prescribed_wall_speed_unforced_analytic_reference");
    if(res.converged && j.contains("boundary_layer")) {
        // When a layer with a turbulent part stops, the laminar layer of one_way_thwaites on
        // the same wall speeds, as laminar_layer.csv and .json: the edge speeds and where a
        // laminar layer separates, without solving the flow again.
        auto write_laminar=[&] {
            if(layer_method!=LayerMethod::fixed_trip && layer_method!=LayerMethod::transition) return;
            std::optional<aero::AirfoilLayer> laminar;
            try {
                laminar=aero::airfoil_laminar(res.surface,nu,stride);
            } catch(const std::logic_error&) {   // LayerFailure included: then there is none to write
            }
            if(laminar) write_layer(out,*laminar,nu,stride,"laminar_layer");
        };
        try {
            if(layer_method==LayerMethod::fixed_trip || layer_method==LayerMethod::transition) {
                std::optional<aero::TripArcs> trip;
                if (trip_x>0) trip=aero::trip_arcs_at_x(res.surface,stride,trip_x);
                else if (trip_fraction>0) trip=aero::TripArcs{trip_fraction*c.length,trip_fraction*c.length};
                aero::AttachedState upper_end{},lower_end{};
                if (layer_method==LayerMethod::fixed_trip) {
                    auto layer=aero::airfoil_fixed_trip(res.surface,nu,stride,*trip,
                                                       transition_length*c.length,turbulence);
                    write_fixed_trip(out,layer,nu,stride,trip_fraction,trip_x,c.length,c.density,transition_length);
                    result["validity_flags"].push_back("one_way_fixed_trip_diagnostic");
                    upper_end=layer.upper.back();
                    lower_end=layer.lower.back();
                } else {
                    const auto plan=aero::plan_airfoil_transition(res.surface,nu,stride,trip,transition.envelope);
                    write_transition_plan(out,plan,transition,res.surface,stride,c.length);
                    result["validity_flags"].push_back("one_way_envelope_transition_diagnostic");
                    const auto layer=aero::continue_airfoil_transition(plan,nu,transition.at_separation,
                                                                       transition_length*c.length,turbulence);
                    write_transition(out,layer,plan,transition,res.surface,nu,stride,c.length,c.density,
                                     transition_length,turbulence);
                    auto any=[&](auto test){ return test(layer.upper.onset) || test(layer.lower.onset); };
                    if (any([](const aero::SideOnset& o){return o.cause==aero::TransitionCause::laminar_separation;}))
                        result["validity_flags"].push_back("transition_at_laminar_separation");
                    if (any([](const aero::SideOnset& o){return o.cause==aero::TransitionCause::trailing_edge;}))
                        result["validity_flags"].push_back("transition_forced_at_trailing_edge");
                    if (any([](const aero::SideOnset& o){return o.intermittency_at_end<1;}))
                        result["validity_flags"].push_back("transition_incomplete_at_trailing_edge");
                    if (any([](const aero::SideOnset& o){return o.blend_cut.has_value();}))
                        result["validity_flags"].push_back("transition_blend_cut_at_laminar_separation");
                    if (any([](const aero::SideOnset& o){return o.shape_held_from.has_value();}))
                        result["validity_flags"].push_back("laminar_shape_held_above_fit");
                    upper_end=layer.upper.rows.back();
                    lower_end=layer.lower.rows.back();
                }
                auto exit_state=[](const aero::AttachedState& p) {
                    return aero::LayerExit{p.speed,p.momentum,p.displacement};
                };
                const auto ds=res.wake_edge_speed.empty()?0.:c.viscous_wake_length/res.wake_edge_speed.size();
                std::optional<double> shear;
                if (match_shear) {
                    if (!upper_end.shear_coefficient || !lower_end.shear_coefficient)
                        throw std::logic_error("no surface shear at the trailing edge to match the wake to");
                    shear=aero::matched_shear(upper_end.momentum,*upper_end.shear_coefficient,
                                              lower_end.momentum,*lower_end.shear_coefficient);
                }
                const auto wake=aero::wake_report(exit_state(upper_end),exit_state(lower_end),
                                                  c.density,c.speed,c.area,res.wake_edge_speed,ds,decay,transport_nu,shear);
                if (ds>0) result["validity_flags"].push_back("prescribed_wake_displacement_verification");
                write_json(out/"viscous_wake.json",wake);
                result["coefficients"]["drag_wake_momentum"]=wake.at("drag_wake_momentum");
                result["validity_flags"].push_back("one_way_squire_young_at_trailing_edge");
            } else {
                auto layer=aero::airfoil_laminar(res.surface,nu,stride);
                write_layer(out,layer,nu,stride);
                result["validity_flags"].push_back("one_way_laminar_diagnostic");
            }
        } catch(const aero::LayerFailure& e) {
            // Name the branch and the place, so a stopped case says where to look.
            std::ostringstream where;
            where << e.side << " side, " << std::setprecision(3) << e.s/c.length
                  << " chords from stagnation: " << e.what();
            result["status"]="failed";
            result["failure"]={{"code","boundary_layer"},{"message",where.str()},
                               {"side",e.side},{"s_over_c",e.s/c.length}};
            write_laminar();
        } catch(const std::logic_error& e) {
            result["status"]="failed";
            result["failure"]={{"code","boundary_layer"},{"message",e.what()}};
            write_laminar();
        }
    }
    write_json(out/"result.json",result);
    std::cout << result["status"] << " CL " << res.lift << " Gamma " << res.circulation;
    if(mapped) std::cout << " Cp RMS " << res.cp_rms;
    std::cout << '\n';
    return result["status"]=="converged"?0:1;
}
}
int main(int argc,char** argv) try {
    const bool inject=argc==7 && std::string_view(argv[5])=="--injection-speed";
    bool check=false,export_field=false;
    if(!inject) for(int i=5;i<argc;++i) {
        const std::string_view flag=argv[i];
        if(flag=="--check-reconstruction" && !check) check=true;
        else if(flag=="--field" && !export_field) export_field=true;
        else throw std::invalid_argument("unknown or repeated solver option");
    }
    if(argc<5 || std::string_view(argv[1])!="--case" || std::string_view(argv[3])!="--out")
        throw std::invalid_argument("usage: aero-solve --case case.json --out NEW_DIR [--injection-speed value | [--check-reconstruction] [--field]]");
    std::ifstream input(argv[2]);
    auto j=json::parse(input);
    auto base=read_case(j);
    if(j.at("geometry").at("kind")!="analytic_cylinder") {
        if(inject) throw std::invalid_argument("injection is only supported on the cylinder");
        return run_airfoil(base,j,argv[4],check,export_field);
    }
    if(export_field) throw std::invalid_argument("field export requires an airfoil case");
    if(check) throw std::invalid_argument("reconstruction audit requires an airfoil case");
    if(j.contains("wall_normal_speed")) throw std::invalid_argument("panel wall_normal_speed requires an airfoil case");
    if(j.at("solver").contains("wall_velocity_fit")) throw std::invalid_argument("wall_velocity_fit requires an airfoil case");
    if(j.at("solver").contains("extra_wall_velocity_fits"))
        throw std::invalid_argument("extra_wall_velocity_fits requires an airfoil case");
    if(j.at("grid").contains("refined_region")) throw std::invalid_argument("refined_region requires an airfoil case");
    if(j.contains("boundary_layer") || (j.contains("wake") && j.at("wake").contains("displacement")))
        throw std::invalid_argument("boundary layer and wake displacement require an airfoil case");
    aero::Cylinder c{base.nx,base.ny,base.max_iterations,base.lower,base.upper,
        base.center,base.origin,j.at("geometry").at("radius"),base.speed,base.density,
        base.alpha,base.area,base.length,base.residual_tol,base.balance_tol,base.analytic_farfield};
    double injection=0;
    if(inject) {
        std::size_t used=0;
        injection=std::stod(argv[6],&used);
        if(used!=std::string_view(argv[6]).size()) throw std::invalid_argument("invalid injection speed");
    }
    auto res=aero::solve_cylinder(c,injection);
    fs::path out(argv[4]);
    if(!fs::create_directories(out)) throw std::runtime_error("output directory already exists");
    std::ofstream surface(out/"surface.csv");
    surface.exceptions(std::ios::badbit|std::ios::failbit);
    surface << "theta_rad,tangential_speed,cp,unbounded_analytic_cp\n" << std::setprecision(17);
    for(auto p:res.surface) surface << p.angle << ',' << p.tangential_speed << ',' << p.cp << ',' << p.reference_cp << '\n';
    surface.close();
    write_json(out/"diagnostics.json",{{"center",c.center},{"cells",{c.nx,c.ny}},
        {"cp_rms",res.cp_rms},{"tangential_speed_rms",res.velocity_rms},
        {"wall_flux",res.wall_flux},{"farfield_flux",res.farfield_flux},
        {"injection_speed",injection},{"reference",j.at("reference")}});
    json result={{"schema_version","1.0"},{"case_id",j.at("case_id")},
        {"status",res.converged?"converged":"not_converged"},{"solver_revision","cylinder-fv-1"},
        {"convergence",{{"iterations",res.iterations},{"outer_residual",res.residual},
                         {"global_mass_imbalance",res.imbalance}}},
        {"validity_flags",{"incompressible_cylinder_verification"}},
        {"coefficients",{{"lift",res.lift},{"drag_pressure",res.drag},{"moment",res.moment}}}};
    if(!res.converged) result["failure"]={{"code","iteration_limit"},{"message","mass residual or balance above tolerance"}};
    write_json(out/"result.json",result);
    std::cout << result["status"] << " Cp RMS " << res.cp_rms << " CD " << res.drag
              << " mass imbalance " << res.imbalance << '\n';
    return res.converged?0:1;
} catch(const std::exception& e) {
    std::cerr << "aero-solve: " << e.what() << '\n'; return 2;
}
