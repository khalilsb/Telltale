#include "aero/potential.hpp"
#include "aero/laminar.hpp"
#include "aero/fixed_trip.hpp"
#include "aero/transition.hpp"
#include "aero/section.hpp"
#include "aero/coupled_section.hpp"
#include "wake_io.hpp"
#include "aero/transpiration.hpp"
#include <nlohmann/json.hpp>
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <numbers>
#include <stdexcept>
#include <string_view>

namespace {
// Verification-only 1D channel. The top wall is slip. For a prescribed
// bottom defect, continuity sets the inviscid mass flow at each station.
nlohmann::json fixed_trip(const nlohmann::json& input) {
    const auto grid = input.at("stations").get<std::vector<double>>();
    const auto speed = input.at("speed").get<std::vector<double>>();
    const double trip=input.at("trip"), nu=input.at("kinematic_viscosity"), rho=input.at("density");
    if (grid.size()!=speed.size() || !(rho>0 && std::isfinite(rho)))
        throw std::invalid_argument("expected one speed per station and positive density");
    std::vector<aero::EdgeSample> edge;
    for (std::size_t i=0;i<grid.size();++i) edge.push_back({grid[i],speed[i]});
    const bool coupled=input.contains("channel_height");
    const auto height=input.value("channel_height",std::vector<double>{});
    if (coupled && (height.size()!=grid.size() || std::find(grid.begin(),grid.end(),trip)==grid.end() ||
        !(speed.front()>0) || std::any_of(height.begin(),height.end(),[](double h){return !(h>0 && std::isfinite(h));})))
        throw std::invalid_argument("channel requires positive inlet speed, heights and a resolved trip");
    std::vector<double> applied(grid.size(),0.);
    nlohmann::json history=nlohmann::json::array();
    const auto model=input.value("turbulent_model",std::string("head"));
    if (model!="head" && model!="energy_shear_lag") throw std::invalid_argument("invalid turbulent model");
    for (int iteration=0;iteration<120;++iteration) {
        const auto branch=aero::march_fixed_trip(edge,nu,trip,input.value("transition_length",0.),
            model=="head"?aero::TurbulentModel::head:aero::TurbulentModel::energy_shear_lag);
        std::vector<double> s, defect;
        for (const auto& p:branch) {
            s.push_back(p.s);
            defect.push_back(rho*p.speed*p.displacement);
        }
        const auto flux=aero::displacement_wall_flux(s,defect,defect,grid,1.);
        double residual=0, continuity=0;
        if (coupled) {
            const auto old=aero::displacement_wall_flux(grid,applied,applied,grid,1.);
            for (std::size_t i=0;i<flux.size();++i) {
                if (branch[i+1].displacement>=height[i+1])
                    throw std::domain_error("displacement exceeds channel height");
                const double scale=rho*speed.front()*(grid[i+1]-grid[i]);
                residual=std::max(residual,std::abs(flux[i]-old[i])/scale);
                const double balance=rho*(edge[i+1].speed*height[i+1]-edge[i].speed*height[i])+flux[i];
                continuity=std::max(continuity,std::abs(balance)/scale);
            }
            history.push_back({{"wall",residual},{"continuity",continuity}});
        }
        if (!coupled || (residual<=1e-10 && continuity<=1e-10)) {
            nlohmann::json rows=nlohmann::json::array();
            for (const auto& p:branch) {
                rows.push_back({{"s",p.s},{"speed",p.speed},{"theta",p.momentum},{"delta_star",p.displacement},
                    {"H",p.shape},{"cf",p.cf ? nlohmann::json(*p.cf) : nlohmann::json(nullptr)},
                    {"turbulent",p.turbulent},{"intermittency",p.intermittency}});
                if (model=="energy_shear_lag") {
                    rows.back()["energy_shape"]=p.energy_shape?nlohmann::json(*p.energy_shape):nullptr;
                    rows.back()["shear_coefficient"]=p.shear_coefficient?nlohmann::json(*p.shear_coefficient):nullptr;
                }
            }
            return {{"states",rows},{"cv_wall_flux",flux},{"history",history}};
        }
        const auto damped=aero::displacement_wall_flux(grid,applied,defect,grid,0.5);
        double mass=rho*speed.front()*height.front();
        for (std::size_t i=1;i<grid.size();++i) {
            mass-=damped[i-1];
            edge[i].speed=mass/(rho*height[i]);
            applied[i]=std::lerp(applied[i],defect[i],0.5);
        }
    }
    throw std::runtime_error("fixed-trip channel did not converge");
}

nlohmann::json optional(std::optional<double> v) { return v ? nlohmann::json(*v) : nlohmann::json(nullptr); }

std::vector<aero::EdgeSample> edge_from(const nlohmann::json& input) {
    const auto s=input.at("stations").get<std::vector<double>>();
    const auto u=input.at("speed").get<std::vector<double>>();
    if (s.size()!=u.size()) throw std::invalid_argument("one speed per station required");
    std::vector<aero::EdgeSample> edge;
    for (std::size_t i=0;i<s.size();++i) edge.push_back({s[i],u[i]});
    return edge;
}

aero::AmplificationShape shape_from(const std::string& name) { return aero::amplification_shape_from(name); }

aero::EnvelopeSettings settings_from(const nlohmann::json& input) {
    return {input.value("n_critical",9.),shape_from(input.value("amplification_shape",std::string("falkner_skan_wedge")))};
}

// Envelope amplification on a supplied edge. Optional "rates" ([H, theta,
// Re_theta] triples) and "lambda" (shape lookups) evaluate the closures alone.
nlohmann::json envelope(const nlohmann::json& input) {
    nlohmann::json out;
    if (input.contains("rates")) {
        nlohmann::json rates=nlohmann::json::array();
        for (const auto& r:input.at("rates")) rates.push_back(aero::envelope_rate(r.at(0),r.at(1),r.at(2)));
        out["rates"]=rates;
    }
    if (input.contains("lambda")) {
        const auto shape=shape_from(input.value("amplification_shape",std::string("falkner_skan_wedge")));
        nlohmann::json shapes=nlohmann::json::array(), clamps=nlohmann::json::array();
        for (double l:input.at("lambda").get<std::vector<double>>()) {
            const auto h=aero::amplification_shape(l,shape);
            shapes.push_back(h.shape);
            clamps.push_back(h.clamp);
        }
        out["shape"]=shapes;
        out["clamp"]=clamps;
    }
    if (!input.contains("stations")) return out;
    const double nu=input.at("kinematic_viscosity");
    const auto branch=aero::march_envelope(edge_from(input),nu,settings_from(input));
    nlohmann::json states=nlohmann::json::array();
    for (std::size_t k=0;k<branch.laminar.states.size();++k) {
        const auto& p=branch.laminar.states[k];
        states.push_back({{"s",p.s},{"theta",p.momentum},{"lambda",p.lambda},{"n",branch.n[k]},
                          {"n_clamped",branch.n_clamped[k]}});
    }
    out["separated"]=branch.laminar.separated;
    out["states"]=states;
    if (branch.settings.shape==aero::AmplificationShape::finite_difference) {
        // The layer that feeds the rate, at its own stations.
        nlohmann::json layer=nlohmann::json::array();
        const auto& d=branch.difference.states;
        for (std::size_t k=0;k<d.size();++k)
            layer.push_back({{"s",d[k].s},{"theta",d[k].momentum},{"shape",d[k].shape},{"shear",d[k].shear},
                             {"n",branch.difference_n[k]}});
        out["difference"]=layer;
        out["difference_end"]=aero::difference_end_name(branch.difference.end);
        out["difference_separated_first"]=branch.difference_separated_first;
    }
    out["s_critical"]=optional(branch.s_critical);
    out["n_end"]=branch.n_end;
    if (input.contains("at")) {
        nlohmann::json at=nlohmann::json::array();
        for (double s:input.at("at").get<std::vector<double>>()) at.push_back(branch.amplification(s));
        out["at"]=at;
    }
    return out;
}

nlohmann::json onset_json(const aero::SideOnset& on) {
    return {{"s",on.s},{"cause",aero::cause_name(on.cause)},{"predicted",optional(on.predicted)},
            {"separation",optional(on.separation)},{"trip",optional(on.trip)},
            {"trip_beyond_branch",on.trip_beyond_branch},{"n_at_onset",on.n_at_onset},
            {"n_clamped_at_onset",on.n_clamped_at_onset},{"n_at_separation",optional(on.n_at_separation)},
            {"intermittency_at_end",on.intermittency_at_end},{"blend_cut",optional(on.blend_cut)},
            {"shape_held_from",optional(on.shape_held_from)},{"difference_separation",optional(on.difference_separation)}};
}

// Predicted transition on a supplied edge: the onset, then the attached rows.
// A failure after the onset still reports the onset.
nlohmann::json transition(const nlohmann::json& input) {
    const double nu=input.at("kinematic_viscosity");
    const auto edge=edge_from(input);
    std::optional<double> trip;
    if (input.contains("trip") && !input.at("trip").is_null()) trip=input.at("trip").get<double>();
    const auto plan=aero::plan_onset(edge,nu,trip,settings_from(input));
    const auto policy=input.value("at_laminar_separation",std::string("fail"));
    if (policy!="fail" && policy!="transition") throw std::invalid_argument("invalid laminar separation policy");
    const auto model=input.value("turbulent_model",std::string("head"));
    if (model!="head" && model!="energy_shear_lag") throw std::invalid_argument("invalid turbulent model");
    nlohmann::json out{{"onset",onset_json(plan.onset)}};
    try {
        const auto branch=aero::continue_onset(edge,nu,plan,
            policy=="fail"?aero::AtLaminarSeparation::fail:aero::AtLaminarSeparation::transition,
            input.value("transition_length",0.),
            model=="head"?aero::TurbulentModel::head:aero::TurbulentModel::energy_shear_lag);
        nlohmann::json rows=nlohmann::json::array();
        for (std::size_t i=0;i<branch.rows.size();++i) {
            const auto& p=branch.rows[i];
            rows.push_back({{"s",p.s},{"speed",p.speed},{"theta",p.momentum},{"delta_star",p.displacement},
                {"H",p.shape},{"cf",p.cf ? nlohmann::json(*p.cf) : nlohmann::json(nullptr)},
                {"turbulent",p.turbulent},{"intermittency",p.intermittency},
                {"n",optional(branch.amplification[i])}});
            if (model=="energy_shear_lag")
                rows.back()["shear_coefficient"]=optional(p.shear_coefficient);
        }
        out["onset"]=onset_json(branch.onset);
        out["states"]=rows;
    } catch (const aero::LayerFailure& e) {
        out["failure"]={{"reason",e.what()},{"s",e.s}};
    }
    return out;
}

// Replay the native stagnation search and BL march on supplied outer velocities.
nlohmann::json replay_edge(const nlohmann::json& input) {
    const auto vertices = input.at("vertices").get<std::vector<aero::Point>>();
    if (vertices.size()<5 || vertices.front()!=vertices.back())
        throw std::invalid_argument("expected a closed airfoil polygon");
    std::vector<aero::AirfoilStation> stations(vertices.size()-1);
    for (std::size_t i=0; i<stations.size(); ++i) {
        stations[i].panel_start=vertices[i];
        for (int d=0; d<2; ++d)
            stations[i].position[d]=(vertices[i][d]+vertices[i+1][d])/2;
    }
    const double nu=input.at("kinematic_viscosity");
    const int stride=input.at("station_stride");
    nlohmann::json result=nlohmann::json::array();
    for (const auto& field:input.at("fields")) {
        if (!field.is_array() || field.size()!=stations.size())
            throw std::invalid_argument("expected one signed velocity per panel");
        for (std::size_t i=0; i<stations.size(); ++i) stations[i].ut=field.at(i).get<double>();
        const auto layer=aero::airfoil_laminar(stations,nu,stride);
        auto branch=[](const aero::LaminarBranch& b) {
            nlohmann::json rows=nlohmann::json::array();
            for (const auto& s:b.states)
                rows.push_back({s.s, s.speed, s.displacement ? nlohmann::json(*s.displacement) : nlohmann::json(nullptr)});
            return nlohmann::json{{"separated",b.separated},{"stations",std::move(rows)}};
        };
        result.push_back({{"stagnation_arc",layer.stagnation_arc},
                          {"upper",branch(layer.upper)},{"lower",branch(layer.lower)}});
    }
    return result;
}

constexpr double pi = std::numbers::pi;
constexpr double amplitude = 0.06;

double run(int n, double mach, bool dump_field) {
    aero::Gas gas{mach};
    const int stride = n+1;
    std::vector<double> initial(stride*stride), exact(initial), source(initial);
    for (int j=0; j<=n; ++j) for (int i=0; i<=n; ++i) {
        const int k = j*stride+i;
        const double x = double(i)/n, y = double(j)/n;
        const double sx = std::sin(pi*x), sy = std::sin(pi*y);
        const double cx = std::cos(pi*x), cy = std::cos(pi*y);
        initial[k] = x;
        exact[k] = x + amplitude*sx*sy;
        const double u = 1+amplitude*pi*cx*sy, v = amplitude*pi*sx*cy;
        const double diagonal = -amplitude*pi*pi*sx*sy, mixed = amplitude*pi*pi*cx*cy;
        const double sound_ratio = 1+0.5*(gas.gamma-1)*mach*mach*(1-u*u-v*v);
        const double rho = std::pow(sound_ratio,1/(gas.gamma-1));
        source[k] = rho*(2*diagonal-mach*mach/sound_ratio*
                         ((u*u+v*v)*diagonal+2*u*v*mixed));
    }
    auto result = aero::solve_square(n,gas,initial,source);
    double error = 0;
    for (std::size_t k=0; k<exact.size(); ++k)
        error = std::max(error,std::abs(result.potential[k]-exact[k]));
    if (dump_field) {
        for (double value : result.potential) std::cout << value << '\n';
    } else {
        std::cout << mach << ' ' << n << ' ' << result.sweeps << ' ' << result.residual_inf
                  << ' ' << result.mass_imbalance << ' ' << error << '\n';
    }
    if (!result.converged || std::abs(result.mass_imbalance)>1e-9 || !(error>0))
        throw std::runtime_error("manufactured solve failed");
    return error;
}
}

int main(int argc, char** argv) try {
    if (argc==2 && std::string_view(argv[1])=="--wake-inlet") {
        const auto data=nlohmann::json::parse(std::cin);
        auto side=[&](const char* name) {
            const auto& p=data.at(name);
            return aero::LayerExit{p.at("edge_speed"),p.at("momentum_thickness"),p.at("displacement_thickness")};
        };
        std::vector<double> speeds;
        double ds=0,nu=0;
        if (data.contains("transport")) {
            const auto& t=data.at("transport");
            speeds=t.at("edge_speed").get<std::vector<double>>();
            ds=t.at("spacing");
            nu=t.at("kinematic_viscosity");
            if (speeds.empty() || !(nu>0)) throw std::invalid_argument("invalid wake transport request");
        }
        std::cout << aero::wake_report(side("upper"),side("lower"),data.at("density"),
                                      data.at("freestream_speed"),data.at("reference_area"),
                                      speeds,ds,0,nu).dump() << '\n';
        return 0;
    }
    if (argc==2 && std::string_view(argv[1])=="--thwaites") {
        const auto input=nlohmann::json::parse(std::cin);
        const auto s=input.at("stations").get<std::vector<double>>();
        const auto u=input.at("speed").get<std::vector<double>>();
        if (s.size()!=u.size()) throw std::invalid_argument("one speed per station required");
        const double nu=input.at("kinematic_viscosity");
        std::vector<aero::EdgeSample> edge;
        for(std::size_t i=0;i<s.size();++i) edge.push_back({s[i],u[i]});
        const auto layer=aero::march_thwaites(edge,nu);
        nlohmann::json states=nlohmann::json::array();
        for(const auto& p:layer.states) {
            const auto cf=aero::thwaites_cf(p,nu);
            states.push_back({{"s",p.s},{"theta",p.momentum},{"lambda",p.lambda},
                              {"delta_star",p.displacement?nlohmann::json(*p.displacement):nullptr},
                              {"cf",cf?nlohmann::json(*cf):nullptr}});
        }
        std::cout << nlohmann::json{{"separated",layer.separated},{"states",states}}.dump() << '\n';
        return 0;
    }
    if (argc==2 && std::string_view(argv[1])=="--envelope") {
        std::cout << std::setprecision(17) << envelope(nlohmann::json::parse(std::cin)).dump() << '\n';
        return 0;
    }
    if (argc==2 && std::string_view(argv[1])=="--transition") {
        std::cout << transition(nlohmann::json::parse(std::cin)).dump() << '\n';
        return 0;
    }
    if (argc==2 && std::string_view(argv[1])=="--fixed-trip") {
        std::cout << fixed_trip(nlohmann::json::parse(std::cin)).dump() << '\n';
        return 0;
    }
    if (argc==2 && std::string_view(argv[1])=="--replay-edge") {
        std::cout << replay_edge(nlohmann::json::parse(std::cin)).dump() << '\n';
        return 0;
    }
    if (argc==2 && std::string_view(argv[1])=="--coupled-section") {
        // {points, or camber, position and thickness; reynolds, trip, transition_length, n_critical; alpha or lift: [..]}.
        // Every run starts without displacement, unless "continue" is given.
        using Coupling=aero::CouplingSettings;
        using nlohmann::json;
        const auto item=json::parse(std::cin);
        std::vector<aero::Point> points;
        if (item.contains("points"))
            for (const auto& p:item["points"]) points.push_back({p.at(0).get<double>(),p.at(1).get<double>()});
        else points=aero::naca_section(item.value("camber",0.),item.value("position",.4),item.at("thickness"),
                                       item.value("panels",Coupling::panels),
                                       aero::ShortestPanels{item.value("tail",Coupling::shortest.tail),
                                                            item.value("nose",Coupling::shortest.nose)});
        const aero::DisplacedSection section(points,item.value("wake_length",Coupling::wake_length),
                                             item.value("wake_intervals",Coupling::wake_intervals),
                                             item.contains("wake_angle") ? std::optional(item["wake_angle"].get<double>()) : std::nullopt,
                                             item.value("edge_feels_wake",true));   // false in checks only
        aero::StripLayerSettings layer;
        if (item.contains("trip")) layer.trip=item["trip"].get<double>();
        layer.transition_length=item.value("transition_length",0.);
        // One critical amplification, or one for each run. With "continue" that starts a run from a state of another one.
        std::vector<double> critical{layer.envelope.n_critical};
        if (item.contains("n_critical")) critical=item["n_critical"].is_array() ? item["n_critical"].get<std::vector<double>>()
                                                                                : std::vector{item["n_critical"].get<double>()};
        layer.model=aero::TurbulentModel::energy_shear_lag;
        Coupling settings;
        settings.strength=item.value("strength",1.);
        settings.onset_feels_switch=item.value("onset_feels_switch",false);   // true in checks only
        // Checks only: "only" tries one of the two starts, and "continue" starts each run from the last converged
        // one, with the standard start's weight and counts. So the two cannot be given together.
        const bool carry=item.value("continue",false);
        if (item.contains("only")) {
            const std::string only=item["only"];
            if (carry || (only!="standard" && only!="gentle"))
                throw std::invalid_argument("\"only\" is \"standard\" or \"gentle\", and not with \"continue\"");
            settings.start=only=="gentle" ? Coupling::Start::gentle : Coupling::Start::standard;
        }
        std::optional<aero::Displacement> start;
        const bool by_lift=item.contains("lift");
        const auto kind=by_lift ? aero::SectionTarget::Kind::lift : aero::SectionTarget::Kind::alpha;
        json out=json::array();
        const auto targets=item.at(by_lift ? "lift" : "alpha").get<std::vector<double>>();
        if (critical.size()!=1 && critical.size()!=targets.size())
            throw std::invalid_argument("\"n_critical\" is one number, or one for each run");
        for (std::size_t run=0;run<targets.size();++run) {
            const double value=targets[run];
            layer.envelope.n_critical=critical[critical.size()==1 ? 0 : run];
            const auto r=aero::couple_section(section,{kind,value},item.at("reynolds"),layer,settings,start ? &*start : nullptr);
            if (carry && r.converged) start=r.displacement;
            json row{{"converged",r.converged},{"gentle_start",r.gentle_start},{"updates",r.updates},{"alpha",r.alpha},{"lift",r.lift},
                {"alpha_one_way",r.alpha_one_way},{"lift_one_way",r.lift_one_way},
                {"drag",r.drag ? json(*r.drag) : json(nullptr)},
                {"wall_residual",r.wall_residual},{"wake_residual",r.wake_residual},
                {"failure",r.failure ? json(r.failure->side+(r.failure->x ? " at x/c "+std::to_string(*r.failure->x) : "")+": "+r.failure->reason) : json(nullptr)},
                {"wall",r.displacement.wall},{"wake",r.displacement.wake},{"wake_speed",r.wake_speed},{"nodes",section.nodes()}};
            for (const auto* side:{&r.upper,&r.lower}) {
                json s{{"x",side->flow.x},{"onset_x",r.converged ? json(side->onset_x) : json(nullptr)},
                       {"onset_cause",r.converged && side->onset ? json(aero::cause_name(side->onset->cause)) : json(nullptr)},
                       {"onset_n",r.converged && side->onset ? json(side->onset->n_at_onset) : json(nullptr)},{"speed",json::array()},{"s",json::array()},
                       {"delta_star",json::array()},{"shape",json::array()}};
                for (const auto& e:side->flow.edge) s["speed"].push_back(e.speed);
                for (const auto& p:side->rows) {
                    s["s"].push_back(p.s);
                    s["delta_star"].push_back(p.displacement);
                    s["shape"].push_back(p.shape);
                }
                row[side==&r.upper ? "upper" : "lower"]=s;
            }
            out.push_back(row);
        }
        std::cout << out.dump() << '\n';
        return 0;
    }
    if (argc==2 && std::string_view(argv[1])=="--displaced-section") {
        const auto item=nlohmann::json::parse(std::cin);
        std::vector<aero::Point> points;
        for (const auto& p:item.at("points")) points.push_back({p.at(0).get<double>(),p.at(1).get<double>()});
        const aero::DisplacedSection section(points,item.at("wake_length"),item.at("wake_intervals"),
                                             std::nullopt,item.value("edge_feels_wake",true));
        nlohmann::json out=nlohmann::json::array();
        for (const auto& load:item.at("loads")) {
            const auto wall=load.at("wall").get<std::vector<double>>(), wake=load.at("wake").get<std::vector<double>>();
            const auto flow=section.solve(load.at("alpha"),wall,wake);
            out.push_back({{"wall",flow.wall},{"wake",flow.wake},{"lift",flow.lift}});
        }
        std::cout << out.dump() << '\n';
        return 0;
    }
    if (argc==2 && std::string_view(argv[1])=="--smooth-wall-increment") {
        const auto item=nlohmann::json::parse(std::cin);
        const auto lengths=item.at("lengths").get<std::vector<double>>();
        const auto increment=item.at("increment").get<std::vector<double>>();
        std::cout << nlohmann::json(aero::smooth_wall_increment(lengths,increment,item.at("width"))).dump() << '\n';
        return 0;
    }
    if (argc==2 && std::string_view(argv[1])=="--endpoint-flux") {
        const auto input=nlohmann::json::parse(std::cin);
        nlohmann::json output=nlohmann::json::array();
        for (const auto& item:input) {
            const auto stations=item.at("stations").get<std::vector<double>>();
            const auto defect=item.at("defect").get<std::vector<double>>();
            const auto faces=item.at("face_edges").get<std::vector<double>>();
            output.push_back(aero::continued_displacement_wall_flux(stations,defect,faces,
                                 item.at("plateau_start"),item.at("plateau_defect")));
        }
        std::cout << output.dump() << '\n';
        return 0;
    }
    if (argc == 2 && std::string_view(argv[1]) == "--reference-field") {
        std::cout << std::setprecision(17);
        run(32,0.4,true);
        return 0;
    }
    if (argc != 1) throw std::invalid_argument("usage: aero-verify [--reference-field | --endpoint-flux | --smooth-wall-increment | --displaced-section | --coupled-section | --replay-edge | --fixed-trip | --envelope | --transition | --thwaites | --wake-inlet]");
    std::cout << std::setprecision(8) << "Mach N sweeps residual_inf mass_imbalance phi_error_inf\n";
    for (double mach : {0.0, 0.4}) {
        double previous = 0;
        for (int n : {8,16,32}) {
            const double error = run(n,mach,false);
            if (previous && std::log2(previous/error)<1.8)
                throw std::runtime_error("observed order below 1.8");
            previous = error;
        }
    }
    return 0;
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}
