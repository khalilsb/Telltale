// aero-wing: a finite wing as a vortex lattice. Reads a wing case (see
// schemas/wing.schema.json) and writes the loads at each incidence as JSON.
#include "aero/wing.hpp"
#include "aero/wing_layer.hpp"
#include "aero/coupled_section.hpp"
#include <nlohmann/json.hpp>
#include <algorithm>
#include <cmath>
#include <fstream>
#include <initializer_list>
#include <iostream>
#include <stdexcept>
#include <string_view>

namespace {
using nlohmann::json;

aero::Wing read_wing(const json& j) {
    aero::Wing wing;
    for (const auto& s : j.at("sections"))
        wing.sections.push_back({s.at("y").get<double>(), s.value("x_leading", 0.), s.value("z", 0.),
                                 s.at("chord").get<double>(), s.value("twist", 0.)});
    if (j.contains("camber")) {
        wing.camber = j["camber"].at("maximum").get<double>();
        wing.camber_position = j["camber"].value("position", 0.4);
    }
    return wing;
}

aero::LatticeSettings read_lattice(const json& j) {
    aero::LatticeSettings settings;
    if (!j.contains("lattice")) return settings;
    const auto& l = j["lattice"];
    auto count = [&l](const char* key, int fallback) {
        if (!l.contains(key)) return fallback;
        // Read as a double so that 40.0 is accepted and 2^32+8 is not wrapped to 8.
        const double v = l[key].is_number() ? l[key].get<double>() : -1;
        if (!(v >= 0 && v <= 8192 && v == std::floor(v)))
            throw std::invalid_argument(std::string("lattice.") + key + " must be a whole number, at most 8192");
        return static_cast<int>(v);
    };
    settings.chordwise = count("chordwise", settings.chordwise);
    settings.spanwise = count("spanwise", settings.spanwise);
    const std::string spacing = l.value("spacing", std::string("cosine"));
    if (spacing == "sections") settings.spacing = aero::SpanSpacing::sections;
    else if (spacing != "cosine") throw std::invalid_argument("lattice.spacing must be cosine or sections");
    return settings;
}

// A misspelled optional key would otherwise run a different case without a word.
void only_keys(const json& j, const std::string& where, std::initializer_list<std::string_view> known) {
    if (!j.is_object()) throw std::invalid_argument(where + " must be an object");
    for (const auto& item : j.items())
        if (std::find(known.begin(), known.end(), item.key()) == known.end())
            throw std::invalid_argument(where + " has no field \"" + item.key() + "\"");
}

bool is_coupled(const json& b) {
    const std::string coupling = b.value("coupling", std::string("one_way"));
    if (coupling != "one_way" && coupling != "displacement")
        throw std::invalid_argument("boundary_layer.coupling must be one_way or displacement");
    return coupling == "displacement";
}

aero::StripLayerSettings read_layer(const json& b) {
    only_keys(b, "boundary_layer", {"section_thickness", "reynolds", "trip_x_over_c", "transition_length_over_c",
        "turbulent_model", "transition", "drag_station_x_over_c", "section_panels", "stations", "coupling"});
    aero::StripLayerSettings s;
    const bool coupled = is_coupled(b);
    if (coupled) {
        if (b.contains("drag_station_x_over_c"))
            throw std::invalid_argument("boundary_layer.drag_station_x_over_c has no use with displacement coupling: the layers run to the trailing edge");
        if (b.value("turbulent_model", std::string("energy_shear_lag")) != "energy_shear_lag")
            throw std::invalid_argument("displacement coupling needs the turbulent_model energy_shear_lag, its default");
        s.section_panels = aero::CouplingSettings::panels;
    }
    s.thickness = b.at("section_thickness").get<double>();
    s.reynolds = b.at("reynolds").get<double>();
    if (b.contains("section_panels")) {
        const double v = b["section_panels"].is_number() ? b["section_panels"].get<double>() : 0;
        if (!(v >= 20 && v <= 2000 && v == std::floor(v)))
            throw std::invalid_argument("boundary_layer.section_panels must be an even number from 20 to 2000");
        s.section_panels = static_cast<int>(v);
    }
    if (b.contains("trip_x_over_c")) s.trip = b["trip_x_over_c"].get<double>();
    s.transition_length = b.value("transition_length_over_c", 0.);
    s.drag_station = b.value("drag_station_x_over_c", s.drag_station);
    const std::string model = b.value("turbulent_model", std::string(coupled ? "energy_shear_lag" : "head"));
    if (model == "energy_shear_lag") s.model = aero::TurbulentModel::energy_shear_lag;
    else if (model != "head") throw std::invalid_argument("boundary_layer.turbulent_model must be head or energy_shear_lag");
    if (!b.contains("transition")) return s;
    const auto& t = b["transition"];
    only_keys(t, "boundary_layer.transition", {"n_critical", "amplification_shape", "at_laminar_separation"});
    s.envelope.n_critical = t.value("n_critical", s.envelope.n_critical);
    s.envelope.shape = aero::amplification_shape_from(t.value("amplification_shape", std::string("falkner_skan_wedge")));
    const std::string policy = t.value("at_laminar_separation", std::string("transition"));
    if (policy == "fail") s.at_separation = aero::AtLaminarSeparation::fail;
    else if (policy != "transition")
        throw std::invalid_argument("boundary_layer.transition.at_laminar_separation must be transition or fail");
    return s;
}

json optional(const std::optional<double>& v) { return v ? json(*v) : json(nullptr); }

json side_json(const aero::StripSide& side, bool with_stations) {
    json out{{"transition_x_over_c", nullptr}, {"transition_cause", nullptr}};
    if (side.onset) {
        out["transition_x_over_c"] = side.onset_x;
        out["transition_cause"] = aero::cause_name(side.onset->cause);
    }
    if (!side.rows.empty()) {
        const auto& end = side.rows.back();
        out["end"] = {{"speed", end.speed}, {"theta", end.momentum}, {"delta_star", end.displacement}, {"H", end.shape}};
    }
    if (!with_stations) return out;
    json edge{{"s", json::array()}, {"x", side.flow.x}, {"speed", json::array()}};
    for (const auto& e : side.flow.edge) {
        edge["s"].push_back(e.s);
        edge["speed"].push_back(e.speed);
    }
    out["edge"] = edge;
    json layer{{"x", json::array()}, {"s", json::array()}, {"theta", json::array()}, {"delta_star", json::array()},
               {"cf", json::array()}, {"intermittency", json::array()}};
    for (const auto& r : side.rows) {
        layer["x"].push_back(side.flow.x_at(r.s));
        layer["s"].push_back(r.s);
        layer["theta"].push_back(r.momentum);
        layer["delta_star"].push_back(r.displacement);
        layer["cf"].push_back(optional(r.cf));
        layer["intermittency"].push_back(r.intermittency);
    }
    out["layer"] = layer;
    return out;
}

json layers_json(const aero::WingLayers& layers, double induced, bool with_stations) {
    json strips = json::array();
    for (const auto& s : layers.strips) {
        json failure = nullptr;
        if (s.failure) failure = {{"side", s.failure->side.empty() ? json(nullptr) : json(s.failure->side)},
                                  {"x_over_c", s.failure->x ? json(*s.failure->x) : json(nullptr)},
                                  {"reason", s.failure->reason}};
        strips.push_back({{"y", s.y}, {"chord", s.chord}, {"area_fraction", s.area}, {"reynolds", s.reynolds},
                          {"lift_coefficient", s.lift}, {"section_alpha", optional(s.section_alpha)},
                          {"sweep", s.sweep}, {"spanwise_speed", s.spanwise_speed},
                          {"upper", side_json(s.upper, with_stations)}, {"lower", side_json(s.lower, with_stations)},
                          {"profile_drag", optional(s.drag)}, {"flags", s.flags}, {"failure", failure}});
    }
    return {{"profile_drag", optional(layers.drag)},
            {"total_drag", layers.drag ? json(induced+*layers.drag) : json(nullptr)},
            {"marched", {{"profile_drag", layers.marched_drag}, {"area_fraction", layers.marched_area}}},
            {"doubtful_area_fraction", layers.doubtful_area}, {"strips", strips}};
}

json forces(const aero::WingForces& f) { return {{"lift", f.lift}, {"drag", f.drag}, {"side", f.side}}; }
json loads(const aero::WingSolution& s) {
    return {{"near_field", forces(s.near_field)}, {"far_field", forces(s.far_field)},
            {"moment", s.moment}, {"root_bending", s.root_bending}};
}

json run(const json& j) {
    // With a Mach number the wing that is solved is the stretched one; `real` is the one in the case.
    const aero::Wing real_wing = read_wing(j);
    const aero::Lattice real = aero::build_lattice(real_wing, read_lattice(j));
    const double mach = j.value("mach", 0.), b = aero::stretching(mach);
    const aero::Wing wing = mach > 0 ? aero::stretched(real_wing, b) : real_wing;
    if (mach > 0 && j.contains("thickness")) aero::naca_section(real_wing.camber, real_wing.camber_position, 0.12, 20);   // as refused at Mach 0
    const aero::Lattice lattice = mach > 0 ? aero::build_lattice(wing, read_lattice(j)) : real;
    std::vector<double> alphas;
    if (j.at("alpha").is_array()) alphas = j["alpha"].get<std::vector<double>>();
    else alphas.push_back(j["alpha"].get<double>());
    if (alphas.empty()) throw std::invalid_argument("alpha needs at least one value");
    const double beta = j.value("beta", 0.);
    aero::Vec3 reference{};
    if (j.contains("moment_reference")) {
        if (!j["moment_reference"].is_array() || j["moment_reference"].size() != 3)
            throw std::invalid_argument("moment_reference needs three numbers");
        reference = j["moment_reference"].get<aero::Vec3>();
    }
    std::optional<std::vector<double>> prescribed;
    if (j.contains("circulation")) {
        if (alphas.size() != 1) throw std::invalid_argument("a prescribed circulation needs a single alpha");
        prescribed = j["circulation"].get<std::vector<double>>();
    }
    const bool with_panels = j.value("panels", false);
    if (mach > 0) {
        if (beta != 0) throw std::invalid_argument("a Mach number needs beta = 0");
        if (prescribed) throw std::invalid_argument("a Mach number changes the circulation, so it cannot be prescribed");
        if (j.contains("boundary_layer")) throw std::invalid_argument("the boundary layers are incompressible, so they cannot be used with a Mach number");
        reference[1] *= b;
        reference[2] *= b;
    }
    std::optional<aero::StripLayerSettings> layer;
    std::optional<aero::SectionFlow> section;
    std::optional<aero::DisplacedSection> displaced;
    bool with_stations = false;
    if (j.contains("boundary_layer")) {
        layer = read_layer(j["boundary_layer"]);
        with_stations = j["boundary_layer"].value("stations", false);
        if (is_coupled(j["boundary_layer"])) {
            using Coupling = aero::CouplingSettings;
            if (beta != 0) throw std::invalid_argument("boundary-layer strips need beta = 0");
            if (prescribed) throw std::invalid_argument("displacement coupling solves for the circulation, so it cannot be prescribed");
            displaced.emplace(aero::naca_section(wing.camber, wing.camber_position, layer->thickness, layer->section_panels,
                                                 Coupling::shortest), Coupling::wake_length, Coupling::wake_intervals);
        } else {
            section.emplace(aero::naca_section(wing.camber, wing.camber_position, layer->thickness, layer->section_panels));
        }
    }
    std::optional<aero::Thickness> thickness;
    if (j.contains("thickness")) {
        if (beta != 0) throw std::invalid_argument("thickness in the lift needs beta = 0");
        if (prescribed) throw std::invalid_argument("thickness changes the circulation, so it cannot be prescribed");
        const double t = j["thickness"].get<double>();
        if (layer && layer->thickness != t)
            throw std::invalid_argument("boundary_layer.section_thickness must equal thickness");
        aero::LiftCurve thick;
        if (displaced) {   // the very section the layers are coupled to
            const std::vector<double> wall(displaced->panels()), wake(displaced->intervals());
            thick = {displaced->solve(0, wall, wake).lift, displaced->solve(90, wall, wake).lift};
        } else {
            if (!section) section.emplace(aero::naca_section(wing.camber, wing.camber_position, t,
                                                             aero::StripLayerSettings{}.section_panels));
            thick = {section->lift(0), section->lift(90)};
        }
        thickness = aero::Thickness{thick, aero::lattice_section(wing, lattice.rows)};
    }
    // In the lift the section keeps its full thickness, so that a long wing has the thick section's slope divided by b.
    // With the thickness scaled too, as Goethert's rule has it for pressures, the gain would fall with the Mach number.
    std::optional<aero::SectionFlow> thinner;
    if (mach > 0 && thickness) thinner.emplace(aero::naca_section(wing.camber, wing.camber_position, b*j["thickness"].get<double>(), 400));
    json points = json::array();
    for (const double incidence : alphas) {
        const double alpha = mach > 0 ? b*incidence : incidence;
        std::optional<aero::CoupledWing> coupled;
        std::optional<aero::ThickWing> thick;
        if (displaced) {
            coupled = aero::couple_wing(wing, lattice, alpha, reference, *displaced, *layer, {}, thickness ? &*thickness : nullptr);
            thick = std::move(coupled->thick);
        } else if (thickness) {
            thick = aero::thicken_wing(lattice, aero::StripResponse(lattice, alpha),
                                       aero::solve_wing(lattice, alpha, 0, reference), reference, *thickness);
        }
        auto s = coupled ? coupled->solution : thick ? thick->solution : prescribed
            ? aero::solve_wing(lattice, alpha, beta, reference, std::span<const double>(*prescribed))
            : aero::solve_wing(lattice, alpha, beta, reference);
        // Lowest pressure on each strip's section by Goethert's rule, at the strip's lift in the stretched flow.
        json lowest = json::array();
        bool sonic = false;
        if (mach > 0 && thick) {
            for (const auto& strip : s.strips) {
                const auto at = thinner->alpha_for(2*strip.circulation/strip.chord);
                if (!at) { lowest.push_back(nullptr); continue; }
                double fastest = 0;
                for (double v : thinner->speed(*at)) fastest = std::max(fastest, std::abs(v));
                const double pressure = (1-fastest*fastest)/(b*b);
                sonic = sonic || pressure < aero::critical_pressure(mach);
                lowest.push_back(pressure);
            }
        }
        if (mach > 0) {
            s = aero::unstretched(std::move(s), lattice, real, incidence, b);
            if (thick) {
                thick->thin = aero::unstretched(std::move(thick->thin), lattice, real, incidence, b);
                for (double& d : thick->lowered) d /= b;
            }
        }
        const double cl = s.far_field.lift, cd = s.far_field.drag;
        json point{{"alpha", s.alpha}, {"beta", s.beta}, {"near_field", forces(s.near_field)},
                   {"far_field", forces(s.far_field)},
                   {"span_efficiency", cd > 0 ? cl*cl/(3.141592653589793*real.aspect_ratio*cd) : 0.},
                   {"moment", s.moment}, {"root_bending", s.root_bending}};
        json strips = json::array();
        for (const auto& st : s.strips)
            strips.push_back({{"y", st.y}, {"chord", st.chord}, {"circulation", st.circulation}, {"lift", st.lift}});
        point["strips"] = strips;
        if (with_panels) {
            json panels = json::array();
            for (std::size_t k = 0; k < real.panels.size(); ++k) {
                const auto& p = real.panels[k];
                panels.push_back({{"row", p.row}, {"strip", p.strip}, {"control", p.control}, {"normal", p.normal},
                                  {"area", p.area}, {"bound", {p.bound_start, p.bound_end}},
                                  {"circulation", s.circulation[k]}, {"pressure_jump", s.pressure_jump[k]}});
            }
            point["panels"] = panels;
        }
        if (coupled) {
            auto out = layers_json(coupled->layers, cd, with_stations);
            for (std::size_t k = 0; k < coupled->layers.strips.size(); ++k) {
                out["strips"][k]["incidence_lowered"] = coupled->layers.strips[k].lowered;
                if (thick) out["strips"][k]["incidence_lowered_by_thickness"] = coupled->layers.strips[k].lowered_by_thickness;
                out["strips"][k]["one_way_circulation"] = coupled->one_way.strips[k].circulation;
            }
            out["coupling"] = {{"converged", coupled->converged}, {"passes", coupled->passes},
                               {"coupled_area_fraction", coupled->coupled_area}, {"one_way", loads(coupled->one_way)}};
            point["boundary_layer"] = out;
        } else if (layer) point["boundary_layer"] = layers_json(aero::march_strips(wing, lattice, s, *section, *layer), cd, with_stations);
        if (mach > 0) {
            point["mach"] = {{"number", mach}, {"critical_pressure", aero::critical_pressure(mach)}};
            if (thick) {
                point["mach"]["lowest_pressure"] = lowest;
                point["mach"]["reaches_sound"] = sonic;
            }
        }
        auto zero_lift = [&](const aero::LiftCurve& curve) {
            auto at = curve.alpha_for(0);
            if (at && mach > 0) *at /= b;
            return optional(at);
        };
        if (thick)
            point["thickness"] = {{"converged", thick->converged}, {"passes", thick->passes},
                                  {"zero_lift_alpha", {{"lattice", zero_lift(thickness->thin)},
                                                       {"section", zero_lift(thickness->thick)}}},
                                  {"incidence_lowered", thick->lowered}, {"thin", loads(thick->thin)}};
        points.push_back(point);
    }
    return {{"schema_version", "1.0"},
            {"geometry", {{"span", real.span}, {"area", real.area}, {"mean_chord", real.mean_chord},
                          {"aspect_ratio", real.aspect_ratio}, {"chordwise", real.rows},
                          {"spanwise", real.strips}}},
            {"points", points}};
}
}  // namespace

int main(int argc, char** argv) try {
    if (argc != 5 || std::string_view(argv[1]) != "--case" || std::string_view(argv[3]) != "--out")
        throw std::invalid_argument("usage: aero-wing --case wing.json --out result.json (- for standard output)");
    std::ifstream input(argv[2]);
    if (!input) throw std::invalid_argument(std::string("cannot read ") + argv[2]);
    const json result = run(json::parse(input));
    if (std::string_view(argv[4]) == "-") {
        std::cout << result.dump() << '\n';
    } else {
        std::ofstream out(argv[4]);
        if (!out) throw std::invalid_argument(std::string("cannot write ") + argv[4]);
        out << result.dump(1) << '\n';
    }
    return 0;
} catch (const std::exception& e) {
    std::cerr << "aero-wing: " << e.what() << '\n';
    return 1;
}
