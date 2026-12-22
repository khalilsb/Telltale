// aero-wing: a finite wing as a vortex lattice. Reads a wing case (see
// schemas/wing.schema.json) and writes the loads at each incidence as JSON.
#include "aero/slipstream.hpp"
#include "aero/wing.hpp"
#include "aero/wing_layer.hpp"
#include "aero/coupled_section.hpp"
#include "wing_case.hpp"
#include <algorithm>
#include <cmath>
#include <fstream>
#include <initializer_list>
#include <iostream>
#include <stdexcept>
#include <string_view>

namespace {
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
    s.thickness = b.value("section_thickness", 0.);   // 0 if each section has its own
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

json loads(const aero::WingSolution& s) {
    return {{"near_field", forces(s.near_field)}, {"far_field", forces(s.far_field)},
            {"moment", s.moment}, {"root_bending", s.root_bending}};
}

// A wing in round slipstreams (chapter 14). Only what the checks of verification/wing/slipstream-limits.md cover is accepted
// and written; the rest is refused, or written as null.
json run_slipstreams(const json& j) {
    for (const char* key : {"thickness", "boundary_layer", "circulation"})
        if (j.contains(key)) throw std::invalid_argument(std::string("slipstreams cannot be used with ") + key);
    if (j.value("mach", 0.) != 0) throw std::invalid_argument("slipstreams cannot be used with a Mach number");
    if (j.value("beta", 0.) != 0) throw std::invalid_argument("slipstreams need beta = 0");
    if (j.value("panels", false)) throw std::invalid_argument("slipstreams cannot write every panel");
    const aero::Wing wing = read_wing(j);
    if (std::any_of(wing.sections.begin(), wing.sections.end(), [](const auto& s) { return s.thickness.has_value(); }))
        throw std::invalid_argument("slipstreams cannot be used with thickness");
    if (!j["slipstreams"].is_array() || j["slipstreams"].empty()) throw std::invalid_argument("slipstreams needs at least one tube");
    std::vector<aero::Slipstream> tubes;
    for (const auto& s : j["slipstreams"]) {
        only_keys(s, "slipstreams[]", {"y", "radius", "speed", "ahead", "behind", "panels", "profile"});
        aero::Slipstream tube{s.at("y").get<double>(), s.at("radius").get<double>(), s.at("speed").get<double>(),
                              s.at("ahead").get<double>(), s.at("behind").get<double>()};
        if (s.contains("profile")) {
            const auto& p = s["profile"];
            only_keys(p, "slipstreams[].profile", {"r", "inboard", "outboard"});
            aero::SlipstreamProfile profile;
            profile.r = p.at("r").get<std::vector<double>>();
            for (auto [key, side] : {std::pair{"inboard", &profile.inboard}, std::pair{"outboard", &profile.outboard}}) {
                const auto& q = p.at(key);
                only_keys(q, std::string("slipstreams[].profile.") + key, {"speed", "upwash"});
                side->speed = q.at("speed").get<std::vector<double>>();
                side->upwash = q.at("upwash").get<std::vector<double>>();
            }
            tube.profile = std::move(profile);
        }
        if (s.contains("panels")) {
            const auto& p = s["panels"];
            only_keys(p, "slipstreams[].panels", {"around", "along"});
            auto count = [&p](const char* key, int fallback) {
                if (!p.contains(key)) return fallback;
                const double v = p[key].is_number() ? p[key].get<double>() : -1;
                if (!(v >= 0 && v <= 8192 && v == std::floor(v)))
                    throw std::invalid_argument(std::string("slipstreams[].panels.") + key + " must be a whole number, at most 8192");
                return static_cast<int>(v);
            };
            tube.around = count("around", tube.around);
            tube.along = count("along", tube.along);
        }
        tubes.push_back(tube);
    }
    aero::LatticeSettings settings = read_lattice(j);
    settings.cuts = aero::slipstream_cuts(wing, tubes, settings);
    const aero::Lattice lattice = aero::build_lattice(wing, settings);
    std::vector<double> alphas;
    if (j.at("alpha").is_array()) alphas = j["alpha"].get<std::vector<double>>();
    else alphas.push_back(j["alpha"].get<double>());
    if (alphas.empty()) throw std::invalid_argument("alpha needs at least one value");
    json points = json::array();
    int tube_panels = 0;
    const bool profiled = std::any_of(tubes.begin(), tubes.end(), [](const auto& t) { return t.profile.has_value(); });
    for (const double alpha : alphas) {
        const auto s = aero::solve_in_slipstreams(wing, lattice, tubes, alpha);
        tube_panels = s.tube_panels;
        const json none = {{"lift", nullptr}, {"drag", nullptr}, {"side", nullptr}};
        json point{{"alpha", alpha}, {"beta", 0.}, {"near_field", {{"lift", s.wing.near_field.lift}, {"drag", nullptr}, {"side", nullptr}}},
                   {"far_field", none}, {"span_efficiency", nullptr}, {"moment", nullptr}, {"root_bending", nullptr}};
        json strips = json::array();
        for (std::size_t k = 0; k < s.wing.strips.size(); ++k) {
            const auto& st = s.wing.strips[k];
            json strip{{"y", st.y}, {"chord", st.chord}, {"circulation", st.circulation}, {"lift", st.lift},
                       {"speed", s.strip_speed[k]}};
            if (profiled) strip["upwash"] = s.strip_upwash[k];
            strips.push_back(strip);
        }
        point["strips"] = strips;
        point["slipstreams"] = json::array();
        for (double largest : s.largest_source) point["slipstreams"].push_back({{"largest_source", largest}});
        points.push_back(point);
    }
    return {{"schema_version", "1.0"},
            {"geometry", {{"span", lattice.span}, {"area", lattice.area}, {"mean_chord", lattice.mean_chord},
                          {"aspect_ratio", lattice.aspect_ratio}, {"chordwise", lattice.rows},
                          {"spanwise", lattice.strips}, {"tube_panels", tube_panels}}},
            {"points", points}};
}

json run(const json& j) {
    if (j.contains("slipstreams")) return run_slipstreams(j);
    // With a Mach number the wing that is solved is the stretched one; `real` is the one in the case.
    const aero::Wing real_wing = read_wing(j);
    const aero::Lattice real = aero::build_lattice(real_wing, read_lattice(j));
    const double mach = j.value("mach", 0.), b = aero::stretching(mach);
    const aero::Wing wing = mach > 0 ? aero::stretched(real_wing, b) : real_wing;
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
    // One section for all strips, or one for each strip of the left half if they differ.
    const bool own_thickness = wing.sections[0].thickness.has_value();
    const bool varying = own_thickness
        || std::any_of(wing.sections.begin(), wing.sections.end(), [](const auto& s) { return s.mean_line.has_value(); });
    const int kinds = varying ? lattice.strips/2 : 1;
    auto line_of = [&](int k) { return aero::mean_line_at(wing, 0.5*(lattice.node(0, k)[1]+lattice.node(0, k+1)[1])); };
    auto thickness_of = [&](int k, double shared) {
        return own_thickness ? *aero::thickness_at(wing, 0.5*(lattice.node(0, k)[1]+lattice.node(0, k+1)[1])) : shared;
    };
    std::optional<aero::StripLayerSettings> layer;
    std::vector<aero::SectionFlow> section;
    std::vector<aero::DisplacedSection> displaced;
    bool with_stations = false;
    if (j.contains("boundary_layer")) {
        if (own_thickness == j["boundary_layer"].contains("section_thickness"))
            throw std::invalid_argument(own_thickness ? "boundary_layer.section_thickness cannot be given when sections have their own"
                                                      : "boundary_layer needs a section_thickness");
        layer = read_layer(j["boundary_layer"]);
        with_stations = j["boundary_layer"].value("stations", false);
        if (is_coupled(j["boundary_layer"])) {
            using Coupling = aero::CouplingSettings;
            if (beta != 0) throw std::invalid_argument("boundary-layer strips need beta = 0");
            if (prescribed) throw std::invalid_argument("displacement coupling solves for the circulation, so it cannot be prescribed");
            for (int k = 0; k < kinds; ++k)
                displaced.emplace_back(aero::naca_section(line_of(k), thickness_of(k, layer->thickness), layer->section_panels,
                                                          Coupling::shortest), Coupling::wake_length, Coupling::wake_intervals);
        } else {
            for (int k = 0; k < kinds; ++k)
                section.emplace_back(aero::naca_section(line_of(k), thickness_of(k, layer->thickness), layer->section_panels));
        }
    }
    std::vector<aero::Thickness> thickness;
    const double shared = j.value("thickness", 0.);
    if (j.contains("thickness") || own_thickness) {
        if (beta != 0) throw std::invalid_argument("thickness in the lift needs beta = 0");
        if (prescribed) throw std::invalid_argument("thickness changes the circulation, so it cannot be prescribed");
        if (layer && !own_thickness && layer->thickness != shared)
            throw std::invalid_argument("boundary_layer.section_thickness must equal thickness");
        const bool make = displaced.empty() && section.empty();
        for (int k = 0; k < kinds; ++k) {
            aero::LiftCurve thick;
            if (!displaced.empty()) {   // the very section the layers are coupled to
                const auto& d = displaced[k];
                const std::vector<double> wall(d.panels()), wake(d.intervals());
                thick = {d.solve(0, wall, wake).lift, d.solve(90, wall, wake).lift};
            } else {
                if (make) section.emplace_back(aero::naca_section(line_of(k), thickness_of(k, shared), aero::StripLayerSettings{}.section_panels));
                thick = {section[k].lift(0), section[k].lift(90)};
            }
            thickness.push_back({thick, aero::lattice_section(line_of(k), lattice.rows)});
        }
    }
    // In the lift the section keeps its full thickness, so that a long wing has the thick section's slope divided by b.
    // With the thickness scaled too, as Goethert's rule has it for pressures, the gain would fall with the Mach number.
    std::vector<aero::SectionFlow> thinner;
    if (mach > 0 && !thickness.empty()) {
        for (int k = 0; k < kinds; ++k) {
            // Refuses the camber that is refused at Mach 0: that of the stretched wing is b times smaller.
            aero::naca_section(aero::mean_line_at(real_wing, 0.5*(real.node(0, k)[1]+real.node(0, k+1)[1])), 0.12, 20);
            thinner.emplace_back(aero::naca_section(line_of(k), b*thickness_of(k, shared), 400));
        }
    }
    json points = json::array();
    for (const double incidence : alphas) {
        const double alpha = mach > 0 ? b*incidence : incidence;
        std::optional<aero::CoupledWing> coupled;
        std::optional<aero::ThickWing> thick;
        if (!displaced.empty()) {
            coupled = aero::couple_wing(wing, lattice, alpha, reference, displaced, *layer, {}, thickness);
            thick = std::move(coupled->thick);
        } else if (!thickness.empty()) {
            thick = aero::thicken_wing(lattice, aero::StripResponse(lattice, alpha),
                                       aero::solve_wing(lattice, alpha, 0, reference), reference,
                                       std::span<const aero::Thickness>(thickness));
        }
        auto s = coupled ? coupled->solution : thick ? thick->solution : prescribed
            ? aero::solve_wing(lattice, alpha, beta, reference, std::span<const double>(*prescribed))
            : aero::solve_wing(lattice, alpha, beta, reference);
        // Lowest pressure on each strip's section by Goethert's rule, at the strip's lift in the stretched flow.
        json lowest = json::array();
        bool sonic = false;
        if (mach > 0 && thick) {
            for (int k = 0; k < lattice.strips; ++k) {
                const auto& strip = s.strips[k];
                const auto& flow = aero::of_strip(std::span<const aero::SectionFlow>(thinner), k, lattice.strips);
                const auto at = flow.alpha_for(2*strip.circulation/strip.chord);
                if (!at) { lowest.push_back(nullptr); continue; }
                double fastest = 0;
                for (double v : flow.speed(*at)) fastest = std::max(fastest, std::abs(v));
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
                out["strips"][k]["updates"] = coupled->updates[k];
                out["strips"][k]["gentle_start"] = coupled->gentle_start[k] != 0;
            }
            out["coupling"] = {{"converged", coupled->converged}, {"passes", coupled->passes},
                               {"coupled_area_fraction", coupled->coupled_area}, {"one_way", loads(coupled->one_way)}};
            point["boundary_layer"] = out;
        } else if (layer) point["boundary_layer"] = layers_json(aero::march_strips(wing, lattice, s, std::span<const aero::SectionFlow>(section), *layer), cd, with_stations);
        if (mach > 0) {
            point["mach"] = {{"number", mach}, {"critical_pressure", aero::critical_pressure(mach)}};
            if (thick) {
                point["mach"]["lowest_pressure"] = lowest;
                point["mach"]["reaches_sound"] = sonic;
            }
        }
        // One angle, or one for each strip if the sections differ.
        auto zero_lift = [&](aero::LiftCurve aero::Thickness::* curve) {
            auto one = [&](const aero::Thickness& t) {
                auto at = (t.*curve).alpha_for(0);
                if (at && mach > 0) *at /= b;
                return optional(at);
            };
            if (!varying) return one(thickness[0]);
            json all = json::array();
            for (int k = 0; k < lattice.strips; ++k)
                all.push_back(one(aero::of_strip(std::span<const aero::Thickness>(thickness), k, lattice.strips)));
            return all;
        };
        if (thick)
            point["thickness"] = {{"converged", thick->converged}, {"passes", thick->passes},
                                  {"zero_lift_alpha", {{"lattice", zero_lift(&aero::Thickness::thin)},
                                                       {"section", zero_lift(&aero::Thickness::thick)}}},
                                  {"incidence_lowered", thick->lowered}, {"thin", loads(thick->thin)}};
        if (thick && own_thickness) {
            json all = json::array();
            for (int k = 0; k < lattice.strips; ++k) all.push_back(thickness_of(k < lattice.strips/2 ? k : lattice.strips-1-k, shared));
            point["thickness"]["section_thickness"] = all;
        }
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
