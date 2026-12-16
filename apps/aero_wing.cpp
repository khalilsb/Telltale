// aero-wing: a finite wing as a vortex lattice. Reads a wing case (see
// schemas/wing.schema.json) and writes the loads at each incidence as JSON.
#include "aero/wing.hpp"
#include <nlohmann/json.hpp>
#include <cmath>
#include <fstream>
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

json forces(const aero::WingForces& f) { return {{"lift", f.lift}, {"drag", f.drag}, {"side", f.side}}; }

json run(const json& j) {
    const aero::Wing wing = read_wing(j);
    const aero::Lattice lattice = aero::build_lattice(wing, read_lattice(j));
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
    json points = json::array();
    for (double alpha : alphas) {
        const auto s = prescribed
            ? aero::solve_wing(lattice, alpha, beta, reference, std::span<const double>(*prescribed))
            : aero::solve_wing(lattice, alpha, beta, reference);
        const double cl = s.far_field.lift, cd = s.far_field.drag;
        json point{{"alpha", s.alpha}, {"beta", s.beta}, {"near_field", forces(s.near_field)},
                   {"far_field", forces(s.far_field)},
                   {"span_efficiency", cd > 0 ? cl*cl/(3.141592653589793*lattice.aspect_ratio*cd) : 0.},
                   {"moment", s.moment}, {"root_bending", s.root_bending}};
        json strips = json::array();
        for (const auto& st : s.strips)
            strips.push_back({{"y", st.y}, {"chord", st.chord}, {"circulation", st.circulation}, {"lift", st.lift}});
        point["strips"] = strips;
        if (with_panels) {
            json panels = json::array();
            for (std::size_t k = 0; k < lattice.panels.size(); ++k) {
                const auto& p = lattice.panels[k];
                panels.push_back({{"row", p.row}, {"strip", p.strip}, {"control", p.control}, {"normal", p.normal},
                                  {"area", p.area}, {"bound", {p.bound_start, p.bound_end}},
                                  {"circulation", s.circulation[k]}, {"pressure_jump", s.pressure_jump[k]}});
            }
            point["panels"] = panels;
        }
        points.push_back(point);
    }
    return {{"schema_version", "1.0"},
            {"geometry", {{"span", lattice.span}, {"area", lattice.area}, {"mean_chord", lattice.mean_chord},
                          {"aspect_ratio", lattice.aspect_ratio}, {"chordwise", lattice.rows},
                          {"spanwise", lattice.strips}}},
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
