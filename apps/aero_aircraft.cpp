// aero-aircraft: several lifting surfaces that feel each other. Reads a case (see
// schemas/aircraft.schema.json) and writes the loads at each incidence as JSON.
#include "aero/aircraft.hpp"
#include "wing_case.hpp"
#include <fstream>
#include <iostream>
#include <set>

namespace {
aero::Surface read_surface(const json& j) {
    const std::string name = j.at("name").get<std::string>(), where = "surface \""+name+"\"";
    only_keys(j, where, {"name", "sections", "camber", "lattice", "position", "setting", "vertical", "circulation"});
    for (const auto& s : j.at("sections")) only_keys(s, where+": a section", {"y", "x_leading", "z", "chord", "twist", "camber"});
    aero::Surface out;
    out.name = name;
    try {
        out.wing = read_wing(j);
        out.lattice = read_lattice(j);
    } catch (const std::invalid_argument& e) { throw std::invalid_argument(where+": "+e.what()); }
    out.position = j.value("position", aero::Vec3{});
    out.setting = j.value("setting", 0.);
    out.vertical = j.value("vertical", false);
    return out;
}

json run(const json& j) {
    only_keys(j, "the case", {"surfaces", "alpha", "beta", "reference", "moment_reference"});
    std::vector<aero::PlacedSurface> surfaces;
    std::set<std::string> names;
    std::vector<double> prescribed;
    std::size_t with_circulation = 0;
    for (const auto& s : j.at("surfaces")) {
        const auto surface = read_surface(s);
        if (!names.insert(surface.name).second) throw std::invalid_argument("two surfaces are called \""+surface.name+"\"");
        try {
            surfaces.push_back(aero::place(surface));
        } catch (const std::invalid_argument& e) { throw std::invalid_argument("surface \""+surface.name+"\": "+e.what()); }
        if (!s.contains("circulation")) continue;
        const auto gamma = s["circulation"].get<std::vector<double>>();
        if (gamma.size() != surfaces.back().lattice.panels.size())
            throw std::invalid_argument("surface \""+surface.name+"\": circulation needs one value per panel, "+std::to_string(surfaces.back().lattice.panels.size()));
        prescribed.insert(prescribed.end(), gamma.begin(), gamma.end());
        ++with_circulation;
    }
    if (with_circulation != 0 && with_circulation != surfaces.size())
        throw std::invalid_argument("give every surface a circulation, or none");
    if (surfaces.empty()) throw std::invalid_argument("an aircraft needs at least one surface");
    const auto& main = surfaces[0].lattice;
    aero::AircraftReference reference{main.area, main.mean_chord, main.span};
    if (j.contains("reference")) {
        const auto& r = j["reference"];
        only_keys(r, "reference", {"area", "chord", "span"});
        reference = {r.at("area").get<double>(), r.at("chord").get<double>(), r.at("span").get<double>()};
    }
    reference.point = j.value("moment_reference", aero::Vec3{});
    std::vector<double> alphas;
    if (j.at("alpha").is_array()) alphas = j["alpha"].get<std::vector<double>>();
    else alphas.push_back(j["alpha"].get<double>());
    if (alphas.empty()) throw std::invalid_argument("alpha needs at least one value");
    if (!prescribed.empty() && alphas.size() != 1) throw std::invalid_argument("a prescribed circulation needs a single alpha");
    const double beta = j.value("beta", 0.);

    json points = json::array();
    for (const double alpha : alphas) {
        const auto s = aero::solve_aircraft(surfaces, alpha, beta, reference, prescribed);
        json each = json::array();
        for (std::size_t k = 0; k < surfaces.size(); ++k) {
            const auto& loads = s.surfaces[k];
            json strips = json::array();
            for (const auto& strip : loads.strips)
                strips.push_back({{"at", strip.at}, {"chord", strip.chord}, {"circulation", strip.circulation}});
            each.push_back({{"name", surfaces[k].name}, {"near_field", forces(loads.force)}, {"moment", loads.moment}, {"strips", strips}});
        }
        points.push_back({{"alpha", s.alpha}, {"beta", s.beta}, {"near_field", forces(s.near_field)},
                          {"far_field", forces(s.far_field)}, {"moment", s.moment}, {"surfaces", each}});
    }
    json geometry = json::array();
    for (const auto& s : surfaces)
        geometry.push_back({{"name", s.name}, {"span", s.lattice.span}, {"area", s.lattice.area}, {"mean_chord", s.lattice.mean_chord},
                            {"chordwise", s.lattice.rows}, {"spanwise", s.lattice.strips}});
    return {{"schema_version", "1.0"},
            {"reference", {{"area", reference.area}, {"chord", reference.chord}, {"span", reference.span}, {"point", reference.point}}},
            {"geometry", geometry}, {"points", points}};
}
}  // namespace

int main(int argc, char** argv) try {
    if (argc != 5 || std::string_view(argv[1]) != "--case" || std::string_view(argv[3]) != "--out")
        throw std::invalid_argument("usage: aero-aircraft --case aircraft.json --out result.json (- for standard output)");
    std::ifstream input(argv[2]);
    if (!input) throw std::invalid_argument(std::string("cannot read ")+argv[2]);
    const json result = run(json::parse(input));
    if (std::string_view(argv[4]) == "-") {
        std::cout << result.dump() << '\n';
    } else {
        std::ofstream out(argv[4]);
        if (!out) throw std::invalid_argument(std::string("cannot write ")+argv[4]);
        out << result.dump(1) << '\n';
    }
    return 0;
} catch (const std::exception& e) {
    std::cerr << "aero-aircraft: " << e.what() << '\n';
    return 1;
}
